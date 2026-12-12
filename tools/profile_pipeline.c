/* profile_pipeline.c -- Sub-module Computation Profiler for 15-State ES-EKF
 *
 * Preloads datasets/flight_input.csv (2000 IMU frames) into static RAM (zero
 * malloc, zero disk I/O during timing), runs N_ITERS (default 100) full
 * 2000-step trajectories, and measures per-module execution time using
 * QueryPerformanceCounter (Windows) or clock_gettime(CLOCK_MONOTONIC) (POSIX).
 *
 * Reports:
 *   1. Uninstrumented end-to-end baseline (exact wall-clock time per 2000 steps)
 *   2. Exclusive per-module breakdown (sums to ~100% of total compute):
 *        - Predict (Role 1): ekf_predict()
 *        - Covariance Time Update (Role 3): thornton_mwgs_time_update() via bridge
 *        - Scalar Measurement Update (Role 3): bierman_scalar_update_sparse()
 *          (broken down into Baro, Mag, GNSS + Total)
 *        - Error Injection & Reset (Role 2): ekf_inject_and_reset()
 *        - Support/Overhead (coord adapter, ring buffer, pre-dynamics, loop)
 *   3. Inclusive Delayed GNSS Rewind/Replay overhead: apply_delayed_gnss_15dof()
 */
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#else
#define _POSIX_C_SOURCE 199309L
#include <time.h>
#endif

#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "ekf_types.h"
#include "ekf_predict.h"
#include "ekf_algebra_bridge.h"
#include "meas_update.h"

#define MAX_CSV_ROWS  4096
#define EKF15_BUF_CAP 32
#define DEFAULT_ITERS 100

/* ---- High-resolution monotonic timer ------------------------------------- */

#ifdef _WIN32
static double g_ticks_to_us = 0.0;

static void timer_init(void) {
    LARGE_INTEGER freq;
    QueryPerformanceFrequency(&freq);
    g_ticks_to_us = 1.0e6 / (double)freq.QuadPart;
}

static inline uint64_t timer_now(void) {
    LARGE_INTEGER c;
    QueryPerformanceCounter(&c);
    return (uint64_t)c.QuadPart;
}

static inline double ticks_to_us(double ticks) {
    return ticks * g_ticks_to_us;
}
#else
static void timer_init(void) {}

static inline uint64_t timer_now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000ULL + (uint64_t)ts.tv_nsec;
}

static inline double ticks_to_us(double ticks) {
    return ticks * 1.0e-3;
}
#endif

/* Measure average back-to-back timer read overhead so micro-benchmarks of
 * sub-microsecond functions (e.g. ekf_inject_and_reset) stay unbiased. */
static double calibrate_timer_overhead_ticks(void) {
    const int N = 100000;
    uint64_t sum = 0;
    int i;
    for (i = 0; i < N; ++i) {
        uint64_t t0 = timer_now();
        uint64_t t1 = timer_now();
        sum += (t1 - t0);
    }
    return (double)sum / (double)N;
}

/* ---- Preloaded CSV dataset ----------------------------------------------- */

typedef struct {
    float t_ms, dt, ax, ay, az, wz;
    int baro_valid, mag_valid, gnss_valid;
    float baro_z, mag_yaw, gnss_ts_ms, gnss_x, gnss_y, gnss_z;
    float gt_px, gt_py, gt_pz, gt_yaw;
} csv_row_t;

static csv_row_t g_rows[MAX_CSV_ROWS];

static int load_csv(const char *path) {
    FILE *fin = fopen(path, "r");
    char line[512];
    int n = 0;
    if (!fin) {
        fprintf(stderr, "Error: cannot open '%s'\n", path);
        return -1;
    }
    if (!fgets(line, sizeof(line), fin)) {
        fclose(fin);
        return -1;
    }
    while (n < MAX_CSV_ROWS && fgets(line, sizeof(line), fin)) {
        csv_row_t *r = &g_rows[n];
        int parsed = sscanf(
            line,
            "%f,%f,%f,%f,%f,%f,%d,%f,%d,%f,%d,%f,%f,%f,%f,%f,%f,%f,%f",
            &r->t_ms, &r->dt, &r->ax, &r->ay, &r->az, &r->wz,
            &r->baro_valid, &r->baro_z, &r->mag_valid, &r->mag_yaw,
            &r->gnss_valid, &r->gnss_ts_ms, &r->gnss_x, &r->gnss_y, &r->gnss_z,
            &r->gt_px, &r->gt_py, &r->gt_pz, &r->gt_yaw
        );
        if (parsed == 19) {
            n++;
        }
    }
    fclose(fin);
    return n;
}

/* ---- Ring buffer & pipeline helpers (exact mirror of main_pipeline.c) ---- */

typedef struct {
    float timestamp_ms;
    es_ekf_t ekf;
    float ax_enu, ay_enu, az_enu;
    float wz;
    float dt;
    int baro_valid;
    float baro_z;
    int mag_valid;
    float mag_yaw;
} ekf15_hist_slot_t;

typedef struct {
    ekf15_hist_slot_t slots[EKF15_BUF_CAP];
    int head;
    int count;
} ekf15_delay_buf_t;

static void ekf15_buf_init(ekf15_delay_buf_t *buf) {
    buf->head = 0;
    buf->count = 0;
}

static void ekf15_buf_push(
    ekf15_delay_buf_t *buf,
    float timestamp_ms,
    const es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    int baro_valid, float baro_z,
    int mag_valid, float mag_yaw
) {
    ekf15_hist_slot_t *slot = &buf->slots[buf->head];
    slot->timestamp_ms = timestamp_ms;
    slot->ekf = *ekf;
    slot->ax_enu = ax_enu;
    slot->ay_enu = ay_enu;
    slot->az_enu = az_enu;
    slot->wz = wz;
    slot->dt = dt;
    slot->baro_valid = baro_valid;
    slot->baro_z = baro_z;
    slot->mag_valid = mag_valid;
    slot->mag_yaw = mag_yaw;

    buf->head = (buf->head + 1) % EKF15_BUF_CAP;
    if (buf->count < EKF15_BUF_CAP) {
        buf->count++;
    }
}

static float quat_to_yaw(const ekf_scalar_t q[4]) {
    float w = q[0], x = q[1], y = q[2], z = q[3];
    return atan2f(2.0f * (w * z + x * y), 1.0f - 2.0f * (y * y + z * z));
}

static void csv_imu_to_body_ned(
    const ekf_scalar_t q[4],
    float ax_enu, float ay_enu, float az_enu,
    float wz,
    ekf_scalar_t acc_body[3],
    ekf_scalar_t gyr_body[3]
) {
    ekf_scalar_t R_b2n[9];
    ekf_scalar_t f_ned[3];

    ekf_quat_to_rot(q, R_b2n);

    f_ned[0] = (ekf_scalar_t)ax_enu;
    f_ned[1] = (ekf_scalar_t)ay_enu;
    f_ned[2] = (ekf_scalar_t)(-az_enu - EKF_GRAVITY);

    acc_body[0] = R_b2n[0] * f_ned[0] + R_b2n[3] * f_ned[1] + R_b2n[6] * f_ned[2];
    acc_body[1] = R_b2n[1] * f_ned[0] + R_b2n[4] * f_ned[1] + R_b2n[7] * f_ned[2];
    acc_body[2] = R_b2n[2] * f_ned[0] + R_b2n[5] * f_ned[1] + R_b2n[8] * f_ned[2];

    gyr_body[0] = (ekf_scalar_t)0.0f;
    gyr_body[1] = (ekf_scalar_t)0.0f;
    gyr_body[2] = (ekf_scalar_t)wz;
}

/* ---- Profiler accumulators ----------------------------------------------- */

typedef struct {
    uint64_t ticks_predict;
    uint64_t calls_predict;

    uint64_t ticks_thornton;
    uint64_t calls_thornton;

    uint64_t ticks_bierman_baro;
    uint64_t calls_bierman_baro;

    uint64_t ticks_bierman_mag;
    uint64_t calls_bierman_mag;

    uint64_t ticks_bierman_gnss;
    uint64_t calls_bierman_gnss;

    uint64_t ticks_inject;
    uint64_t calls_inject;

    uint64_t ticks_gnss_replay_total; /* Inclusive time inside apply_delayed_gnss_15dof */
    uint64_t calls_gnss_replay;
    uint64_t replay_predict_calls;
    uint64_t replay_thornton_calls;
    uint64_t replay_bierman_calls;
    uint64_t replay_inject_calls;

    uint64_t ticks_total_instrumented;
} prof_stats_t;

static void init_ekf_tuned(es_ekf_t *ekf, const csv_row_t *r0) {
    int k;
    ekf_init_baseline(ekf);
    for (k = 0; k < 3; ++k) {
        ekf->D[IDX_DP_X + k]  = 0.10f;
        ekf->D[IDX_DV_X + k]  = 0.01f;
        ekf->D[IDX_DTH_X + k] = 1.0e-4f;
        ekf->D[IDX_DBA_X + k] = 5.0e-5f;
        ekf->D[IDX_DBG_X + k] = 2.0e-5f;
    }
    ekf->x_nom.p[0] = r0->gt_px;
    ekf->x_nom.p[1] = r0->gt_py;
    ekf->x_nom.p[2] = -r0->gt_pz;
    ekf->x_nom.v[0] = 0.0f;
    ekf->x_nom.v[1] = 6.0f;
    ekf->x_nom.v[2] = -0.5f;
    ekf->x_nom.q[0] = cosf(0.5f * r0->gt_yaw);
    ekf->x_nom.q[1] = 0.0f;
    ekf->x_nom.q[2] = 0.0f;
    ekf->x_nom.q[3] = sinf(0.5f * r0->gt_yaw);
    ekf->x_nom.ba[0] = 0.0f; ekf->x_nom.ba[1] = 0.0f; ekf->x_nom.ba[2] = 0.0f;
    ekf->x_nom.bg[0] = 0.0f; ekf->x_nom.bg[1] = 0.0f; ekf->x_nom.bg[2] = 0.0f;
}

static void step_predict_and_thornton_prof(
    es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    const ekf_noise_t *noise,
    prof_stats_t *st,
    bool in_replay
) {
    ekf_scalar_t acc_body[3], gyr_body[3];
    ekf_scalar_t R_q[9], a_unb[3], w_unb[3];
    ekf_phi_t phi;
    ekf_scalar_t qd[ERR_DIM];
    uint64_t t0, t1;
    int i;

    csv_imu_to_body_ned(ekf->x_nom.q, ax_enu, ay_enu, az_enu, wz, acc_body, gyr_body);
    ekf_quat_to_rot(ekf->x_nom.q, R_q);
    for (i = 0; i < 3; ++i) {
        a_unb[i] = acc_body[i] - ekf->x_nom.ba[i];
        w_unb[i] = gyr_body[i] - ekf->x_nom.bg[i];
    }

    if (st) {
        t0 = timer_now();
        ekf_predict(ekf, acc_body, gyr_body, (ekf_scalar_t)dt, noise, &phi, qd);
        t1 = timer_now();
        st->ticks_predict += (t1 - t0);
        st->calls_predict++;
        if (in_replay) st->replay_predict_calls++;

        t0 = timer_now();
        ekf_bridge_thornton_time_update(ekf, R_q, a_unb, w_unb, (ekf_scalar_t)dt, qd);
        t1 = timer_now();
        st->ticks_thornton += (t1 - t0);
        st->calls_thornton++;
        if (in_replay) st->replay_thornton_calls++;
    } else {
        ekf_predict(ekf, acc_body, gyr_body, (ekf_scalar_t)dt, noise, &phi, qd);
        ekf_bridge_thornton_time_update(ekf, R_q, a_unb, w_unb, (ekf_scalar_t)dt, qd);
    }
}

static bool apply_delayed_gnss_prof(
    ekf15_delay_buf_t *buf,
    es_ekf_t *ekf_live,
    const ekf_noise_t *noise,
    float meas_ts_ms,
    float gnss_x, float gnss_y, float gnss_z_enu,
    float R_gnss_xy, float R_gnss_z,
    float R_baro, float R_mag,
    float gate_thresh,
    float *nis_x_out,
    prof_stats_t *st
) {
    uint64_t t_all_0 = st ? timer_now() : 0;
    int best_idx = -1;
    int steps_back = 0;
    float min_diff = 1e9f;
    int k;

    if (nis_x_out) *nis_x_out = -1.0f;
    if (buf->count == 0) {
        if (st) {
            st->ticks_gnss_replay_total += (timer_now() - t_all_0);
            st->calls_gnss_replay++;
        }
        return false;
    }

    for (k = 0; k < buf->count; ++k) {
        int idx = (buf->head - 1 - k + EKF15_BUF_CAP) % EKF15_BUF_CAP;
        float diff = fabsf(buf->slots[idx].timestamp_ms - meas_ts_ms);
        if (diff < min_diff) {
            min_diff = diff;
            best_idx = idx;
            steps_back = k;
        }
    }

    if (best_idx < 0 || min_diff > 20.0f) {
        if (st) {
            st->ticks_gnss_replay_total += (timer_now() - t_all_0);
            st->calls_gnss_replay++;
        }
        return false;
    }

    es_ekf_t work = buf->slots[best_idx].ekf;
    float y_x = gnss_x - work.x_nom.p[0];
    float y_y = gnss_y - work.x_nom.p[1];
    float y_z = (-gnss_z_enu) - work.x_nom.p[2];
    bool ux, uy, uz;

    if (st) {
        uint64_t t0 = timer_now();
        ux = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_X, y_x, R_gnss_xy, gate_thresh, nis_x_out);
        uy = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Y, y_y, R_gnss_xy, gate_thresh, NULL);
        uz = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Z, y_z, R_gnss_z,  gate_thresh, NULL);
        uint64_t t1 = timer_now();
        st->ticks_bierman_gnss += (t1 - t0);
        st->calls_bierman_gnss += 3;
        st->replay_bierman_calls += 3;
    } else {
        ux = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_X, y_x, R_gnss_xy, gate_thresh, nis_x_out);
        uy = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Y, y_y, R_gnss_xy, gate_thresh, NULL);
        uz = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Z, y_z, R_gnss_z,  gate_thresh, NULL);
    }

    if (!ux && !uy && !uz) {
        if (st) {
            st->ticks_gnss_replay_total += (timer_now() - t_all_0);
            st->calls_gnss_replay++;
        }
        return false;
    }

    if (st) {
        uint64_t t0 = timer_now();
        ekf_inject_and_reset(&work);
        st->ticks_inject += (timer_now() - t0);
        st->calls_inject++;
        st->replay_inject_calls++;
    } else {
        ekf_inject_and_reset(&work);
    }

    for (k = steps_back; k >= 0; --k) {
        int idx = (buf->head - 1 - k + EKF15_BUF_CAP) % EKF15_BUF_CAP;
        ekf15_hist_slot_t *slot = &buf->slots[idx];

        slot->ekf = work;
        step_predict_and_thornton_prof(
            &work, slot->ax_enu, slot->ay_enu, slot->az_enu, slot->wz, slot->dt, noise, st, true
        );
        if (slot->baro_valid == 1) {
            float y_baro = (-slot->baro_z) - work.x_nom.p[2];
            bool ok_b;
            if (st) {
                uint64_t t0 = timer_now();
                ok_b = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Z, y_baro, R_baro, gate_thresh, NULL);
                st->ticks_bierman_baro += (timer_now() - t0);
                st->calls_bierman_baro++;
                st->replay_bierman_calls++;
                if (ok_b) {
                    t0 = timer_now();
                    ekf_inject_and_reset(&work);
                    st->ticks_inject += (timer_now() - t0);
                    st->calls_inject++;
                    st->replay_inject_calls++;
                }
            } else {
                if (ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Z, y_baro, R_baro, gate_thresh, NULL)) {
                    ekf_inject_and_reset(&work);
                }
            }
        }
        if (slot->mag_valid == 1) {
            float y_yaw = wrap_pi(slot->mag_yaw - quat_to_yaw(work.x_nom.q));
            bool ok_m;
            if (st) {
                uint64_t t0 = timer_now();
                ok_m = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DTH_Z, y_yaw, R_mag, gate_thresh, NULL);
                st->ticks_bierman_mag += (timer_now() - t0);
                st->calls_bierman_mag++;
                st->replay_bierman_calls++;
                if (ok_m) {
                    t0 = timer_now();
                    ekf_inject_and_reset(&work);
                    st->ticks_inject += (timer_now() - t0);
                    st->calls_inject++;
                    st->replay_inject_calls++;
                }
            } else {
                if (ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DTH_Z, y_yaw, R_mag, gate_thresh, NULL)) {
                    ekf_inject_and_reset(&work);
                }
            }
        }
    }

    *ekf_live = work;
    if (st) {
        st->ticks_gnss_replay_total += (timer_now() - t_all_0);
        st->calls_gnss_replay++;
    }
    return true;
}

static double run_one_trajectory(int n_rows, prof_stats_t *st) {
    static ekf15_delay_buf_t delay_buf;
    static es_ekf_t ekf;
    const ekf_noise_t noise = { 0.005f, 0.005f, 1.0e-3f, 1.0e-4f };
    const float R_baro    = 0.35f * 0.35f;
    const float R_mag     = 0.05f * 0.05f;
    const float R_gnss_xy = 1.50f * 1.50f;
    const float R_gnss_z  = 2.80f * 2.80f;
    const float gate      = MAHALANOBIS_THRESH_1DOF;
    int i;
    double checksum = 0.0;

    init_ekf_tuned(&ekf, &g_rows[0]);
    ekf15_buf_init(&delay_buf);

    for (i = 0; i < n_rows; ++i) {
        const csv_row_t *r = &g_rows[i];
        float nis_baro = -1.0f;
        float nis_gnss_x = -1.0f;

        ekf15_buf_push(&delay_buf, r->t_ms, &ekf, r->ax, r->ay, r->az, r->wz, r->dt,
                       r->baro_valid, r->baro_z, r->mag_valid, r->mag_yaw);

        step_predict_and_thornton_prof(&ekf, r->ax, r->ay, r->az, r->wz, r->dt, &noise, st, false);

        if (r->baro_valid == 1) {
            float y_baro = (-r->baro_z) - ekf.x_nom.p[2];
            bool ok_b;
            if (st) {
                uint64_t t0 = timer_now();
                ok_b = ekf_bridge_bierman_scalar_update_sparse(&ekf, IDX_DP_Z, y_baro, R_baro, gate, &nis_baro);
                st->ticks_bierman_baro += (timer_now() - t0);
                st->calls_bierman_baro++;
                if (ok_b) {
                    t0 = timer_now();
                    ekf_inject_and_reset(&ekf);
                    st->ticks_inject += (timer_now() - t0);
                    st->calls_inject++;
                }
            } else {
                if (ekf_bridge_bierman_scalar_update_sparse(&ekf, IDX_DP_Z, y_baro, R_baro, gate, &nis_baro)) {
                    ekf_inject_and_reset(&ekf);
                }
            }
        }

        if (r->mag_valid == 1) {
            float y_yaw = wrap_pi(r->mag_yaw - quat_to_yaw(ekf.x_nom.q));
            bool ok_m;
            if (st) {
                uint64_t t0 = timer_now();
                ok_m = ekf_bridge_bierman_scalar_update_sparse(&ekf, IDX_DTH_Z, y_yaw, R_mag, gate, NULL);
                st->ticks_bierman_mag += (timer_now() - t0);
                st->calls_bierman_mag++;
                if (ok_m) {
                    t0 = timer_now();
                    ekf_inject_and_reset(&ekf);
                    st->ticks_inject += (timer_now() - t0);
                    st->calls_inject++;
                }
            } else {
                if (ekf_bridge_bierman_scalar_update_sparse(&ekf, IDX_DTH_Z, y_yaw, R_mag, gate, NULL)) {
                    ekf_inject_and_reset(&ekf);
                }
            }
        }

        if (r->gnss_valid == 1) {
            (void)apply_delayed_gnss_prof(
                &delay_buf, &ekf, &noise,
                r->gnss_ts_ms, r->gnss_x, r->gnss_y, r->gnss_z,
                R_gnss_xy, R_gnss_z, R_baro, R_mag, gate, &nis_gnss_x, st
            );
        }

        checksum += (double)ekf.x_nom.p[0] + (double)ekf.D[0] + (double)nis_baro + (double)nis_gnss_x;
    }
    return checksum;
}

static double adj_us(uint64_t raw_ticks, uint64_t calls, double ovh_ticks) {
    double net = (double)raw_ticks - (double)calls * ovh_ticks;
    if (net < 0.0) net = 0.0;
    return ticks_to_us(net);
}

int main(int argc, char **argv) {
    const char *in_path = (argc > 1) ? argv[1] : "datasets/flight_input.csv";
    const int n_iters = (argc > 2) ? atoi(argv[2]) : DEFAULT_ITERS;
    int n_rows, it;
    volatile double sink = 0.0;
    prof_stats_t st;
    double ovh_ticks;

    timer_init();
    n_rows = load_csv(in_path);
    if (n_rows <= 0) {
        return 1;
    }

    ovh_ticks = calibrate_timer_overhead_ticks();

    /* Warmup (3 runs) to stabilize CPU boost clocks and L1/L2 caches */
    for (it = 0; it < 3; ++it) {
        sink += run_one_trajectory(n_rows, NULL);
    }

    /* Pass 1: Uninstrumented end-to-end wall-clock measurement */
    uint64_t t_wall_0 = timer_now();
    for (it = 0; it < n_iters; ++it) {
        sink += run_one_trajectory(n_rows, NULL);
    }
    uint64_t t_wall_1 = timer_now();
    double wall_ms_per_run = ticks_to_us((double)(t_wall_1 - t_wall_0)) / (1000.0 * (double)n_iters);

    /* Pass 2: Instrumented per-submodule profiling */
    memset(&st, 0, sizeof(st));
    uint64_t t_inst_0 = timer_now();
    for (it = 0; it < n_iters; ++it) {
        sink += run_one_trajectory(n_rows, &st);
    }
    st.ticks_total_instrumented = timer_now() - t_inst_0;

    /* Compute per-run (2000-step flight) averages with timer-overhead compensation */
    double inv_n = 1.0 / (double)n_iters;
    double ms_predict   = adj_us(st.ticks_predict,      st.calls_predict,      ovh_ticks) * inv_n / 1000.0;
    double ms_thornton  = adj_us(st.ticks_thornton,     st.calls_thornton,     ovh_ticks) * inv_n / 1000.0;
    double ms_b_baro    = adj_us(st.ticks_bierman_baro, st.calls_bierman_baro, ovh_ticks) * inv_n / 1000.0;
    double ms_b_mag     = adj_us(st.ticks_bierman_mag,  st.calls_bierman_mag,  ovh_ticks) * inv_n / 1000.0;
    double ms_b_gnss    = adj_us(st.ticks_bierman_gnss, st.calls_bierman_gnss / 3, ovh_ticks) * inv_n / 1000.0;
    double ms_b_total   = ms_b_baro + ms_b_mag + ms_b_gnss;
    double ms_inject    = adj_us(st.ticks_inject,       st.calls_inject,       ovh_ticks) * inv_n / 1000.0;

    uint64_t c_predict  = st.calls_predict / (uint64_t)n_iters;
    uint64_t c_thornton = st.calls_thornton / (uint64_t)n_iters;
    uint64_t c_b_baro   = st.calls_bierman_baro / (uint64_t)n_iters;
    uint64_t c_b_mag    = st.calls_bierman_mag / (uint64_t)n_iters;
    uint64_t c_b_gnss   = st.calls_bierman_gnss / (uint64_t)n_iters;
    uint64_t c_b_total  = c_b_baro + c_b_mag + c_b_gnss;
    uint64_t c_inject   = st.calls_inject / (uint64_t)n_iters;
    uint64_t c_replay   = st.calls_gnss_replay / (uint64_t)n_iters;

    /* Total instrumented time minus all inner timer-pair calls */
    uint64_t inner_timer_pairs = st.calls_predict + st.calls_thornton +
                                 st.calls_bierman_baro + st.calls_bierman_mag +
                                 (st.calls_bierman_gnss / 3) + st.calls_inject +
                                 st.calls_gnss_replay;
    double inst_net_ms = adj_us(st.ticks_total_instrumented, inner_timer_pairs, ovh_ticks) * inv_n / 1000.0;

    /* Inclusive GNSS replay time (compensated for inner timers executed inside replay) */
    uint64_t replay_inner_pairs = st.replay_predict_calls + st.replay_thornton_calls +
                                  (st.replay_bierman_calls - 2 * (st.calls_bierman_gnss / 3)) +
                                  st.replay_inject_calls + st.calls_gnss_replay;
    double ms_replay_incl = adj_us(st.ticks_gnss_replay_total, replay_inner_pairs, ovh_ticks) * inv_n / 1000.0;

    double ms_measured_sum = ms_predict + ms_thornton + ms_b_total + ms_inject;
    double ms_base = (wall_ms_per_run > ms_measured_sum) ? wall_ms_per_run : inst_net_ms;
    double ms_other = ms_base - ms_measured_sum;
    if (ms_other < 0.0) ms_other = 0.0;

    printf("==================================================================================\n");
    printf("   15-STATE ES-EKF SUB-MODULE COMPUTATION PROFILE (-O2, %d runs x %d steps)\n", n_iters, n_rows);
    printf("==================================================================================\n");
    printf("Timer pair overhead (calibrated) : %.3f us (%.1f ns)\n",
           ticks_to_us(ovh_ticks), ticks_to_us(ovh_ticks) * 1000.0);
    printf("Uninstrumented Wall-Clock / 2000 : %.4f ms  (%.2f us/step, %.0f Hz max throughput)\n",
           wall_ms_per_run, wall_ms_per_run * 1000.0 / (double)n_rows,
           (double)n_rows / (wall_ms_per_run / 1000.0));
    printf("Instrumented Net Time     / 2000 : %.4f ms\n", inst_net_ms);
    printf("Anti-DCE Checksum                : %.4f\n\n", (double)sink);

    printf("%-38s %8s %12s %14s %9s\n",
           "Sub-Module (Exclusive)", "Calls", "Avg (us)", "Total (ms)", "Share (%)");
    printf("----------------------------------------------------------------------------------\n");
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "Predict (Role 1: ekf_predict)",
           (unsigned long long)c_predict,
           (ms_predict * 1000.0) / (double)c_predict,
           ms_predict, 100.0 * ms_predict / ms_base);
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "Thornton MWGS (Role 3 via bridge)",
           (unsigned long long)c_thornton,
           (ms_thornton * 1000.0) / (double)c_thornton,
           ms_thornton, 100.0 * ms_thornton / ms_base);
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "Bierman Sparse - Baro (Role 3)",
           (unsigned long long)c_b_baro,
           (ms_b_baro * 1000.0) / (double)c_b_baro,
           ms_b_baro, 100.0 * ms_b_baro / ms_base);
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "Bierman Sparse - Mag (Role 3)",
           (unsigned long long)c_b_mag,
           (ms_b_mag * 1000.0) / (double)c_b_mag,
           ms_b_mag, 100.0 * ms_b_mag / ms_base);
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "Bierman Sparse - GNSS XYZ (Role 3)",
           (unsigned long long)c_b_gnss,
           (ms_b_gnss * 1000.0) / (double)c_b_gnss,
           ms_b_gnss, 100.0 * ms_b_gnss / ms_base);
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "  [Subtotal] Bierman Scalar Update",
           (unsigned long long)c_b_total,
           (ms_b_total * 1000.0) / (double)c_b_total,
           ms_b_total, 100.0 * ms_b_total / ms_base);
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "Error Inject & Reset (Role 2)",
           (unsigned long long)c_inject,
           (ms_inject * 1000.0) / (double)c_inject,
           ms_inject, 100.0 * ms_inject / ms_base);
    printf("%-38s %8s %12s %14.4f %8.2f%%\n",
           "Other (Coord Adapt, RingBuf, Ctrl)",
           "-", "-", ms_other, 100.0 * ms_other / ms_base);
    printf("----------------------------------------------------------------------------------\n");
    printf("%-38s %8s %12s %14.4f %8.2f%%\n\n",
           "TOTAL (2000-step flight)", "-", "-", ms_base, 100.0);

    printf("=== INCLUSIVE METRIC: DELAYED GNSS REWIND/REPLAY OVERHEAD ===\n");
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "apply_delayed_gnss_15dof (Inclusive)",
           (unsigned long long)c_replay,
           (ms_replay_incl * 1000.0) / (double)c_replay,
           ms_replay_incl, 100.0 * ms_replay_incl / ms_base);
    printf("  Calls triggered INSIDE GNSS replay  : Predict=%llu, Thornton=%llu, Bierman=%llu, Inject=%llu\n",
           (unsigned long long)(st.replay_predict_calls / (uint64_t)n_iters),
           (unsigned long long)(st.replay_thornton_calls / (uint64_t)n_iters),
           (unsigned long long)(st.replay_bierman_calls / (uint64_t)n_iters),
           (unsigned long long)(st.replay_inject_calls / (uint64_t)n_iters));
    printf("  Calls in main loop (non-replay)     : Predict=%llu, Thornton=%llu, Bierman=%llu, Inject=%llu\n",
           (unsigned long long)(c_predict - st.replay_predict_calls / (uint64_t)n_iters),
           (unsigned long long)(c_thornton - st.replay_thornton_calls / (uint64_t)n_iters),
           (unsigned long long)(c_b_total - st.replay_bierman_calls / (uint64_t)n_iters),
           (unsigned long long)(c_inject - st.replay_inject_calls / (uint64_t)n_iters));
    printf("==================================================================================\n");

    return 0;
}
