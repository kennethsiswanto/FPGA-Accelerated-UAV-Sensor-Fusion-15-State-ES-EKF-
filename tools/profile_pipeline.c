/* profile_pipeline.c -- Sub-module Computation & Worst-Case Latency Profiler
 *
 * Preloads datasets/flight_input.csv (2000 IMU frames) into static RAM (zero
 * malloc, zero disk I/O during timing), runs N_ITERS (default 100) full
 * 2000-step trajectories, and measures:
 *   1. Uninstrumented end-to-end baseline (wall-clock time per 2000 steps)
 *   2. Exclusive per-module breakdown (Predict, Thornton, Bierman, Inject, Other)
 *   3. Inclusive Delayed GNSS Rewind/Replay overhead
 *   4. Role 5 #2: Worst-case single-tick latency (blocking GNSS delayed replay
 *      burst vs 10 ms @ 100 Hz IMU real-time deadline, plus 32-step buffer bound)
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
#include "ekf_frame.h"
#include "ekf_algebra_bridge.h"
#include "meas_update.h"

#define MAX_CSV_ROWS  4096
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

/* ---- Right-handed ENU->NED helper (Role 1 ekf_frame.h) ------------------- */

static void csv_imu_to_body_ned_prof(
    const ekf_scalar_t q[4],
    float ax_enu, float ay_enu, float az_enu,
    float wz,
    ekf_scalar_t acc_body[3],
    ekf_scalar_t gyr_body[3]
) {
    ekf_scalar_t R_b2n[9];
    ekf_scalar_t f_ned[3];
    const ekf_scalar_t a_enu[3] = { ax_enu, ay_enu, az_enu };
    const ekf_scalar_t w_flu[3] = { 0.0f, 0.0f, wz };

    ekf_quat_to_rot(q, R_b2n);

    ekf_enu_to_ned(a_enu, f_ned);
    f_ned[2] -= EKF_GRAVITY;

    acc_body[0] = R_b2n[0] * f_ned[0] + R_b2n[3] * f_ned[1] + R_b2n[6] * f_ned[2];
    acc_body[1] = R_b2n[1] * f_ned[0] + R_b2n[4] * f_ned[1] + R_b2n[7] * f_ned[2];
    acc_body[2] = R_b2n[2] * f_ned[0] + R_b2n[5] * f_ned[1] + R_b2n[8] * f_ned[2];

    ekf_flu_to_frd(w_flu, gyr_body);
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

    uint64_t ticks_gnss_replay_total;
    uint64_t calls_gnss_replay;
    uint64_t replay_predict_calls;
    uint64_t replay_thornton_calls;
    uint64_t replay_bierman_calls;
    uint64_t replay_inject_calls;

    /* Role 5 #2: Worst-case delayed GNSS replay & single-tick latency tracking */
    uint64_t max_gnss_replay_ticks;
    uint64_t max_single_tick_ticks;
    uint64_t max_normal_tick_ticks;
    int      max_replay_steps;

    uint64_t ticks_total_instrumented;
} prof_stats_t;

static void init_ekf_tuned(
    es_ekf_t *ekf,
    ekf15_delay_buf_t *buf,
    const csv_row_t *r0,
    const csv_row_t *r1
) {
    const ekf_scalar_t d_init[ERR_DIM] = {
        0.10f, 0.10f, 0.10f,
        0.01f, 0.01f, 0.01f,
        1.0e-4f, 1.0e-4f, 1.0e-4f,
        1.0e-4f, 1.0e-4f, 1.0e-4f,
        1.0e-4f, 1.0e-4f, 1.0e-4f
    };
    const ekf_scalar_t p0_enu[3] = { r0->gt_px, r0->gt_py, r0->gt_pz };
    const ekf_scalar_t p1_enu[3] = { r1->gt_px, r1->gt_py, r1->gt_pz };
    ekf_scalar_t p0_ned[3], p1_ned[3], v0_ned[3];
    float dt_init = (r1->t_ms - r0->t_ms) * 1.0e-3f;
    int k;

    ekf_enu_to_ned(p0_enu, p0_ned);
    ekf_enu_to_ned(p1_enu, p1_ned);
    if (isfinite((double)dt_init) && dt_init > 1.0e-5f) {
        for (k = 0; k < 3; ++k) {
            v0_ned[k] = (p1_ned[k] - p0_ned[k]) / dt_init;
        }
    } else {
        v0_ned[0] = v0_ned[1] = v0_ned[2] = 0.0f;
    }

    ekf_system_reset_init(ekf, buf, p0_ned, v0_ned, ekf_yaw_enu_to_ned(r0->gt_yaw), d_init);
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
    ekf_phi_t phi;
    ekf_scalar_t qd[NOISE_DIM];
    ekf_status_t status;
    uint64_t t0, t1;

    csv_imu_to_body_ned_prof(ekf->x_nom.q, ax_enu, ay_enu, az_enu, wz, acc_body, gyr_body);

    if (st) {
        t0 = timer_now();
        status = ekf_predict(ekf, acc_body, gyr_body, (ekf_scalar_t)dt, noise, &phi, qd);
        t1 = timer_now();
        st->ticks_predict += (t1 - t0);
        st->calls_predict++;
        if (in_replay) st->replay_predict_calls++;
        if (status != EKF_PREDICT_OK) return;

        t0 = timer_now();
        ekf_bridge_thornton_time_update(ekf, &phi, qd);
        t1 = timer_now();
        st->ticks_thornton += (t1 - t0);
        st->calls_thornton++;
        if (in_replay) st->replay_thornton_calls++;
    } else {
        status = ekf_predict(ekf, acc_body, gyr_body, (ekf_scalar_t)dt, noise, &phi, qd);
        if (status == EKF_PREDICT_OK) {
            ekf_bridge_thornton_time_update(ekf, &phi, qd);
        }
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
            uint64_t dt_ticks = timer_now() - t_all_0;
            st->ticks_gnss_replay_total += dt_ticks;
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
            uint64_t dt_ticks = timer_now() - t_all_0;
            st->ticks_gnss_replay_total += dt_ticks;
            st->calls_gnss_replay++;
        }
        return false;
    }

    es_ekf_t work = buf->slots[best_idx].ekf;
    const ekf_scalar_t gnss_enu[3] = { gnss_x, gnss_y, gnss_z_enu };
    ekf_scalar_t gnss_ned[3];
    ekf_enu_to_ned(gnss_enu, gnss_ned);
    float y_e = gnss_ned[1] - work.x_nom.p[1];
    float y_n = gnss_ned[0] - work.x_nom.p[0];
    float y_d = gnss_ned[2] - work.x_nom.p[2];
    bool ux, uy, uz;

    if (st) {
        uint64_t t0 = timer_now();
        ux = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Y, y_e, R_gnss_xy, gate_thresh, nis_x_out);
        uy = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_X, y_n, R_gnss_xy, gate_thresh, NULL);
        uz = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Z, y_d, R_gnss_z,  gate_thresh, NULL);
        uint64_t t1 = timer_now();
        st->ticks_bierman_gnss += (t1 - t0);
        st->calls_bierman_gnss += 3;
        st->replay_bierman_calls += 3;
    } else {
        ux = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Y, y_e, R_gnss_xy, gate_thresh, nis_x_out);
        uy = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_X, y_n, R_gnss_xy, gate_thresh, NULL);
        uz = ekf_bridge_bierman_scalar_update_sparse(&work, IDX_DP_Z, y_d, R_gnss_z,  gate_thresh, NULL);
    }

    if (!ux && !uy && !uz) {
        if (st) {
            uint64_t dt_ticks = timer_now() - t_all_0;
            st->ticks_gnss_replay_total += dt_ticks;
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
            float y_yaw = wrap_pi(ekf_yaw_enu_to_ned(slot->mag_yaw) - quat_to_yaw(work.x_nom.q));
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
        uint64_t dt_ticks = timer_now() - t_all_0;
        st->ticks_gnss_replay_total += dt_ticks;
        st->calls_gnss_replay++;
        if (dt_ticks > st->max_gnss_replay_ticks) {
            st->max_gnss_replay_ticks = dt_ticks;
        }
        if (steps_back + 1 > st->max_replay_steps) {
            st->max_replay_steps = steps_back + 1;
        }
    }
    return true;
}

static double run_one_trajectory(int n_rows, prof_stats_t *st, prof_stats_t *wc_uninst) {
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

    init_ekf_tuned(&ekf, &delay_buf, &g_rows[0], &g_rows[n_rows > 1 ? 1 : 0]);

    for (i = 0; i < n_rows; ++i) {
        const csv_row_t *r = &g_rows[i];
        float nis_baro = -1.0f;
        float nis_gnss_x = -1.0f;
        uint64_t t_tick_0 = wc_uninst ? timer_now() : 0;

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
            float y_yaw = wrap_pi(ekf_yaw_enu_to_ned(r->mag_yaw) - quat_to_yaw(ekf.x_nom.q));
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

        if (wc_uninst) {
            uint64_t tick_dt = timer_now() - t_tick_0;
            if (tick_dt > wc_uninst->max_single_tick_ticks) {
                wc_uninst->max_single_tick_ticks = tick_dt;
            }
            if (r->gnss_valid == 0 && tick_dt > wc_uninst->max_normal_tick_ticks) {
                wc_uninst->max_normal_tick_ticks = tick_dt;
            }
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
    prof_stats_t st, wc_uninst;
    double ovh_ticks;

    timer_init();
    n_rows = load_csv(in_path);
    if (n_rows <= 0) {
        return 1;
    }

    ovh_ticks = calibrate_timer_overhead_ticks();

    /* Warmup (3 runs) */
    for (it = 0; it < 3; ++it) {
        sink += run_one_trajectory(n_rows, NULL, NULL);
    }

    /* Pass 1: Uninstrumented end-to-end wall-clock measurement */
    uint64_t t_wall_0 = timer_now();
    for (it = 0; it < n_iters; ++it) {
        sink += run_one_trajectory(n_rows, NULL, NULL);
    }
    uint64_t t_wall_1 = timer_now();
    double wall_ms_per_run = ticks_to_us((double)(t_wall_1 - t_wall_0)) / (1000.0 * (double)n_iters);

    /* Pass 1b (Role 5 #2): Per-tick worst-case latency (1 timer pair per tick only) */
    memset(&wc_uninst, 0, sizeof(wc_uninst));
    for (it = 0; it < 10; ++it) {
        sink += run_one_trajectory(n_rows, NULL, &wc_uninst);
    }

    /* Pass 2: Instrumented per-submodule profiling */
    memset(&st, 0, sizeof(st));
    uint64_t t_inst_0 = timer_now();
    for (it = 0; it < n_iters; ++it) {
        sink += run_one_trajectory(n_rows, &st, NULL);
    }
    st.ticks_total_instrumented = timer_now() - t_inst_0;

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

    uint64_t inner_timer_pairs = st.calls_predict + st.calls_thornton +
                                 st.calls_bierman_baro + st.calls_bierman_mag +
                                 (st.calls_bierman_gnss / 3) + st.calls_inject +
                                 st.calls_gnss_replay;
    double inst_net_ms = adj_us(st.ticks_total_instrumented, inner_timer_pairs, ovh_ticks) * inv_n / 1000.0;

    uint64_t replay_inner_pairs = st.replay_predict_calls + st.replay_thornton_calls +
                                  (st.replay_bierman_calls - 2 * (st.calls_bierman_gnss / 3)) +
                                  st.replay_inject_calls + st.calls_gnss_replay;
    double ms_replay_incl = adj_us(st.ticks_gnss_replay_total, replay_inner_pairs, ovh_ticks) * inv_n / 1000.0;

    double ms_measured_sum = ms_predict + ms_thornton + ms_b_total + ms_inject;
    double ms_base = (wall_ms_per_run > ms_measured_sum) ? wall_ms_per_run : inst_net_ms;
    double ms_other = ms_base - ms_measured_sum;
    if (ms_other < 0.0) ms_other = 0.0;

    double avg_predict_us  = (ms_predict * 1000.0) / (double)c_predict;
    double avg_thornton_us = (ms_thornton * 1000.0) / (double)c_thornton;
    double avg_replay_us   = (ms_replay_incl * 1000.0) / (double)c_replay;
    double wc_tick_us      = ticks_to_us((double)wc_uninst.max_single_tick_ticks);
    double wc_normal_us    = ticks_to_us((double)wc_uninst.max_normal_tick_ticks);
    double wc_replay_us    = ticks_to_us((double)st.max_gnss_replay_ticks);
    double proj_32_us      = (double)(EKF15_BUF_CAP + 1) * (avg_predict_us + avg_thornton_us)
                           + 3.0 * ((ms_b_gnss * 1000.0) / (double)c_b_gnss);
    const double imu_budget_us = 10000.0; /* 10 ms @ 100 Hz IMU period */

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
           (unsigned long long)c_predict, avg_predict_us,
           ms_predict, 100.0 * ms_predict / ms_base);
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "Thornton MWGS (Role 3 via bridge)",
           (unsigned long long)c_thornton, avg_thornton_us,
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

    printf("=== INCLUSIVE METRIC & WORST-CASE DELAYED GNSS LATENCY (Role 5 #2) ===\n");
    printf("%-38s %8llu %12.4f %14.4f %8.2f%%\n",
           "apply_delayed_gnss_15dof (Inclusive)",
           (unsigned long long)c_replay, avg_replay_us,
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
    printf("  Observed max replay burst depth     : %d steps (hardware cap = %d steps)\n",
           st.max_replay_steps, EKF15_BUF_CAP);
    printf("  Worst-case single tick (no GNSS)    : %.2f us\n", wc_normal_us);
    printf("  Worst-case single tick (with GNSS)  : %.2f us  (%.3f%% of 10 ms @ 100 Hz IMU budget)\n",
           wc_tick_us, 100.0 * wc_tick_us / imu_budget_us);
    printf("  Worst-case GNSS replay burst (inst) : %.2f us  (avg=%.2f us, burst ratio=%.1fx normal step)\n",
           wc_replay_us, avg_replay_us, avg_replay_us / (avg_predict_us + avg_thornton_us));
    printf("  Projected 32-step full-buf replay   : %.2f us  (%.3f%% of 10 ms IMU budget; %s)\n",
           proj_32_us, 100.0 * proj_32_us / imu_budget_us,
           (proj_32_us < imu_budget_us) ? "PASS (<10 ms)" : "RISK (>10 ms, needs chunked/async replay)");
    printf("==================================================================================\n");

    return 0;
}
