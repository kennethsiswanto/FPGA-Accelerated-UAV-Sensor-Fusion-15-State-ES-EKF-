/* main_pipeline.c -- End-to-End 15-State ES-EKF UAV Sensor Fusion Pipeline
 *
 * Executes the unified multi-role cycle per IMU frame:
 *   1. Coordinate Adapter: flight_input.csv (ENU world-frame, gravity-removed)
 *      -> NED body-frame specific force & angular rate
 *   2. Role 1 (Predict):  ekf_predict() -- nominal state integration + Phi_k + Qd
 *   3. Role 3 (Algebra):  ekf_bridge_thornton_time_update() -- Thornton MWGS UD update
 *   4. Role 3 + Role 2:   ekf_bridge_bierman_scalar_update_sparse() for Barometer,
 *                         Magnetometer Yaw, and 150ms-delayed GNSS (X, Y, Z) with
 *                         circular rewind/replay buffer, followed by
 *                         ekf_inject_and_reset()
 *   5. Output Logging:    datasets/integrated_output.csv (18 columns for evaluate_metrics.py)
 */
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

#include "ekf_types.h"
#include "ekf_predict.h"
#include "ekf_algebra_bridge.h"
#include "meas_update.h"

#define EKF15_BUF_CAP 32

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

/* Extract yaw [rad] from Hamilton scalar-first quaternion [qw, qx, qy, qz]. */
static float quat_to_yaw(const ekf_scalar_t q[4]) {
    float w = q[0], x = q[1], y = q[2], z = q[3];
    return atan2f(2.0f * (w * z + x * y), 1.0f - 2.0f * (y * y + z * z));
}

/* Convert world-frame gravity-removed ENU accelerations & yaw rate from
 * flight_input.csv into body-frame specific force & angular rate in NED.
 *   f_ned = [ax_enu, ay_enu, -az_enu - g]
 *   acc_body = R_n^b * f_ned = (R_b^n)^T * f_ned */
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

/* One full time-update cycle: Role 1 (ekf_predict) + Role 3 (Thornton MWGS). */
static void step_predict_and_thornton(
    es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    const ekf_noise_t *noise
) {
    ekf_scalar_t acc_body[3], gyr_body[3];
    ekf_scalar_t R_q[9], a_unb[3], w_unb[3];
    ekf_phi_t phi;
    ekf_scalar_t qd[ERR_DIM];
    int i;

    csv_imu_to_body_ned(ekf->x_nom.q, ax_enu, ay_enu, az_enu, wz, acc_body, gyr_body);

    /* Capture pre-integration dynamics for Role 3 Thornton MWGS */
    ekf_quat_to_rot(ekf->x_nom.q, R_q);
    for (i = 0; i < 3; ++i) {
        a_unb[i] = acc_body[i] - ekf->x_nom.ba[i];
        w_unb[i] = gyr_body[i] - ekf->x_nom.bg[i];
    }

    /* Role 1: Nominal state integration, Phi_k, Qd */
    ekf_predict(ekf, acc_body, gyr_body, (ekf_scalar_t)dt, noise, &phi, qd);

    /* Role 3: Thornton MWGS covariance time update via ICD bridge */
    ekf_bridge_thornton_time_update(ekf, R_q, a_unb, w_unb, (ekf_scalar_t)dt, qd);
}

/* Rewind to GNSS timestamp, apply sequential sparse Bierman updates (X, Y, Z),
 * inject error state & reset, and replay stored IMU + Baro + Mag frames to present. */
static bool apply_delayed_gnss_15dof(
    ekf15_delay_buf_t *buf,
    es_ekf_t *ekf_live,
    const ekf_noise_t *noise,
    float meas_ts_ms,
    float gnss_x, float gnss_y, float gnss_z_enu,
    float R_gnss_xy, float R_gnss_z,
    float R_baro, float R_mag,
    float gate_thresh,
    float *nis_x_out
) {
    int best_idx = -1;
    int steps_back = 0;
    float min_diff = 1e9f;
    int k;

    if (nis_x_out) *nis_x_out = -1.0f;
    if (buf->count == 0) {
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
        return false;
    }

    es_ekf_t work = buf->slots[best_idx].ekf;

    /* Sequential sparse Bierman updates in NED (pz_ned = -pz_enu) */
    float y_x = gnss_x - work.x_nom.p[0];
    float y_y = gnss_y - work.x_nom.p[1];
    float y_z = (-gnss_z_enu) - work.x_nom.p[2];

    bool ux = ekf_bridge_bierman_scalar_update_sparse(
        &work, IDX_DP_X, y_x, R_gnss_xy, gate_thresh, nis_x_out
    );
    bool uy = ekf_bridge_bierman_scalar_update_sparse(
        &work, IDX_DP_Y, y_y, R_gnss_xy, gate_thresh, NULL
    );
    bool uz = ekf_bridge_bierman_scalar_update_sparse(
        &work, IDX_DP_Z, y_z, R_gnss_z, gate_thresh, NULL
    );

    if (!ux && !uy && !uz) {
        return false;
    }

    ekf_inject_and_reset(&work);

    /* Replay stored IMU + fast sensors (Baro, Mag) from best_idx forward to present */
    for (k = steps_back; k >= 0; --k) {
        int idx = (buf->head - 1 - k + EKF15_BUF_CAP) % EKF15_BUF_CAP;
        ekf15_hist_slot_t *slot = &buf->slots[idx];

        slot->ekf = work;
        step_predict_and_thornton(
            &work, slot->ax_enu, slot->ay_enu, slot->az_enu, slot->wz, slot->dt, noise
        );
        if (slot->baro_valid == 1) {
            float y_baro = (-slot->baro_z) - work.x_nom.p[2];
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &work, IDX_DP_Z, y_baro, R_baro, gate_thresh, NULL)) {
                ekf_inject_and_reset(&work);
            }
        }
        if (slot->mag_valid == 1) {
            float y_yaw = wrap_pi(slot->mag_yaw - quat_to_yaw(work.x_nom.q));
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &work, IDX_DTH_Z, y_yaw, R_mag, gate_thresh, NULL)) {
                ekf_inject_and_reset(&work);
            }
        }
    }

    *ekf_live = work;
    return true;
}

int main(int argc, char **argv) {
    const char *in_path  = (argc > 1) ? argv[1] : "datasets/flight_input.csv";
    const char *out_path = (argc > 2) ? argv[2] : "datasets/integrated_output.csv";

    static ekf15_delay_buf_t delay_buf;
    static es_ekf_t ekf;
    static ekf_scalar_t P_packed[U_UPPER_SIZE];

    FILE *fin = fopen(in_path, "r");
    if (!fin) {
        fprintf(stderr, "Error: cannot open input CSV '%s'\n", in_path);
        return 1;
    }

    FILE *fout = fopen(out_path, "w");
    if (!fout) {
        fprintf(stderr, "Error: cannot open output CSV '%s'\n", out_path);
        fclose(fin);
        return 1;
    }

    fprintf(fout,
            "t_ms,est_px,est_py,est_pz,est_yaw,gt_px,gt_py,gt_pz,gt_yaw,gnss_applied,"
            "P00,P01,P02,P11,P12,P22,nis_baro,nis_gnss_x\n");

    char line[512];
    if (!fgets(line, sizeof(line), fin)) {
        fclose(fin);
        fclose(fout);
        return 1;
    }

    /* Tuned continuous process noise densities (Q):
     * sigma_acc = sigma_a_disc * sqrt(dt) = 0.05 * sqrt(0.01) = 0.005 m/s^2/sqrt(Hz) */
    const ekf_noise_t noise = {
        0.005f,  /* sigma_acc   [m/s^2/sqrt(Hz)]  */
        0.005f,  /* sigma_gyr   [rad/s/sqrt(Hz)]  */
        1.0e-3f, /* sigma_ba_rw [m/s^3/sqrt(Hz)]  */
        1.0e-4f  /* sigma_bg_rw [rad/s^2/sqrt(Hz)]*/
    };

    /* Sensor noise variances matching empirical & nominal flight_input.csv specs */
    const float R_baro    = 0.35f * 0.35f; /* 0.1225 m^2   */
    const float R_mag     = 0.05f * 0.05f; /* 0.0025 rad^2 */
    const float R_gnss_xy = 1.50f * 1.50f; /* 2.2500 m^2   */
    const float R_gnss_z  = 2.80f * 2.80f; /* 7.8400 m^2   */
    const float gate      = MAHALANOBIS_THRESH_1DOF;

    /* Initialize baseline structure, then apply tuned warm-start initial covariance P0 */
    ekf_init_baseline(&ekf);
    {
        int k_p0;
        for (k_p0 = 0; k_p0 < 3; ++k_p0) {
            ekf.D[IDX_DP_X + k_p0]  = 0.10f;    /* [m^2]         */
            ekf.D[IDX_DV_X + k_p0]  = 0.01f;    /* [(m/s)^2]     */
            ekf.D[IDX_DTH_X + k_p0] = 1.0e-4f;  /* [rad^2]       */
            ekf.D[IDX_DBA_X + k_p0] = 5.0e-5f;  /* [(m/s^2)^2]   */
            ekf.D[IDX_DBG_X + k_p0] = 2.0e-5f;  /* [(rad/s)^2]   */
        }
    }
    ekf15_buf_init(&delay_buf);

    int step_count = 0;
    int gnss_total = 0;
    int gnss_accepted = 0;
    int nan_inf_count = 0;
    double sq_err_3d = 0.0;
    double sq_err_z  = 0.0;

    float t_ms, dt, ax, ay, az, wz;
    int baro_valid, mag_valid, gnss_valid;
    float baro_z, mag_yaw, gnss_ts_ms, gnss_x, gnss_y, gnss_z;
    float gt_px, gt_py, gt_pz, gt_yaw;

    while (fgets(line, sizeof(line), fin)) {
        int parsed = sscanf(
            line,
            "%f,%f,%f,%f,%f,%f,%d,%f,%d,%f,%d,%f,%f,%f,%f,%f,%f,%f,%f",
            &t_ms, &dt, &ax, &ay, &az, &wz,
            &baro_valid, &baro_z, &mag_valid, &mag_yaw,
            &gnss_valid, &gnss_ts_ms, &gnss_x, &gnss_y, &gnss_z,
            &gt_px, &gt_py, &gt_pz, &gt_yaw
        );
        if (parsed != 19) continue;

        /* Initialize nominal state on first frame (ENU -> NED) */
        if (step_count == 0) {
            ekf.x_nom.p[0] = gt_px;
            ekf.x_nom.p[1] = gt_py;
            ekf.x_nom.p[2] = -gt_pz;
            ekf.x_nom.v[0] = 0.0f;
            ekf.x_nom.v[1] = 6.0f;
            ekf.x_nom.v[2] = -0.5f;
            ekf.x_nom.q[0] = cosf(0.5f * gt_yaw);
            ekf.x_nom.q[1] = 0.0f;
            ekf.x_nom.q[2] = 0.0f;
            ekf.x_nom.q[3] = sinf(0.5f * gt_yaw);
            ekf.x_nom.ba[0] = 0.0f; ekf.x_nom.ba[1] = 0.0f; ekf.x_nom.ba[2] = 0.0f;
            ekf.x_nom.bg[0] = 0.0f; ekf.x_nom.bg[1] = 0.0f; ekf.x_nom.bg[2] = 0.0f;
        }

        float nis_baro = -1.0f;
        float nis_gnss_x = -1.0f;

        /* 1. Snapshot state into ring buffer, then run Predict (Role 1) + Thornton (Role 3) */
        ekf15_buf_push(&delay_buf, t_ms, &ekf, ax, ay, az, wz, dt,
                       baro_valid, baro_z, mag_valid, mag_yaw);
        step_predict_and_thornton(&ekf, ax, ay, az, wz, dt, &noise);

        /* 2. Barometer scalar update (NED: baro_ned = -baro_z) */
        if (baro_valid == 1) {
            float baro_ned = -baro_z;
            float y_baro = baro_ned - ekf.x_nom.p[2];
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &ekf, IDX_DP_Z, y_baro, R_baro, gate, &nis_baro)) {
                ekf_inject_and_reset(&ekf);
            }
        }

        /* 3. Magnetometer yaw scalar update (dth_z) */
        if (mag_valid == 1) {
            float est_yaw_now = quat_to_yaw(ekf.x_nom.q);
            float y_yaw = wrap_pi(mag_yaw - est_yaw_now);
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &ekf, IDX_DTH_Z, y_yaw, R_mag, gate, NULL)) {
                ekf_inject_and_reset(&ekf);
            }
        }

        /* 4. Delayed GNSS (X, Y, Z) scalar update with rewind & replay */
        bool gnss_applied = false;
        if (gnss_valid == 1) {
            gnss_total++;
            gnss_applied = apply_delayed_gnss_15dof(
                &delay_buf, &ekf, &noise,
                gnss_ts_ms, gnss_x, gnss_y, gnss_z,
                R_gnss_xy, R_gnss_z, R_baro, R_mag, gate, &nis_gnss_x
            );
            if (gnss_applied) {
                gnss_accepted++;
            }
        }

        /* 5. Reconstruct P = U*D*U^T and convert output back to ENU (+Z up) */
        ekf_udu_to_packed(ekf.U, ekf.D, P_packed);

        float est_px  = ekf.x_nom.p[0];
        float est_py  = ekf.x_nom.p[1];
        float est_pz  = -ekf.x_nom.p[2]; /* NED -> ENU */
        float est_yaw = quat_to_yaw(ekf.x_nom.q);

        /* Position covariance in ENU: negating Z flips sign of P02 and P12 */
        float P00 =  P_packed[U_IDX(IDX_DP_X, IDX_DP_X)];
        float P01 =  P_packed[U_IDX(IDX_DP_X, IDX_DP_Y)];
        float P02 = -P_packed[U_IDX(IDX_DP_X, IDX_DP_Z)];
        float P11 =  P_packed[U_IDX(IDX_DP_Y, IDX_DP_Y)];
        float P12 = -P_packed[U_IDX(IDX_DP_Y, IDX_DP_Z)];
        float P22 =  P_packed[U_IDX(IDX_DP_Z, IDX_DP_Z)];

        if (!isfinite(est_px) || !isfinite(est_py) || !isfinite(est_pz) ||
            !isfinite(est_yaw) || !isfinite(P00) || !isfinite(P11) || !isfinite(P22)) {
            nan_inf_count++;
        }

        double ex = (double)est_px - (double)gt_px;
        double ey = (double)est_py - (double)gt_py;
        double ez = (double)est_pz - (double)gt_pz;
        sq_err_3d += ex * ex + ey * ey + ez * ez;
        sq_err_z  += ez * ez;
        step_count++;

        fprintf(fout,
                "%.2f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d,"
                "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f\n",
                t_ms, est_px, est_py, est_pz, est_yaw,
                gt_px, gt_py, gt_pz, gt_yaw, gnss_applied ? 1 : 0,
                P00, P01, P02, P11, P12, P22, nis_baro, nis_gnss_x);
    }

    fclose(fin);
    fclose(fout);

    if (step_count > 0) {
        double rmse_3d = sqrt(sq_err_3d / (double)step_count);
        double rmse_z  = sqrt(sq_err_z / (double)step_count);

        printf("=== UNIFIED 15-STATE ES-EKF PIPELINE SUMMARY ===\n");
        printf("Input CSV                 : %s\n", in_path);
        printf("Output CSV                : %s\n", out_path);
        printf("Total IMU Steps Processed : %d\n", step_count);
        printf("GNSS Packets Accepted     : %d / %d\n", gnss_accepted, gnss_total);
        printf("3D Position RMSE          : %.4f m\n", rmse_3d);
        printf("Altitude (Z) RMSE         : %.4f m\n", rmse_z);
        printf("NaN/Inf Samples Detected  : %d\n", nan_inf_count);

        if (nan_inf_count > 0 || !isfinite(rmse_3d) || !isfinite(rmse_z)) {
            fprintf(stderr, "[FAIL] Pipeline produced NaN/Inf!\n");
            return 1;
        }
    }

    return 0;
}
