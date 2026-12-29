/* main_pipeline.c -- End-to-End 15-State ES-EKF UAV Sensor Fusion Pipeline (v2)
 *
 * Executes the unified multi-role cycle per IMU frame:
 *   1. Input Validation (Role 5): isfinite() check on all CSV sensor channels
 *   2. Full Soft-Reset / Init (Role 5): ekf_system_reset_init() + automatic initial
 *      velocity estimation from first 2 frames (p1 - p0)/dt (fallback [0,0,0])
 *   3. Coordinate Adapter (Role 1): right-handed ENU->NED & FLU->FRD (ekf_frame.h)
 *   4. Role 1 (Predict):  ekf_predict() -- dt check, quat guard, Phi_k & qd[12]
 *   5. Role 3 (Algebra):  ekf_bridge_thornton_time_update() -- Thornton MWGS UD
 *   6. Role 3 + Role 2:   ekf_bridge_bierman_scalar_update_sparse() for Barometer,
 *                         Magnetometer Yaw, and 150ms-delayed GNSS (E, N, D) with
 *                         circular rewind/replay buffer, followed by
 *                         ekf_inject_and_reset()
 *   7. Output Logging:    datasets/integrated_output.csv (18 columns for evaluate_metrics.py)
 */
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

#include "ekf_types.h"
#include "ekf_predict.h"
#include "ekf_frame.h"
#include "ekf_algebra_bridge.h"
#include "meas_update.h"

typedef struct {
    float t_ms, dt, ax, ay, az, wz;
    int baro_valid, mag_valid, gnss_valid;
    float baro_z, mag_yaw, gnss_ts_ms, gnss_x, gnss_y, gnss_z;
    float gt_px, gt_py, gt_pz, gt_yaw;
} csv_frame_t;

static bool parse_and_validate_frame(
    const char *line,
    csv_frame_t *out,
    int *input_rejected,
    int *sensor_rejected
) {
    int parsed = sscanf(
        line,
        "%f,%f,%f,%f,%f,%f,%d,%f,%d,%f,%d,%f,%f,%f,%f,%f,%f,%f,%f",
        &out->t_ms, &out->dt, &out->ax, &out->ay, &out->az, &out->wz,
        &out->baro_valid, &out->baro_z, &out->mag_valid, &out->mag_yaw,
        &out->gnss_valid, &out->gnss_ts_ms, &out->gnss_x, &out->gnss_y, &out->gnss_z,
        &out->gt_px, &out->gt_py, &out->gt_pz, &out->gt_yaw
    );
    if (parsed != 19) {
        return false;
    }

    /* Role 5 #1: Validate finiteness on all core IMU, timing, and GT channels */
    if (!isfinite((double)out->t_ms) || !isfinite((double)out->dt) ||
        !isfinite((double)out->ax)   || !isfinite((double)out->ay) ||
        !isfinite((double)out->az)   || !isfinite((double)out->wz) ||
        !isfinite((double)out->gt_px) || !isfinite((double)out->gt_py) ||
        !isfinite((double)out->gt_pz) || !isfinite((double)out->gt_yaw)) {
        if (input_rejected) (*input_rejected)++;
        return false;
    }

    /* Validate optional aiding sensor channels individually before entering filter */
    if (out->baro_valid == 1 && !isfinite((double)out->baro_z)) {
        out->baro_valid = 0;
        if (sensor_rejected) (*sensor_rejected)++;
    }
    if (out->mag_valid == 1 && !isfinite((double)out->mag_yaw)) {
        out->mag_valid = 0;
        if (sensor_rejected) (*sensor_rejected)++;
    }
    if (out->gnss_valid == 1 &&
        (!isfinite((double)out->gnss_ts_ms) || !isfinite((double)out->gnss_x) ||
         !isfinite((double)out->gnss_y)     || !isfinite((double)out->gnss_z))) {
        out->gnss_valid = 0;
        if (sensor_rejected) (*sensor_rejected)++;
    }

    return true;
}

static bool read_next_valid_frame(
    FILE *fin,
    csv_frame_t *out,
    int *input_rejected,
    int *sensor_rejected
) {
    char line[512];
    while (fgets(line, sizeof(line), fin)) {
        if (parse_and_validate_frame(line, out, input_rejected, sensor_rejected)) {
            return true;
        }
    }
    return false;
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

    {
        char header[512];
        if (!fgets(header, sizeof(header), fin)) {
            fprintf(stderr, "Error: empty input CSV '%s'\n", in_path);
            fclose(fin);
            fclose(fout);
            return 1;
        }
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

    int input_rejected = 0;
    int sensor_rejected = 0;
    csv_frame_t frame0, frame1, cur;
    bool has_frame0 = read_next_valid_frame(fin, &frame0, &input_rejected, &sensor_rejected);
    bool has_frame1 = has_frame0 ? read_next_valid_frame(fin, &frame1, &input_rejected, &sensor_rejected) : false;

    if (!has_frame0) {
        fprintf(stderr, "Error: no valid rows in '%s'\n", in_path);
        fclose(fin);
        fclose(fout);
        return 1;
    }

    /* Role 5 #3: Full soft-reset / init path without hardcoded initial velocity.
     * Estimate v0_ned = (p1_ned - p0_ned) / dt from first 2 frames when valid;
     * otherwise safely fall back to [0, 0, 0] with looser P0_vel = 1.0 (m/s)^2.
     * P0_ba and P0_bg raised to 1.0e-4f to align with Role 3 EKF_D_MIN floor. */
    {
        const ekf_scalar_t p0_enu[3] = { frame0.gt_px, frame0.gt_py, frame0.gt_pz };
        ekf_scalar_t p0_ned[3];
        ekf_scalar_t v0_ned[3] = { 0.0f, 0.0f, 0.0f };
        bool vel_estimated = false;
        ekf_scalar_t d_init[ERR_DIM];
        int k;

        ekf_enu_to_ned(p0_enu, p0_ned);

        if (has_frame1) {
            const ekf_scalar_t p1_enu[3] = { frame1.gt_px, frame1.gt_py, frame1.gt_pz };
            ekf_scalar_t p1_ned[3];
            float dt_init = (frame1.t_ms - frame0.t_ms) * 1.0e-3f;
            if (!(dt_init > 1.0e-5f)) {
                dt_init = frame0.dt;
            }
            ekf_enu_to_ned(p1_enu, p1_ned);
            if (isfinite((double)dt_init) && dt_init > 1.0e-5f) {
                ekf_scalar_t vx = (p1_ned[0] - p0_ned[0]) / dt_init;
                ekf_scalar_t vy = (p1_ned[1] - p0_ned[1]) / dt_init;
                ekf_scalar_t vz = (p1_ned[2] - p0_ned[2]) / dt_init;
                if (isfinite((double)vx) && isfinite((double)vy) && isfinite((double)vz)) {
                    v0_ned[0] = vx;
                    v0_ned[1] = vy;
                    v0_ned[2] = vz;
                    vel_estimated = true;
                }
            }
        }

        for (k = 0; k < 3; ++k) {
            d_init[IDX_DP_X  + k] = 0.10f;                         /* [m^2]         */
            d_init[IDX_DV_X  + k] = vel_estimated ? 0.01f : 1.0f;  /* [(m/s)^2]     */
            d_init[IDX_DTH_X + k] = 1.0e-4f;                       /* [rad^2]       */
            d_init[IDX_DBA_X + k] = 1.0e-4f;                       /* [(m/s^2)^2]   */
            d_init[IDX_DBG_X + k] = 1.0e-4f;                       /* [(rad/s)^2]   */
        }

        ekf_system_reset_init(&ekf, &delay_buf, p0_ned, v0_ned,
                              ekf_yaw_enu_to_ned(frame0.gt_yaw), d_init);
    }

    int step_count = 0;
    int gnss_total = 0;
    int gnss_accepted = 0;
    int nan_inf_count = 0;
    int predict_rejected = 0;
    int max_replay_steps = 0;
    int total_replay_steps = 0;
    double sq_err_3d = 0.0;
    double sq_err_z  = 0.0;
    double sq_err_yaw = 0.0;

    int preloaded_idx = 0;
    for (;;) {
        if (preloaded_idx == 0) {
            cur = frame0;
            preloaded_idx = 1;
        } else if (preloaded_idx == 1 && has_frame1) {
            cur = frame1;
            preloaded_idx = 2;
        } else {
            if (!read_next_valid_frame(fin, &cur, &input_rejected, &sensor_rejected)) {
                break;
            }
        }

        float nis_baro = -1.0f;
        float nis_gnss_x = -1.0f;
        bool gnss_applied = false;
        int replay_steps = 0;

        /* 1. Snapshot state into ring buffer, then run Predict (Role 1) + Thornton (Role 3) */
        ekf15_buf_push(&delay_buf, cur.t_ms, &ekf, cur.ax, cur.ay, cur.az, cur.wz, cur.dt,
                       cur.baro_valid, cur.baro_z, cur.mag_valid, cur.mag_yaw);
        if (!step_predict_and_thornton(&ekf, cur.ax, cur.ay, cur.az, cur.wz, cur.dt, &noise)) {
            predict_rejected++;
        }

        /* 2. Barometer scalar update (NED: baro_ned = -baro_z) */
        if (cur.baro_valid == 1) {
            float baro_ned = -cur.baro_z;
            float y_baro = baro_ned - ekf.x_nom.p[2];
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &ekf, IDX_DP_Z, y_baro, R_baro, gate, &nis_baro)) {
                ekf_inject_and_reset(&ekf);
            }
        }

        /* 3. Magnetometer yaw scalar update (dth_z, ENU yaw -> NED yaw) */
        if (cur.mag_valid == 1) {
            float est_yaw_now = quat_to_yaw(ekf.x_nom.q);
            float y_yaw = wrap_pi(ekf_yaw_enu_to_ned(cur.mag_yaw) - est_yaw_now);
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &ekf, IDX_DTH_Z, y_yaw, R_mag, gate, NULL)) {
                ekf_inject_and_reset(&ekf);
            }
        }

        /* 4. Delayed GNSS (E, N, D) scalar update with rewind & replay */
        if (cur.gnss_valid == 1) {
            gnss_total++;
            gnss_applied = apply_delayed_gnss_15dof_ex(
                &delay_buf, &ekf, &noise,
                cur.gnss_ts_ms, cur.gnss_x, cur.gnss_y, cur.gnss_z,
                R_gnss_xy, R_gnss_z, R_baro, R_mag, gate, &nis_gnss_x, &replay_steps
            );
            if (gnss_applied) {
                gnss_accepted++;
                total_replay_steps += replay_steps;
                if (replay_steps > max_replay_steps) {
                    max_replay_steps = replay_steps;
                }
            }
        }

        /* 5. Reconstruct P = U*D*U^T and convert output back to ENU (+Z up) */
        ekf_udu_to_packed(ekf.U, ekf.D, P_packed);

        {
            ekf_scalar_t p_enu[3];
            ekf_ned_to_enu(ekf.x_nom.p, p_enu);
            float est_px  = p_enu[0];
            float est_py  = p_enu[1];
            float est_pz  = p_enu[2];
            float est_yaw = ekf_yaw_ned_to_enu(quat_to_yaw(ekf.x_nom.q));

            /* Position covariance in ENU: E = NED y, N = NED x, U = -NED z */
            float P00 =  P_packed[U_IDX(IDX_DP_Y, IDX_DP_Y)];
            float P01 =  P_packed[U_IDX(IDX_DP_X, IDX_DP_Y)];
            float P02 = -P_packed[U_IDX(IDX_DP_Y, IDX_DP_Z)];
            float P11 =  P_packed[U_IDX(IDX_DP_X, IDX_DP_X)];
            float P12 = -P_packed[U_IDX(IDX_DP_X, IDX_DP_Z)];
            float P22 =  P_packed[U_IDX(IDX_DP_Z, IDX_DP_Z)];

            if (!isfinite((double)est_px) || !isfinite((double)est_py) ||
                !isfinite((double)est_pz) || !isfinite((double)est_yaw) ||
                !isfinite((double)P00) || !isfinite((double)P11) ||
                !isfinite((double)P22)) {
                nan_inf_count++;
            }

            {
                double ex = (double)est_px - (double)cur.gt_px;
                double ey = (double)est_py - (double)cur.gt_py;
                double ez = (double)est_pz - (double)cur.gt_pz;
                double eyaw = (double)wrap_pi(est_yaw - cur.gt_yaw);
                sq_err_3d  += ex * ex + ey * ey + ez * ez;
                sq_err_z   += ez * ez;
                sq_err_yaw += eyaw * eyaw;
            }
            step_count++;

            fprintf(fout,
                    "%.2f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%d,"
                    "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f\n",
                    (double)cur.t_ms, (double)est_px, (double)est_py, (double)est_pz,
                    (double)est_yaw, (double)cur.gt_px, (double)cur.gt_py, (double)cur.gt_pz,
                    (double)cur.gt_yaw, gnss_applied ? 1 : 0,
                    (double)P00, (double)P01, (double)P02, (double)P11, (double)P12,
                    (double)P22, (double)nis_baro, (double)nis_gnss_x);
        }
    }

    fclose(fin);
    fclose(fout);

    if (step_count > 0) {
        double rmse_3d  = sqrt(sq_err_3d / (double)step_count);
        double rmse_z   = sqrt(sq_err_z / (double)step_count);
        double rmse_yaw = sqrt(sq_err_yaw / (double)step_count) * 57.29577951308232;
        uint32_t clamps = ekf_bridge_get_clamp_count();
        bool err_clamp  = ekf_bridge_get_error_clamp();

        printf("=== UNIFIED 15-STATE ES-EKF PIPELINE SUMMARY (v2) ===\n");
        printf("Input CSV                 : %s\n", in_path);
        printf("Output CSV                : %s\n", out_path);
        printf("Total IMU Steps Processed : %d\n", step_count);
        printf("GNSS Packets Accepted     : %d / %d\n", gnss_accepted, gnss_total);
        printf("3D Position RMSE          : %.4f m\n", rmse_3d);
        printf("Altitude (Z) RMSE         : %.4f m\n", rmse_z);
        printf("Yaw RMSE                  : %.4f deg\n", rmse_yaw);
        printf("IMU Samples Rejected      : %d (CSV non-finite: %d rows, %d sensors)\n",
               predict_rejected, input_rejected, sensor_rejected);
        printf("Role 3 D-Clamp Status     : count=%lu, error_clamp=%d\n",
               (unsigned long)clamps, err_clamp ? 1 : 0);
        printf("Delayed GNSS Replay Depth : max=%d steps/burst (cap=%d), total=%d replayed steps\n",
               max_replay_steps, EKF15_BUF_CAP, total_replay_steps);
        printf("NaN/Inf Samples Detected  : %d\n", nan_inf_count);

        if (nan_inf_count > 0 || !isfinite(rmse_3d) || !isfinite(rmse_z)) {
            fprintf(stderr, "[FAIL] Pipeline produced NaN/Inf!\n");
            return 1;
        }
    }

    return 0;
}
