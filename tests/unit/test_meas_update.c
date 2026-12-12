#include <math.h>
#include <stdio.h>
#include <stdbool.h>
#include "meas_update.h"

int main(int argc, char **argv) {
    const char *in_path = (argc > 1) ? argv[1] : "datasets/flight_input.csv";
    const char *out_path = (argc > 2) ? argv[2] : "ekf_output.csv";

    FILE *fin = fopen(in_path, "r");
    if (!fin) {
        printf("Error: Could not open %s. Run python/prep_trajectory.py first.\n", in_path);
        return 1;
    }

    FILE *fout = fopen(out_path, "w");
    if (!fout) {
        printf("Error: Could not open %s for writing.\n", out_path);
        fclose(fin);
        return 1;
    }

    fprintf(fout, "t_ms,est_px,est_py,est_pz,est_yaw,gt_px,gt_py,gt_pz,gt_yaw,gnss_applied,"
                  "P00,P01,P02,P11,P12,P22,nis_baro,nis_gnss_x\n");

    char line[512];
    // Skip CSV header line
    if (!fgets(line, sizeof(line), fin)) {
        fclose(fin);
        fclose(fout);
        return 1;
    }

    float x[STATE_DIM] = {0};
    float P[STATE_DIM][STATE_DIM] = {{0}};
    for (int i = 0; i < STATE_DIM; i++) P[i][i] = 1.0f;

    float U[STATE_DIM][STATE_DIM];
    float D[STATE_DIM];
    cov_to_ud((const float (*)[STATE_DIM])P, U, D);

    DelayBuffer_t delay_buf;
    buffer_init(&delay_buf);

    // Sensor noise variances matching project specs
    const float R_baro    = 0.35f * 0.35f; // sigma = 0.35 m
    const float R_mag     = 0.05f * 0.05f; // sigma = 0.05 rad
    const float R_gnss_xy = 1.50f * 1.50f; // sigma = 1.50 m
    const float R_gnss_z  = 2.80f * 2.80f; // sigma = 2.80 m

    int step_count = 0;
    int gnss_accepted_count = 0;
    int gnss_total_count = 0;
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

        // Initialize state x on the very first frame from ground truth
        if (step_count == 0) {
            x[0] = gt_px;
            x[1] = gt_py;
            x[2] = gt_pz;
            x[3] = 0.0f;
            x[4] = 6.0f; // Initial tangential velocity for helix (R*omega = 15*0.4)
            x[5] = 0.5f;
            x[6] = gt_yaw;
        }

        float nis_baro = -1.0f;
        float nis_gnss_x = -1.0f;

        // 1. Log current state & IMU input to ring buffer, then propagate forward
        buffer_push(&delay_buf, t_ms, x, (const float (*)[STATE_DIM])U, D, ax, ay, az, wz, dt);
        propagate_imu_step(x, U, D, ax, ay, az, wz, dt);

        // 2. Asynchronous fast sensor updates (Barometer & Magnetometer)
        update_scalar_bierman(x, U, D, baro_z,  R_baro, CH_BARO_Z,  baro_valid == 1, MAHALANOBIS_THRESH_1DOF, &nis_baro);
        update_scalar_bierman(x, U, D, mag_yaw, R_mag,  CH_MAG_YAW, mag_valid == 1,  MAHALANOBIS_THRESH_1DOF, NULL);

        // 3. Delayed GNSS Rewind & Replay update (100-200 ms transport latency)
        bool gnss_applied = false;
        if (gnss_valid == 1) {
            gnss_total_count++;
            gnss_applied = apply_delayed_gnss_update(
                &delay_buf, x, U, D,
                gnss_ts_ms, gnss_x, gnss_y, gnss_z,
                R_gnss_xy, R_gnss_z, true, &nis_gnss_x
            );
            if (gnss_applied) gnss_accepted_count++;
        }

        // 4. Accumulate RMSE metrics against Ground Truth
        double ex = x[0] - gt_px;
        double ey = x[1] - gt_py;
        double ez = x[2] - gt_pz;
        sq_err_3d += (ex * ex + ey * ey + ez * ez);
        sq_err_z  += (ez * ez);
        step_count++;

        // 5. Log trajectory and position covariance to CSV
        ud_to_cov((const float (*)[STATE_DIM])U, D, P);
        fprintf(fout, "%.2f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%d,"
                      "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f\n",
                t_ms, x[0], x[1], x[2], x[6], gt_px, gt_py, gt_pz, gt_yaw, gnss_applied ? 1 : 0,
                P[0][0], P[0][1], P[0][2], P[1][1], P[1][2], P[2][2], nis_baro, nis_gnss_x);
    }

    fclose(fin);
    fclose(fout);

    if (step_count > 0) {
        double rmse_3d = sqrt(sq_err_3d / step_count);
        double rmse_z  = sqrt(sq_err_z / step_count);

        printf("=== ROLE 2 (7-STATE) TRAJECTORY VERIFICATION SUMMARY ===\n");
        printf("Total IMU Steps Processed : %d\n", step_count);
        printf("GNSS Packets Accepted     : %d / %d (Outliers rejected by Mahalanobis gate)\n",
               gnss_accepted_count, gnss_total_count);
        printf("3D Position RMSE          : %.4f m\n", rmse_3d);
        printf("Altitude (Z) RMSE         : %.4f m\n", rmse_z);
        printf("Detailed log saved to     : %s\n", out_path);

        if (!isfinite(rmse_3d) || !isfinite(rmse_z) || rmse_3d > 2.0 || gnss_accepted_count == 0) {
            printf("[FAIL] 7-state measurement update verification failed.\n");
            return 1;
        }
        printf("[PASS] test_meas_update passed.\n");
        return 0;
    }

    printf("[FAIL] No rows processed from %s.\n", in_path);
    return 1;
}
