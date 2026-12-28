#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>

#include "ekf_types.h"
#include "ekf_predict.h"
#include "ekf_algebra_bridge.h"
#include "meas_update.h"

#define CHECK_NEAR(actual, expected, tol, msg)                                 \
    do {                                                                       \
        float _a = (float)(actual);                                            \
        float _e = (float)(expected);                                          \
        if (!isfinite(_a) || fabsf(_a - _e) > (tol)) {                         \
            fprintf(stderr, "[FAIL] %s: got %.6f, expected %.6f (tol %.6f)\n", \
                    (msg), _a, _e, (float)(tol));                              \
            return 1;                                                          \
        }                                                                      \
    } while (0)

#define CHECK_TRUE(cond, msg)                                                  \
    do {                                                                       \
        if (!(cond)) {                                                         \
            fprintf(stderr, "[FAIL] %s\n", (msg));                             \
            return 1;                                                          \
        }                                                                      \
    } while (0)

static void init_test_ekf(es_ekf_t *ekf) {
    ekf_init_baseline(ekf);
    for (int k = 0; k < 3; ++k) {
        ekf->D[IDX_DP_X + k]  = 0.10f;
        ekf->D[IDX_DV_X + k]  = 0.01f;
        ekf->D[IDX_DTH_X + k] = 1.0e-4f;
        ekf->D[IDX_DBA_X + k] = 5.0e-5f;
        ekf->D[IDX_DBG_X + k] = 2.0e-5f;
    }
    ekf->x_nom.q[0] = 1.0f;
    ekf->x_nom.q[1] = 0.0f;
    ekf->x_nom.q[2] = 0.0f;
    ekf->x_nom.q[3] = 0.0f;
}

/* ---- Unit Test 1: wrap_pi & quat_to_yaw --------------------------------- */
static int test_angle_helpers(void) {
    const float PI = 3.14159265f;
    CHECK_NEAR(wrap_pi(0.0f), 0.0f, 1e-5f, "wrap_pi(0)");
    CHECK_NEAR(wrap_pi(3.5f), 3.5f - 2.0f * PI, 1e-4f, "wrap_pi(+3.5)");
    CHECK_NEAR(wrap_pi(-3.5f), -3.5f + 2.0f * PI, 1e-4f, "wrap_pi(-3.5)");

    float yaw_in = 0.7f;
    ekf_scalar_t q[4] = {cosf(0.5f * yaw_in), 0.0f, 0.0f, sinf(0.5f * yaw_in)};
    CHECK_NEAR(quat_to_yaw(q), yaw_in, 1e-5f, "quat_to_yaw(0.7 rad)");

    printf("[PASS] test_angle_helpers\n");
    return 0;
}

/* ---- Unit Test 2: ekf_inject_and_reset ---------------------------------- */
static int test_inject_and_reset(void) {
    es_ekf_t ekf;
    init_test_ekf(&ekf);

    ekf.x_nom.p[0] = 1.0f; ekf.x_nom.p[1] = 2.0f; ekf.x_nom.p[2] = -10.0f;
    ekf.x_nom.v[0] = 0.5f; ekf.x_nom.v[1] = -0.5f; ekf.x_nom.v[2] = 0.1f;

    ekf.dx[IDX_DP_X] = 0.25f;
    ekf.dx[IDX_DV_Y] = -0.10f;
    ekf.dx[IDX_DTH_Z] = 0.08f;
    ekf.dx[IDX_DBA_X] = 0.01f;
    ekf.dx[IDX_DBG_Z] = -0.02f;

    ekf_inject_and_reset(&ekf);

    CHECK_NEAR(ekf.x_nom.p[0], 1.25f, 1e-5f, "inject p_x");
    CHECK_NEAR(ekf.x_nom.v[1], -0.60f, 1e-5f, "inject v_y");
    CHECK_NEAR(ekf.x_nom.ba[0], 0.01f, 1e-5f, "inject ba_x");
    CHECK_NEAR(ekf.x_nom.bg[2], -0.02f, 1e-5f, "inject bg_z");

    float q_norm2 = ekf.x_nom.q[0] * ekf.x_nom.q[0] +
                    ekf.x_nom.q[1] * ekf.x_nom.q[1] +
                    ekf.x_nom.q[2] * ekf.x_nom.q[2] +
                    ekf.x_nom.q[3] * ekf.x_nom.q[3];
    CHECK_NEAR(q_norm2, 1.0f, 1e-4f, "quaternion unit norm after Newton-Raphson");
    CHECK_NEAR(quat_to_yaw(ekf.x_nom.q), 0.08f, 1e-3f, "yaw rotation from dth_z");

    for (int i = 0; i < ERR_DIM; ++i) {
        CHECK_NEAR(ekf.dx[i], 0.0f, 1e-6f, "dx reset to 0");
    }

    /* [UPDATE 2026-12-28 20:03 WIB] Degenerate zero-norm quaternion fallback */
    ekf.x_nom.q[0] = 0.0f; ekf.x_nom.q[1] = 0.0f;
    ekf.x_nom.q[2] = 0.0f; ekf.x_nom.q[3] = 0.0f;
    ekf_inject_and_reset(&ekf);
    CHECK_NEAR(ekf.x_nom.q[0], 1.0f, 1e-6f, "degenerate norm fallback qw=1");
    CHECK_NEAR(ekf.x_nom.q[1], 0.0f, 1e-6f, "degenerate norm fallback qx=0");
    CHECK_NEAR(ekf.x_nom.q[2], 0.0f, 1e-6f, "degenerate norm fallback qy=0");
    CHECK_NEAR(ekf.x_nom.q[3], 0.0f, 1e-6f, "degenerate norm fallback qz=0");

    printf("[PASS] test_inject_and_reset\n");
    return 0;
}

/* [UPDATE 2026-12-28 20:03 WIB] Unit Test 2b: 3-Axis Magnetometer Update -- */
static int test_mag_3axis_update(void) {
    es_ekf_t ekf;
    const ekf_scalar_t m_ref_ned[3] = {0.85f, 0.01f, -0.52f};
    const ekf_scalar_t R_mag[3] = {0.0025f, 0.0025f, 0.0025f};
    ekf_scalar_t q_true[4], R_true[9], z_mag_b[3];
    float nis[3];
    const float true_yaw = 0.12f;

    init_test_ekf(&ekf);
    ekf.D[IDX_DTH_X] = 0.05f;
    ekf.D[IDX_DTH_Y] = 0.05f;
    ekf.D[IDX_DTH_Z] = 0.05f;

    /* True yaw = +0.12 rad while nominal yaw = 0.0 rad -> z_mag_b = R_true^T * m_ref */
    q_true[0] = cosf(0.5f * true_yaw);
    q_true[1] = 0.0f;
    q_true[2] = 0.0f;
    q_true[3] = sinf(0.5f * true_yaw);
    ekf_quat_to_rot(q_true, R_true);
    z_mag_b[0] = R_true[0] * m_ref_ned[0] + R_true[3] * m_ref_ned[1] + R_true[6] * m_ref_ned[2];
    z_mag_b[1] = R_true[1] * m_ref_ned[0] + R_true[4] * m_ref_ned[1] + R_true[7] * m_ref_ned[2];
    z_mag_b[2] = R_true[2] * m_ref_ned[0] + R_true[5] * m_ref_ned[1] + R_true[8] * m_ref_ned[2];

    bool ok = ekf_update_mag_3axis(
        &ekf, z_mag_b, m_ref_ned, R_mag, MAHALANOBIS_THRESH_1DOF, nis
    );
    CHECK_TRUE(ok, "3-axis mag update accepted");
    CHECK_TRUE(quat_to_yaw(ekf.x_nom.q) > 0.08f && quat_to_yaw(ekf.x_nom.q) < 0.14f,
               "3-axis mag corrects yaw toward +0.12 rad");

    float qn2 = ekf.x_nom.q[0] * ekf.x_nom.q[0] + ekf.x_nom.q[1] * ekf.x_nom.q[1] +
                ekf.x_nom.q[2] * ekf.x_nom.q[2] + ekf.x_nom.q[3] * ekf.x_nom.q[3];
    CHECK_NEAR(qn2, 1.0f, 1e-4f, "3-axis mag preserves unit quaternion");

    /* Large magnetic disturbance spike should be gated out */
    ekf_scalar_t z_bad[3] = {5.0f, -5.0f, 5.0f};
    bool bad_ok = ekf_update_mag_3axis(
        &ekf, z_bad, m_ref_ned, R_mag, MAHALANOBIS_THRESH_1DOF, nis
    );
    CHECK_TRUE(!bad_ok, "3-axis mag rejects severe outlier");

    printf("[PASS] test_mag_3axis_update (yaw -> %.4f rad)\n", quat_to_yaw(ekf.x_nom.q));
    return 0;
}

/* [UPDATE 2026-12-28 20:03 WIB] Unit Test 2c: GNSS Position with Lever-Arm  */
static int test_gnss_pos_lever_update(void) {
    es_ekf_t ekf;
    const ekf_scalar_t lever[3] = {0.5f, 0.0f, -0.2f};
    const ekf_scalar_t R_pos[3] = {0.01f, 0.01f, 0.01f};
    float nis[3];

    /* 1. Zero lever-arm sparse path */
    init_test_ekf(&ekf);
    ekf.D[IDX_DP_X] = 1.0f; ekf.D[IDX_DP_Y] = 1.0f; ekf.D[IDX_DP_Z] = 1.0f;
    ekf_scalar_t z0[3] = {1.0f, -0.5f, -10.0f};
    ekf.x_nom.p[2] = -9.5f;
    CHECK_TRUE(ekf_update_gnss_pos_lever(&ekf, z0, NULL, R_pos, MAHALANOBIS_THRESH_1DOF, true, nis),
               "GNSS pos sparse path accepted");
    CHECK_TRUE(ekf.x_nom.p[0] > 0.9f, "GNSS pos sparse updates p_x");

    /* 2. Non-zero lever-arm: tight position cov, loose yaw cov -> yaw shifts right */
    init_test_ekf(&ekf);
    ekf.D[IDX_DP_X] = 1e-4f; ekf.D[IDX_DP_Y] = 1e-4f; ekf.D[IDX_DP_Z] = 1e-4f;
    ekf.D[IDX_DTH_X] = 0.05f; ekf.D[IDX_DTH_Y] = 0.05f; ekf.D[IDX_DTH_Z] = 0.05f;

    /* True yaw = +0.1 rad with p_true = 0: antenna at l=[0.5,0,-0.2] shifts East (+Y) */
    const float yaw_true = 0.10f;
    ekf_scalar_t q_true[4] = {cosf(0.5f * yaw_true), 0.0f, 0.0f, sinf(0.5f * yaw_true)};
    ekf_scalar_t R_true[9], z_ant[3];
    ekf_quat_to_rot(q_true, R_true);
    for (int r = 0; r < 3; ++r) {
        z_ant[r] = R_true[3 * r + 0] * lever[0] +
                   R_true[3 * r + 1] * lever[1] +
                   R_true[3 * r + 2] * lever[2];
    }

    bool ok = ekf_update_gnss_pos_lever(
        &ekf, z_ant, lever, R_pos, MAHALANOBIS_THRESH_1DOF, true, nis
    );
    CHECK_TRUE(ok, "GNSS pos lever-arm update accepted");
    CHECK_TRUE(quat_to_yaw(ekf.x_nom.q) > 0.02f && quat_to_yaw(ekf.x_nom.q) < 0.12f,
               "GNSS pos lever-arm couples East antenna shift into +yaw");

    printf("[PASS] test_gnss_pos_lever_update (yaw -> %.4f rad)\n", quat_to_yaw(ekf.x_nom.q));
    return 0;
}

/* [UPDATE 2026-12-28 20:03 WIB] Unit Test 2d: GNSS Velocity with Lever-Arm  */
static int test_gnss_vel_lever_update(void) {
    es_ekf_t ekf;
    const ekf_scalar_t lever[3] = {0.5f, 0.0f, 0.0f};
    const ekf_scalar_t gyr_b[3] = {0.0f, 0.0f, 1.0f}; /* +1 rad/s yaw -> w x l = [0, +0.5, 0] */
    const ekf_scalar_t R_vel[3] = {0.04f, 0.04f, 0.04f};
    float nis[3];

    /* 1. Exact tangential velocity match -> zero innovation, v stays unchanged */
    init_test_ekf(&ekf);
    ekf.x_nom.v[0] = 2.0f; ekf.x_nom.v[1] = 0.0f; ekf.x_nom.v[2] = 0.0f;
    ekf_scalar_t z_exact[3] = {2.0f, 0.5f, 0.0f};
    CHECK_TRUE(ekf_update_gnss_vel_lever(
                   &ekf, z_exact, gyr_b, lever, R_vel, MAHALANOBIS_THRESH_1DOF, true, nis),
               "GNSS vel lever-arm exact match accepted");
    CHECK_NEAR(ekf.x_nom.v[1], 0.0f, 1e-4f, "GNSS vel lever-arm exact match leaves v_y=0");
    CHECK_NEAR(nis[1], 0.0f, 1e-4f, "GNSS vel lever-arm exact match has zero NIS");

    /* 2. Tight velocity cov, loose bg_z cov: measured v_y = 0.40 (< 0.50) -> +bg_z */
    init_test_ekf(&ekf);
    ekf.D[IDX_DV_X] = 1e-5f; ekf.D[IDX_DV_Y] = 1e-5f; ekf.D[IDX_DV_Z] = 1e-5f;
    ekf.D[IDX_DBG_Z] = 0.04f;
    ekf_scalar_t z_bias[3] = {0.0f, 0.40f, 0.0f};
    CHECK_TRUE(ekf_update_gnss_vel_lever(
                   &ekf, z_bias, gyr_b, lever, R_vel, MAHALANOBIS_THRESH_1DOF, true, nis),
               "GNSS vel lever-arm gyro-bias test accepted");
    CHECK_TRUE(ekf.x_nom.bg[2] > 0.0f, "GNSS vel lever-arm updates bg_z with positive sign");

    printf("[PASS] test_gnss_vel_lever_update (bg_z -> %.4f rad/s)\n", ekf.x_nom.bg[2]);
    return 0;
}

/* ---- Unit Test 3: Sparse Bierman Update & Mahalanobis Outlier Gating ---- */
static int test_bierman_and_gating(void) {
    es_ekf_t ekf;
    init_test_ekf(&ekf);
    ekf.x_nom.p[2] = -50.0f; /* 50 m altitude in NED */
    ekf.D[IDX_DP_Z] = 4.0f;

    float R_baro = 0.35f * 0.35f;
    float nis = -1.0f;

    /* Valid barometer reading: 52.0 m ENU -> -52.0 m NED */
    float y_baro = (-52.0f) - ekf.x_nom.p[2];
    bool ok = ekf_bridge_bierman_scalar_update_sparse(
        &ekf, IDX_DP_Z, y_baro, R_baro, MAHALANOBIS_THRESH_1DOF, &nis
    );
    CHECK_TRUE(ok, "valid baro update accepted");
    CHECK_TRUE(nis > 0.0f && nis < MAHALANOBIS_THRESH_1DOF, "valid baro NIS within gate");

    ekf_inject_and_reset(&ekf);
    CHECK_NEAR(ekf.x_nom.p[2], -51.9406f, 1e-2f, "baro state shift (~51.94 m ENU)");
    CHECK_TRUE(ekf.D[IDX_DP_Z] < 0.2f, "baro variance reduced");

    /* Corrupted GNSS outlier spike on X (+99 m) */
    ekf.x_nom.p[0] = 10.0f;
    ekf.D[IDX_DP_X] = 1.0f;
    float y_spike = 99.0f - ekf.x_nom.p[0];
    float nis_spike = -1.0f;
    bool spike_ok = ekf_bridge_bierman_scalar_update_sparse(
        &ekf, IDX_DP_X, y_spike, 2.25f, MAHALANOBIS_THRESH_1DOF, &nis_spike
    );
    CHECK_TRUE(!spike_ok, "outlier spike rejected by Mahalanobis gate");
    CHECK_TRUE(nis_spike > MAHALANOBIS_THRESH_1DOF, "outlier NIS exceeds gate");
    CHECK_NEAR(ekf.x_nom.p[0], 10.0f, 1e-5f, "p_x unchanged after rejected outlier");

    printf("[PASS] test_bierman_and_gating\n");
    return 0;
}

/* ---- Unit Test 4: 150 ms Delayed GNSS Rewind & Replay ------------------- */
static int test_delayed_gnss_replay(void) {
    static ekf15_delay_buf_t buf;
    es_ekf_t ekf;
    const ekf_noise_t noise = {0.005f, 0.005f, 1.0e-3f, 1.0e-4f};

    init_test_ekf(&ekf);
    ekf15_buf_init(&buf);

    ekf.x_nom.p[0] = 10.0f;
    ekf.x_nom.v[0] = 1.0f;
    ekf.D[IDX_DP_X] = 1.0f;

    /* Simulate 20 IMU steps (200 ms at 100 Hz) */
    const float dt = 0.01f;
    for (int step = 0; step < 20; ++step) {
        float t_ms = (float)(step * 10);
        ekf15_buf_push(&buf, t_ms, &ekf, 0.0f, 0.0f, 0.0f, 0.0f, dt, 0, 0.0f, 0, 0.0f);
        step_predict_and_thornton(&ekf, 0.0f, 0.0f, 0.0f, 0.0f, dt, &noise);
    }

    float px_before = ekf.x_nom.p[0];
    float nis_x = -1.0f;

    /* Delayed GNSS stamped at t=50 ms (150 ms old) reporting x = 11.5 m */
    bool applied = apply_delayed_gnss_15dof(
        &buf, &ekf, &noise,
        50.0f, 11.5f, 0.0f, 0.0f,
        2.25f, 7.84f, 0.1225f, 0.0025f,
        MAHALANOBIS_THRESH_1DOF, &nis_x
    );
    CHECK_TRUE(applied, "delayed GNSS at t=50 ms accepted");
    CHECK_TRUE(isfinite(ekf.x_nom.p[0]) && ekf.x_nom.p[0] > px_before,
               "replayed p_x moved toward GNSS measurement");

    /* Too-old GNSS timestamp (>20 ms outside buffer) should be rejected */
    bool old_ok = apply_delayed_gnss_15dof(
        &buf, &ekf, &noise,
        -500.0f, 11.5f, 0.0f, 0.0f,
        2.25f, 7.84f, 0.1225f, 0.0025f,
        MAHALANOBIS_THRESH_1DOF, NULL
    );
    CHECK_TRUE(!old_ok, "out-of-window delayed GNSS rejected");

    printf("[PASS] test_delayed_gnss_replay (px: %.4f -> %.4f)\n",
           px_before, ekf.x_nom.p[0]);
    return 0;
}

/* ---- Integration Test: Full 15-State CSV Trajectory Verification -------- */
static int test_csv_trajectory(const char *in_path, const char *out_path) {
    static ekf15_delay_buf_t delay_buf;
    static es_ekf_t ekf;
    static ekf_scalar_t P_packed[U_UPPER_SIZE];

    FILE *fin = fopen(in_path, "r");
    if (!fin) {
        fprintf(stderr, "[SKIP] Could not open %s (unit tests still passed).\n", in_path);
        return 0;
    }

    FILE *fout = fopen(out_path, "w");
    if (!fout) {
        fprintf(stderr, "[FAIL] Could not open %s for writing.\n", out_path);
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

    const ekf_noise_t noise = {0.005f, 0.005f, 1.0e-3f, 1.0e-4f};
    const float R_baro    = 0.35f * 0.35f;
    const float R_mag     = 0.05f * 0.05f;
    const float R_gnss_xy = 1.50f * 1.50f;
    const float R_gnss_z  = 2.80f * 2.80f;
    const float gate      = MAHALANOBIS_THRESH_1DOF;

    init_test_ekf(&ekf);
    ekf15_buf_init(&delay_buf);

    int step_count = 0, gnss_total = 0, gnss_accepted = 0, nan_inf_count = 0;
    double sq_err_3d = 0.0, sq_err_z = 0.0;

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
        }

        float nis_baro = -1.0f, nis_gnss_x = -1.0f;

        ekf15_buf_push(&delay_buf, t_ms, &ekf, ax, ay, az, wz, dt,
                       baro_valid, baro_z, mag_valid, mag_yaw);
        step_predict_and_thornton(&ekf, ax, ay, az, wz, dt, &noise);

        if (baro_valid == 1) {
            float y_baro = (-baro_z) - ekf.x_nom.p[2];
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &ekf, IDX_DP_Z, y_baro, R_baro, gate, &nis_baro)) {
                ekf_inject_and_reset(&ekf);
            }
        }

        if (mag_valid == 1) {
            float y_yaw = wrap_pi(mag_yaw - quat_to_yaw(ekf.x_nom.q));
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &ekf, IDX_DTH_Z, y_yaw, R_mag, gate, NULL)) {
                ekf_inject_and_reset(&ekf);
            }
        }

        bool gnss_applied = false;
        if (gnss_valid == 1) {
            gnss_total++;
            gnss_applied = apply_delayed_gnss_15dof(
                &delay_buf, &ekf, &noise,
                gnss_ts_ms, gnss_x, gnss_y, gnss_z,
                R_gnss_xy, R_gnss_z, R_baro, R_mag, gate, &nis_gnss_x
            );
            if (gnss_applied) gnss_accepted++;
        }

        ekf_udu_to_packed(ekf.U, ekf.D, P_packed);

        float est_px  = ekf.x_nom.p[0];
        float est_py  = ekf.x_nom.p[1];
        float est_pz  = -ekf.x_nom.p[2];
        float est_yaw = quat_to_yaw(ekf.x_nom.q);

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

    if (step_count == 0) {
        fprintf(stderr, "[FAIL] No rows processed from %s.\n", in_path);
        return 1;
    }

    double rmse_3d = sqrt(sq_err_3d / (double)step_count);
    double rmse_z  = sqrt(sq_err_z / (double)step_count);

    printf("=== ROLE 2 (15-STATE) TRAJECTORY VERIFICATION SUMMARY ===\n");
    printf("Total IMU Steps Processed : %d\n", step_count);
    printf("GNSS Packets Accepted     : %d / %d\n", gnss_accepted, gnss_total);
    printf("3D Position RMSE          : %.4f m\n", rmse_3d);
    printf("Altitude (Z) RMSE         : %.4f m\n", rmse_z);
    printf("NaN/Inf Samples Detected  : %d\n", nan_inf_count);
    printf("Detailed log saved to     : %s\n", out_path);

    if (nan_inf_count > 0 || !isfinite(rmse_3d) || !isfinite(rmse_z) ||
        rmse_3d > 2.0 || gnss_accepted == 0) {
        fprintf(stderr, "[FAIL] 15-state trajectory verification failed.\n");
        return 1;
    }

    printf("[PASS] test_csv_trajectory\n");
    return 0;
}

int main(int argc, char **argv) {
    const char *in_path  = (argc > 1) ? argv[1] : "datasets/flight_input.csv";
    const char *out_path = (argc > 2) ? argv[2] : "ekf15_output.csv";

    if (test_angle_helpers() != 0)         return 1;
    if (test_inject_and_reset() != 0)      return 1;
    if (test_mag_3axis_update() != 0)      return 1;
    if (test_gnss_pos_lever_update() != 0) return 1;
    if (test_gnss_vel_lever_update() != 0) return 1;
    if (test_bierman_and_gating() != 0)    return 1;
    if (test_delayed_gnss_replay() != 0)   return 1;
    if (test_csv_trajectory(in_path, out_path) != 0) return 1;

    printf("[PASS] All 15-state Role 2 unit & integration tests passed.\n");
    return 0;
}
