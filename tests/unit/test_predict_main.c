/* test_predict_main.c - Test harness for ekf_predict.c (only file that uses stdio).
 *
 *   test_predict static                 60 s at rest, 200 Hz (ICD static test)
 *   test_predict selftest               guards (dt, |q|^2), all-or-nothing rule, aliasing,
 *                                       handoff layout, frame conversions. Prints PASS/FAIL lines.
 *   test_predict cases in.csv out.csv   one prediction per CSV row (used by test T9 in Python)
 *       in  row: x_nom(16), acc(3), gyr(3), dt, P_packed(120)
 *       out row: status(1), x_nom(16), phi(37: dt, A, B, W, R), qd(12), P_packed(120).
 *                After a rejected step phi, qd and P are all zero.
 */
#include <stdio.h>
#include <string.h>
#include "ekf_predict.h"
#include "ekf_frame.h"

#define CASE_IN_LEN (NOM_DIM + 3 + 3 + 1 + U_UPPER_SIZE)   /* 143 values per input row */
#define PHI_LEN     37

static const ekf_noise_t NOISE = { 0.05f, 0.005f, 1.0e-3f, 1.0e-4f };  /* placeholder Qc */

static float absf(float v)
{
    return (v < 0.0f) ? -v : v;
}

/* IMU at rest for 60 s: position must not drift more than 1 mm, P must stay positive. */
static int run_static(void)
{
    static es_ekf_t ekf;
    static ekf_scalar_t P[U_UPPER_SIZE], P_next[U_UPPER_SIZE];
    const ekf_scalar_t acc[3] = { 0.0f, 0.0f, -EKF_GRAVITY };  /* level, at rest */
    const ekf_scalar_t gyr[3] = { 0.0f, 0.0f, 0.0f };
    const ekf_scalar_t dt = 0.005f;                            /* 200 Hz */
    const int steps = 12000;                                   /* 60 s   */
    ekf_phi_t phi;
    ekf_scalar_t qd[NOISE_DIM];
    float max_drift = 0.0f, norm2, min_diag;
    int k, i, bad_steps = 0;

    ekf_init_baseline(&ekf);
    ekf_udu_to_packed(ekf.U, ekf.D, P);
    for (k = 0; k < steps; k++) {
        if (ekf_predict(&ekf, acc, gyr, dt, &NOISE, &phi, qd) != EKF_PREDICT_OK) {
            bad_steps++;
            continue;
        }
        ekf_cov_predict_packed(P, &phi, qd, P_next);
        for (i = 0; i < U_UPPER_SIZE; i++) {
            P[i] = P_next[i];
        }
    }

    for (i = 0; i < 3; i++) {
        if (absf(ekf.x_nom.p[i]) > max_drift) {
            max_drift = absf(ekf.x_nom.p[i]);
        }
    }
    norm2 = ekf.x_nom.q[0] * ekf.x_nom.q[0] + ekf.x_nom.q[1] * ekf.x_nom.q[1] +
            ekf.x_nom.q[2] * ekf.x_nom.q[2] + ekf.x_nom.q[3] * ekf.x_nom.q[3];
    min_diag = P[U_IDX(0, 0)];
    for (i = 1; i < ERR_DIM; i++) {
        if (P[U_IDX(i, i)] < min_diag) {
            min_diag = P[U_IDX(i, i)];
        }
    }

    printf("static_rejected_steps=%d\n", bad_steps);
    printf("static_max_abs_pos_m=%.9g\n", max_drift);
    printf("static_quat_norm2_minus1=%.9g\n", norm2 - 1.0f);
    printf("static_min_P_diag=%.9g\n", min_diag);
    printf("static_P_dp_x=%.9g static_P_dth_z=%.9g\n", P[U_IDX(0, 0)], P[U_IDX(8, 8)]);
    return (bad_steps == 0 && max_drift <= 1.0e-3f && min_diag > 0.0f) ? 0 : 1;
}

/* ---- selftest ------------------------------------------------------------ */

static int failures = 0;

static void check(const char *name, int ok)
{
    printf("%s %s\n", ok ? "PASS" : "FAIL", name);
    if (!ok) {
        failures++;
    }
}

static int same_bytes(const void *a, const void *b, size_t n)
{
    return memcmp(a, b, n) == 0;
}

static int close_to(const ekf_scalar_t *a, const ekf_scalar_t *b, int n, float tol)
{
    int i;
    for (i = 0; i < n; i++) {
        if (!(absf(a[i] - b[i]) <= tol)) {   /* false for NaN */
            return 0;
        }
    }
    return 1;
}

/* A tilted, moving state so that every code path does real work. */
static void tilted_state(es_ekf_t *ekf)
{
    ekf_init_baseline(ekf);
    ekf->x_nom.p[0] = 10.0f;  ekf->x_nom.p[1] = -4.0f;  ekf->x_nom.p[2] = -30.0f;
    ekf->x_nom.v[0] = 5.0f;   ekf->x_nom.v[1] = 1.0f;   ekf->x_nom.v[2] = -0.5f;
    ekf->x_nom.q[0] = 0.8f;   ekf->x_nom.q[1] = 0.2f;   ekf->x_nom.q[2] = -0.4f;  ekf->x_nom.q[3] = 0.4f;
    ekf->x_nom.ba[0] = 0.05f; ekf->x_nom.bg[2] = -0.01f;
}

static void selftest_dt(void)
{
    volatile float zero = 0.0f;                  /* run-time NaN / Inf without constant-folding warnings */
    const float nan_v = zero / zero, inf_v = 1.0f / zero;
    const float bad[] = { 0.0f, -0.005f, nan_v, inf_v, -inf_v, 1.0e-9f, 0.06f, 1.0f };
    const float good[] = { 1.0e-4f, 0.005f, 0.01f, 0.05f };
    const ekf_scalar_t acc[3] = { 0.3f, -0.2f, -9.7f }, gyr[3] = { 0.1f, 0.2f, -0.3f };
    es_ekf_t ekf, before;
    ekf_phi_t phi;
    ekf_scalar_t qd[NOISE_DIM];
    int i, rejected_ok = 1, untouched_ok = 1, accepted_ok = 1;

    for (i = 0; i < (int)(sizeof(bad) / sizeof(bad[0])); i++) {
        tilted_state(&ekf);
        before = ekf;
        if (ekf_predict(&ekf, acc, gyr, bad[i], &NOISE, &phi, qd) != EKF_PREDICT_BAD_DT) {
            rejected_ok = 0;
        }
        if (!same_bytes(&ekf, &before, sizeof(ekf))) {
            untouched_ok = 0;
        }
    }
    for (i = 0; i < (int)(sizeof(good) / sizeof(good[0])); i++) {
        tilted_state(&ekf);
        if (ekf_predict(&ekf, acc, gyr, good[i], &NOISE, &phi, qd) != EKF_PREDICT_OK) {
            accepted_ok = 0;
        }
    }
    check("dt <= 0, NaN, +-Inf, too small and too large are rejected (BAD_DT)", rejected_ok);
    check("a rejected dt leaves the whole filter state unchanged", untouched_ok);
    check("dt = 1e-4, 5e-3, 1e-2 and 5e-2 are accepted", accepted_ok);
}

static void selftest_quat_guard(void)
{
    volatile float zero = 0.0f;
    const float nan_v = zero / zero;
    const ekf_scalar_t unit[4]  = { 1.0f, 0.0f, 0.0f, 0.0f };
    const ekf_scalar_t ok_hi[4] = { 1.1f, 0.0f, 0.0f, 0.0f };   /* norm2 1.21 */
    const ekf_scalar_t low[4]   = { 0.5f, 0.0f, 0.0f, 0.0f };   /* norm2 0.25 */
    const ekf_scalar_t three[4] = { 1.0f, 1.0f, 1.0f, 0.0f };   /* norm2 3: scale would be 0 */
    const ekf_scalar_t big[4]   = { 2.0f, 0.0f, 0.0f, 0.0f };   /* norm2 4: scale would be < 0 (flip) */
    const ekf_scalar_t nan_q[4] = { nan_v, 0.0f, 0.0f, 0.0f };
    ekf_scalar_t q[4];
    int ok = 1, unchanged = 1, i;
    const ekf_scalar_t *rejected[4];

    rejected[0] = low; rejected[1] = three; rejected[2] = big; rejected[3] = nan_q;

    memcpy(q, unit, sizeof(q));
    ok &= (ekf_quat_normalize_taylor(q) == EKF_PREDICT_OK);
    memcpy(q, ok_hi, sizeof(q));
    ok &= (ekf_quat_normalize_taylor(q) == EKF_PREDICT_OK);
    for (i = 0; i < 4; i++) {
        memcpy(q, rejected[i], sizeof(q));
        if (ekf_quat_normalize_taylor(q) != EKF_PREDICT_BAD_QUAT) {
            ok = 0;
        }
        if (i < 3 && !same_bytes(q, rejected[i], sizeof(q))) {
            unchanged = 0;
        }
    }
    check("|q|^2 inside the window is normalized, 0.25 / 3 / 4 / NaN are rejected (BAD_QUAT)", ok);
    check("a rejected quaternion is left unchanged (no collapse or sign flip)", unchanged);
}

static void selftest_atomic(void)
{
    volatile float zero = 0.0f;
    const float nan_v = zero / zero;
    const ekf_scalar_t acc[3] = { 0.3f, -0.2f, -9.7f };
    const ekf_scalar_t spike[3] = { 1000.0f, 0.0f, 0.0f };        /* 1000 rad/s */
    const ekf_scalar_t turn[3] = { 700.0f, 0.0f, 0.0f };          /* 3.5 rad in one step: |q|^2 stays near 1 */
    const ekf_scalar_t nan_gyr[3] = { 0.0f, nan_v, 0.0f };
    es_ekf_t ekf, before;
    ekf_phi_t phi;
    ekf_scalar_t qd[NOISE_DIM];
    int rejected = 1, untouched = 1;

    tilted_state(&ekf);
    before = ekf;
    rejected &= (ekf_predict(&ekf, acc, spike, 0.005f, &NOISE, &phi, qd) == EKF_PREDICT_BAD_QUAT);
    untouched &= same_bytes(&ekf, &before, sizeof(ekf));
    rejected &= (ekf_predict(&ekf, acc, turn, 0.005f, &NOISE, &phi, qd) == EKF_PREDICT_BAD_QUAT);
    untouched &= same_bytes(&ekf, &before, sizeof(ekf));
    rejected &= (ekf_predict(&ekf, acc, nan_gyr, 0.005f, &NOISE, &phi, qd) == EKF_PREDICT_BAD_QUAT);
    untouched &= same_bytes(&ekf, &before, sizeof(ekf));
    check("rotation spikes (1000 and 700 rad/s) and NaN gyro are rejected (BAD_QUAT)", rejected);
    check("a rejected rotation spike leaves p, v and q unchanged (all-or-nothing)", untouched);
}

static void selftest_alias(void)
{
    const ekf_scalar_t p0[4] = { 0.8f, 0.2f, -0.4f, 0.4f };
    const ekf_scalar_t q0[4] = { 0.9f, -0.1f, 0.3f, 0.2f };
    ekf_scalar_t ref[4], got[4], a[4], b[4];
    int ok_r = 1, ok_p = 1, ok_both = 1;

    ekf_quat_mul(p0, q0, ref);

    memcpy(a, p0, sizeof(a)); memcpy(b, q0, sizeof(b));
    ekf_quat_mul(a, b, b);                       /* result written over the second input */
    ok_r = close_to(b, ref, 4, 0.0f);

    memcpy(a, p0, sizeof(a)); memcpy(b, q0, sizeof(b));
    ekf_quat_mul(a, b, a);                       /* result written over the first input */
    ok_p = close_to(a, ref, 4, 0.0f);

    memcpy(a, p0, sizeof(a));
    ekf_quat_mul(a, a, got);                     /* p = q */
    memcpy(b, p0, sizeof(b));
    ekf_quat_mul(b, b, b);                       /* all three the same buffer */
    ok_both = close_to(b, got, 4, 0.0f);

    check("ekf_quat_mul(p, q, q) equals the out-of-place result", ok_r);
    check("ekf_quat_mul(p, q, p) equals the out-of-place result", ok_p);
    check("ekf_quat_mul(q, q, q) equals the out-of-place result", ok_both);
}

static void selftest_handoff(void)
{
    const ekf_scalar_t acc[3] = { 0.3f, -0.2f, -9.7f }, gyr[3] = { 0.1f, 0.2f, -0.3f };
    const float sigma[4] = { NOISE.sigma_acc, NOISE.sigma_gyr, NOISE.sigma_ba_rw, NOISE.sigma_bg_rw };
    const float dt = 0.01f;
    es_ekf_t ekf;
    nominal_state_t x_before;
    ekf_phi_t phi, ref;
    ekf_scalar_t qd[NOISE_DIM], qd_ref[NOISE_DIM], R_before[9];
    int i, ok;

    tilted_state(&ekf);
    x_before = ekf.x_nom;
    ekf_quat_to_rot(x_before.q, R_before);
    check("ekf_predict returns OK for a normal step",
          ekf_predict(&ekf, acc, gyr, dt, &NOISE, &phi, qd) == EKF_PREDICT_OK);
    check("phi.R is R(q_{k-1}), the state BEFORE integration", close_to(phi.R, R_before, 9, 0.0f) && phi.dt == dt);
    ekf_build_phi(&x_before, acc, gyr, dt, &ref);
    ok = close_to(phi.A, ref.A, 9, 0.0f) && close_to(phi.B, ref.B, 9, 0.0f) && close_to(phi.W, ref.W, 9, 0.0f);
    check("A, B, W equal Phi_k built from the state before integration", ok);
    for (i = 0; i < NOISE_DIM; i++) {
        qd_ref[i] = sigma[i / 3] * sigma[i / 3] * dt;
    }
    check("qd has 12 entries: [accel x3, gyro x3, accel bias RW x3, gyro bias RW x3]",
          close_to(qd, qd_ref, NOISE_DIM, 1.0e-12f));
    printf("INFO NOISE_DIM=%d EKF_QUAT_EXP_ORDER=%d\n", NOISE_DIM, EKF_QUAT_EXP_ORDER);
}

static void selftest_frame(void)
{
    const ekf_scalar_t east[3] = { 1.0f, 0.0f, 0.0f }, north[3] = { 0.0f, 1.0f, 0.0f }, up[3] = { 0.0f, 0.0f, 1.0f };
    ekf_scalar_t out[3], v[3] = { 1.0f, 2.0f, 3.0f };
    const ekf_scalar_t ned_east[3] = { 0.0f, 1.0f, 0.0f }, ned_north[3] = { 1.0f, 0.0f, 0.0f }, ned_up[3] = { 0.0f, 0.0f, -1.0f };
    const ekf_scalar_t v_ned[3] = { 2.0f, 1.0f, -3.0f };
    const ekf_scalar_t frd_ref[3] = { 1.0f, -2.0f, -3.0f };
    int ok_axes, ok_inplace, ok_flu, ok_yaw;

    ekf_enu_to_ned(east, out);   ok_axes = close_to(out, ned_east, 3, 0.0f);
    ekf_enu_to_ned(north, out);  ok_axes &= close_to(out, ned_north, 3, 0.0f);
    ekf_enu_to_ned(up, out);     ok_axes &= close_to(out, ned_up, 3, 0.0f);
    ekf_enu_to_ned(v, v);        ok_inplace = close_to(v, v_ned, 3, 0.0f);
    v[0] = 1.0f; v[1] = 2.0f; v[2] = 3.0f;
    ekf_flu_to_frd(v, out);      ok_flu = close_to(out, frd_ref, 3, 0.0f);

    /* East -> pi/2, North -> 0, West -> -pi/2 (wrapped), South -> pi, Up-axis spin sign flips */
    ok_yaw = absf(ekf_yaw_enu_to_ned(0.0f) - EKF_HALF_PI) < 2.0e-6f &&
             absf(ekf_yaw_enu_to_ned(EKF_HALF_PI)) < 2.0e-6f &&
             absf(ekf_yaw_enu_to_ned(EKF_PI) - (-EKF_HALF_PI)) < 2.0e-6f &&
             absf(ekf_yaw_enu_to_ned(-EKF_HALF_PI) - EKF_PI) < 2.0e-6f &&
             absf(ekf_yaw_enu_to_ned(-EKF_PI) - (-EKF_HALF_PI)) < 2.0e-6f;

    check("ENU -> NED: East -> +y, North -> +x, Up -> -z (swap x,y and flip z)", ok_axes);
    check("ENU -> NED works in place", ok_inplace);
    check("FLU -> FRD flips y and z", ok_flu);
    check("yaw ENU -> NED: yaw_ned = pi/2 - yaw_enu, wrapped to [-pi, pi]", ok_yaw);
}

static int run_selftest(void)
{
    selftest_dt();
    selftest_quat_guard();
    selftest_atomic();
    selftest_alias();
    selftest_handoff();
    selftest_frame();
    printf("selftest_failures=%d\n", failures);
    return failures ? 1 : 0;
}

/* ---- cases (C vs Python) -------------------------------------------------- */

static int read_row(FILE *f, float row[CASE_IN_LEN])
{
    int i;
    for (i = 0; i < CASE_IN_LEN; i++) {
        if (fscanf(f, " %f ,", &row[i]) != 1) {
            return 0;
        }
    }
    return 1;
}

static void write_values(FILE *f, const float *v, int n)
{
    int i;
    for (i = 0; i < n; i++) {
        fprintf(f, "%.9g,", (double)v[i]);
    }
}

static void write_zeros(FILE *f, int n)
{
    int i;
    for (i = 0; i < n; i++) {
        fprintf(f, "0,");
    }
}

static int run_cases(const char *in_path, const char *out_path)
{
    FILE *fin = fopen(in_path, "r");
    FILE *fout = fopen(out_path, "w");
    static ekf_scalar_t P[U_UPPER_SIZE], P_next[U_UPPER_SIZE];
    float row[CASE_IN_LEN];
    es_ekf_t ekf;
    ekf_scalar_t acc[3], gyr[3], dt;
    ekf_scalar_t qd[NOISE_DIM];
    ekf_phi_t phi;
    ekf_status_t status;
    int i, count = 0;

    if (!fin || !fout) {
        fprintf(stderr, "cannot open files\n");
        if (fin) { fclose(fin); }
        if (fout) { fclose(fout); }
        return 2;
    }
    while (read_row(fin, row)) {
        /* Unpack: x_nom = p(3) v(3) q(4) ba(3) bg(3), then acc, gyr, dt, P. */
        ekf_init_baseline(&ekf);
        for (i = 0; i < 3; i++) {
            ekf.x_nom.p[i]  = row[i];
            ekf.x_nom.v[i]  = row[3 + i];
            ekf.x_nom.ba[i] = row[10 + i];
            ekf.x_nom.bg[i] = row[13 + i];
            acc[i] = row[16 + i];
            gyr[i] = row[19 + i];
        }
        for (i = 0; i < 4; i++) {
            ekf.x_nom.q[i] = row[6 + i];
        }
        dt = row[22];
        for (i = 0; i < U_UPPER_SIZE; i++) {
            P[i] = row[23 + i];
        }

        status = ekf_predict(&ekf, acc, gyr, dt, &NOISE, &phi, qd);
        fprintf(fout, "%d,", (int)status);
        write_values(fout, ekf.x_nom.p, 3);
        write_values(fout, ekf.x_nom.v, 3);
        write_values(fout, ekf.x_nom.q, 4);
        write_values(fout, ekf.x_nom.ba, 3);
        write_values(fout, ekf.x_nom.bg, 3);
        if (status == EKF_PREDICT_OK) {
            ekf_cov_predict_packed(P, &phi, qd, P_next);
            write_values(fout, &phi.dt, 1);
            write_values(fout, phi.A, 9);
            write_values(fout, phi.B, 9);
            write_values(fout, phi.W, 9);
            write_values(fout, phi.R, 9);
            write_values(fout, qd, NOISE_DIM);
            write_values(fout, P_next, U_UPPER_SIZE - 1);
            fprintf(fout, "%.9g\n", (double)P_next[U_UPPER_SIZE - 1]);
        } else {
            write_zeros(fout, PHI_LEN + NOISE_DIM + U_UPPER_SIZE - 1);
            fprintf(fout, "0\n");
        }
        count++;
    }
    fclose(fin);
    fclose(fout);
    printf("cases_processed=%d\n", count);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc >= 2 && argv[1][0] == 's' && argv[1][1] == 't') {
        return run_static();
    }
    if (argc >= 2 && argv[1][0] == 's' && argv[1][1] == 'e') {
        return run_selftest();
    }
    if (argc >= 4 && argv[1][0] == 'c') {
        return run_cases(argv[2], argv[3]);
    }
    fprintf(stderr, "usage: %s static | selftest | cases in.csv out.csv\n", argv[0]);
    return 2;
}
