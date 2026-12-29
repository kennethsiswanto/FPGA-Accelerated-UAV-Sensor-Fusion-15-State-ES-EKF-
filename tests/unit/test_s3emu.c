/* Emulator Role 3 (s4_s3emu) terhadap kode asli Role 3:
 *   1. Kembaran tanpa kuantisasi == ekf_algebra_v2.c (float) untuk Thornton + Bierman acak.
 *   2. Normalisasi S_max tidak mengubah matematika (P dan dx fisik sama, dalam double).
 *   3. Bug reciprocal: galat gain ~1 % dengan tipe System_3, hilang dengan recip_fix.
 *   4. q_d bias random walk underflow tanpa S_max, tidak underflow dengan S_max.
 */
#include <math.h>
#include <string.h>

#include "s4_s3emu.h"
#include "test_util.h"

/* Titik masuk float Role 3 (src/algebra/ekf_algebra_v2_adapter.c). */
extern void ekf_v2_thornton_dyn_raw(float dx[15], float U105[105], float D[15], float dt, const float R_q[9],
                                    const float a_unb[3], const float w_unb[3], const float q_d[12]);
extern bool ekf_v2_bierman_sparse_raw(float dx[15], float U105[105], float D[15], uint8_t state_idx,
                                      float y_tilde, float R_var, float gate_thresh);

static double rnd(double lo, double hi) { return lo + (hi - lo) * ((double)(t_rand() >> 8) / 16777216.0); }

static void random_dyn(float R[9], float a[3], float w[3])
{
    double q[4], n = 0;
    int i;
    for (i = 0; i < 4; i++) {
        q[i] = rnd(-1, 1);
        n += q[i] * q[i];
    }
    n = sqrt(n);
    for (i = 0; i < 4; i++) q[i] /= n;
    R[0] = (float)(1 - 2 * (q[2] * q[2] + q[3] * q[3]));
    R[1] = (float)(2 * (q[1] * q[2] - q[0] * q[3]));
    R[2] = (float)(2 * (q[1] * q[3] + q[0] * q[2]));
    R[3] = (float)(2 * (q[1] * q[2] + q[0] * q[3]));
    R[4] = (float)(1 - 2 * (q[1] * q[1] + q[3] * q[3]));
    R[5] = (float)(2 * (q[2] * q[3] - q[0] * q[1]));
    R[6] = (float)(2 * (q[1] * q[3] - q[0] * q[2]));
    R[7] = (float)(2 * (q[2] * q[3] + q[0] * q[1]));
    R[8] = (float)(1 - 2 * (q[1] * q[1] + q[2] * q[2]));
    for (i = 0; i < 3; i++) {
        a[i] = (float)rnd(-2, 2);
        w[i] = (float)rnd(-0.5, 0.5);
    }
    a[2] -= 9.80665f;
}

int main(void)
{
    const apfx_mode_t trn_sat = {APQ_TRN, APO_SAT};
    const s3emu_cfg_t s3 = s3emu_cfg_s3types(trn_sat);
    s3emu_cfg_t twin = s3emu_cfg_twin(&s3), twin_sc, s3fix = s3, s3sc = s3;
    const s3emu_cfg_t prop = s3emu_cfg_proposal(trn_sat);
    s3emu_state_t e, es;
    s3emu_stats_t st, st2;
    float dx[15], U[105], D[15], D0[15], qd[12], R[9], a[3], w[3];
    double P1[225], P2[225];
    int i, it;
    TEST_BEGIN("emulator Role 3 vs ekf_algebra_v2.c");

    /* Pre-check EKF_INNOV_MAX berlaku pada nilai TERNORMALISASI (pelindung overflow), jadi
     * dimatikan di sini agar yang diuji hanya invariansi matematika normalisasi. */
    twin.innov_max = 1e30;
    twin_sc = twin;
    for (i = 0; i < 5; i++) twin_sc.scale_log2[i] = s3sc.scale_log2[i] = prop.scale_log2[i];
    s3fix.recip_fix = s3sc.recip_fix = true;

    /* 1 + 2: urutan acak Thornton dan Bierman. */
    for (i = 0; i < 15; i++) D0[i] = D[i] = (float)rnd(1e-3, 1.0);
    memset(U, 0, sizeof U);
    memset(dx, 0, sizeof dx);
    s3emu_stats_reset(&st);
    s3emu_stats_reset(&st2);
    s3emu_init(&e, &twin, &st, D0);
    s3emu_init(&es, &twin_sc, &st2, D0);
    for (i = 0; i < 12; i++) qd[i] = (float)rnd(0, 1e-3);
    for (it = 0; it < 40; it++) {
        double eD = 0, eU = 0, edx = 0, eP = 0, nP = 0;
        float dxs[15];
        int idx = (int)(t_rand() % 15);
        float y = (float)rnd(-0.3, 0.3);
        random_dyn(R, a, w);
        ekf_v2_thornton_dyn_raw(dx, U, D, 0.01f, R, a, w, qd);
        s3emu_thornton(&e, &twin, &st, 0.01f, R, a, w, qd);
        s3emu_thornton(&es, &twin_sc, &st2, 0.01f, R, a, w, qd);
        (void)ekf_v2_bierman_sparse_raw(dx, U, D, (uint8_t)idx, y, 0.05f, 0.0f);
        (void)s3emu_bierman_sparse(&e, &twin, &st, idx, y, 0.05f, 0.0f);
        (void)s3emu_bierman_sparse(&es, &twin_sc, &st2, idx, y, 0.05f, 0.0f);
        for (i = 0; i < 15; i++) {
            eD = fmax(eD, fabs(e.D[i] - D[i]) / D[i]);
            edx = fmax(edx, fabs(e.dx[i] - dx[i]));
        }
        for (i = 0; i < 105; i++) eU = fmax(eU, fabs(e.U[i] - U[i]));
        CHECK(eD < 1e-4, "D emulator == D float Role 3");
        CHECK(eU < 1e-4, "U emulator == U float Role 3");
        CHECK(edx < 1e-5, "dx emulator == dx float Role 3");

        s3emu_get_P(&e, &twin, P1);
        s3emu_get_P(&es, &twin_sc, P2);
        for (i = 0; i < 225; i++) {
            eP += (P1[i] - P2[i]) * (P1[i] - P2[i]);
            nP += P1[i] * P1[i];
        }
        s3emu_get_dx(&es, &twin_sc, dxs);
        for (i = 0; i < 15; i++) edx = fmax(edx, fabs(dxs[i] - (float)e.dx[i]));
        CHECK(sqrt(eP / nP) < 1e-9, "S_max: P fisik tidak berubah");
        CHECK(edx < 1e-6, "S_max: dx fisik tidak berubah");
    }
    CHECK(st.e_orth_max < 1e-12, "E_orth kembaran double ~ 0");

    /* 3: gain Bierman dengan R = D = 0.0025 harus 0.5 -> dx = 0.05 untuk inovasi 0.1. */
    {
        const s3emu_cfg_t *cfgs[2] = {&s3, &s3fix};
        float D1[15];
        double err[2];
        int k;
        for (i = 0; i < 15; i++) D1[i] = 0.0025f;
        for (k = 0; k < 2; k++) {
            s3emu_stats_reset(&st);
            s3emu_init(&e, cfgs[k], &st, D1);
            (void)s3emu_bierman_sparse(&e, cfgs[k], &st, 8, 0.1f, 0.0025f, 0.0f);
            err[k] = fabs(e.dx[8] - 0.05) / 0.05;
        }
        CHECK(err[0] > 0.005, "tipe System_3: galat gain > 0.5 % (pembagi dipotong ke ekf_inv_t)");
        CHECK(err[1] < 0.003, "recip_fix: galat gain < 0.3 % (sisa = LSB ekf_err_t)");
    }

    /* 4: q_d bias gyro 1e-10 underflow di ekf_d_t tanpa S_max. */
    {
        float qd_team[12] = {2.5e-7f, 2.5e-7f, 2.5e-7f, 2.5e-7f, 2.5e-7f, 2.5e-7f,
                             1e-8f,   1e-8f,   1e-8f,   1e-10f,  1e-10f,  1e-10f};
        random_dyn(R, a, w);
        s3emu_stats_reset(&st);
        s3emu_init(&e, &s3, &st, D0);
        s3emu_thornton(&e, &s3, &st, 0.01f, R, a, w, qd_team);
        CHECK_EQ(st.v[S3V_QD].n_uflow, 12, "tanpa S_max: seluruh 12 q_d menjadi 0");
        s3emu_stats_reset(&st);
        s3emu_init(&e, &s3sc, &st, D0);
        s3emu_thornton(&e, &s3sc, &st, 0.01f, R, a, w, qd_team);
        CHECK_EQ(st.v[S3V_QD].n_uflow, 0, "dengan S_max: tidak ada q_d yang hilang");
        s3emu_stats_reset(&st);
        s3emu_init(&e, &prop, &st, D0);
        s3emu_thornton(&e, &prop, &st, 0.01f, R, a, w, qd_team);
        CHECK_EQ(st.v[S3V_QD].n_uflow, 0, "usulan Role 4: tidak ada q_d yang hilang");
        CHECK(st.v[S3V_QD].min >= 20 * apfx_lsb(prop.d), "usulan Role 4: q_d_n >= 20 LSB ekf_d_t");
    }

    return TEST_END();
}
