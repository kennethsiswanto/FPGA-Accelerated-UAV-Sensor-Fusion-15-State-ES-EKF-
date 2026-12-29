/* test_role1_handoff.c -- Role 1 -> Role 3 handoff: ekf_predict() + ekf_bridge_thornton_time_update().
 * After every step U D U^T must equal the golden model Phi P Phi^T + G qd G^T built from the same
 * phi and qd. Also checks that a rejected step leaves the whole filter unchanged. */
#include <math.h>
#include <stdio.h>
#include <string.h>
#include "ekf_predict.h"
#include "ekf_algebra_bridge.h"

int main(void)
{
    static es_ekf_t ekf, before;
    static ekf_scalar_t P[U_UPPER_SIZE], P_ref[U_UPPER_SIZE], P_got[U_UPPER_SIZE];
    const ekf_noise_t noise = { 0.05f, 0.005f, 1.0e-3f, 1.0e-4f };
    ekf_phi_t phi;
    ekf_scalar_t qd[NOISE_DIM];
    double worst = 0.0;
    int k, r, c, fail = 0;

    ekf_init_baseline(&ekf);
    for (k = 0; k < 500; k++) {          /* 5 s at 100 Hz, rotating at up to about 8 rad/s */
        const float t = 0.01f * (float)k;
        const ekf_scalar_t acc[3] = { 2.0f * sinf(t), -1.5f * cosf(2.0f * t), -9.8f + sinf(3.0f * t) };
        const ekf_scalar_t gyr[3] = { 5.0f * sinf(t), 4.0f * cosf(1.3f * t), 5.0f };
        /* Bridge input: per-axis accel noise, so R must be used in G */
        ekf_udu_to_packed(ekf.U, ekf.D, P);
        if (ekf_predict(&ekf, acc, gyr, 0.01f, &noise, &phi, qd) != EKF_PREDICT_OK) { fail++; break; }
        qd[0] *= 4.0f; qd[2] *= 0.25f;
        ekf_cov_predict_packed(P, &phi, qd, P_ref);
        ekf_bridge_thornton_time_update(&ekf, &phi, qd);
        ekf_udu_to_packed(ekf.U, ekf.D, P_got);
        for (c = 0; c < ERR_DIM; c++) {
            for (r = 0; r <= c; r++) {   /* error relative to the standard deviations of r and c */
                const double s = sqrt((double)P_ref[U_IDX(r, r)] * (double)P_ref[U_IDX(c, c)]);
                const double e = fabs((double)P_got[U_IDX(r, c)] - (double)P_ref[U_IDX(r, c)]) / s;
                if (!(e <= worst)) worst = e;
            }
        }
    }
    printf("%s Thornton(phi, qd) == Phi P Phi^T + G qd G^T, 500 steps: max relative error %.1e\n",
           (fail == 0 && worst < 1.0e-4) ? "PASS" : "FAIL", worst);
    if (fail || !(worst < 1.0e-4)) fail = 1;

    {
        const ekf_scalar_t acc[3] = { 0.0f, 0.0f, -9.8f }, gyr[3] = { 0.0f, 0.0f, 1.0f };
        int same;
        before = ekf;
        same = ekf_predict(&ekf, acc, gyr, 0.0f, &noise, &phi, qd) == EKF_PREDICT_BAD_DT &&
               memcmp(&ekf, &before, sizeof(ekf)) == 0;
        printf("%s dt = 0 is rejected and p, v, q, U, D are unchanged\n", same ? "PASS" : "FAIL");
        if (!same) fail = 1;
    }
    return fail;
}
