/* test_predict_main.c - Test harness for ekf_predict.c (only file that uses stdio).
 *
 *   test_predict static                 60 s at rest, 200 Hz (ICD static test)
 *   test_predict cases in.csv out.csv   one prediction per CSV row (used by test T9 in Python)
 *       in  row: x_nom(16), acc(3), gyr(3), dt, P_packed(120)
 *       out row: x_nom(16), phi(28: dt, A, B, W), qd(15), P_packed(120)
 */
#include <stdio.h>
#include "ekf_predict.h"

#define CASE_IN_LEN (NOM_DIM + 3 + 3 + 1 + U_UPPER_SIZE)   /* 143 values per input row */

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
    ekf_scalar_t qd[ERR_DIM];
    float max_drift = 0.0f, norm2, min_diag;
    int k, i;

    ekf_init_baseline(&ekf);
    ekf_udu_to_packed(ekf.U, ekf.D, P);
    for (k = 0; k < steps; k++) {
        ekf_predict(&ekf, acc, gyr, dt, &NOISE, &phi, qd);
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

    printf("static_max_abs_pos_m=%.9g\n", max_drift);
    printf("static_quat_norm2_minus1=%.9g\n", norm2 - 1.0f);
    printf("static_min_P_diag=%.9g\n", min_diag);
    printf("static_P_dp_x=%.9g static_P_dth_z=%.9g\n", P[U_IDX(0, 0)], P[U_IDX(8, 8)]);
    return (max_drift <= 1.0e-3f && min_diag > 0.0f) ? 0 : 1;
}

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

static void write_values(FILE *f, const ekf_scalar_t *v, int n)
{
    int i;
    for (i = 0; i < n; i++) {
        fprintf(f, "%.9g,", v[i]);
    }
}

static int run_cases(const char *in_path, const char *out_path)
{
    FILE *fin = fopen(in_path, "r");
    FILE *fout = fopen(out_path, "w");
    static ekf_scalar_t P[U_UPPER_SIZE], P_next[U_UPPER_SIZE];
    float row[CASE_IN_LEN];
    es_ekf_t ekf;
    ekf_scalar_t acc[3], gyr[3], dt, qd[ERR_DIM];
    ekf_phi_t phi;
    int i, count = 0;

    if (!fin || !fout) {
        fprintf(stderr, "cannot open files\n");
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

        ekf_predict(&ekf, acc, gyr, dt, &NOISE, &phi, qd);
        ekf_cov_predict_packed(P, &phi, qd, P_next);

        write_values(fout, ekf.x_nom.p, 3);
        write_values(fout, ekf.x_nom.v, 3);
        write_values(fout, ekf.x_nom.q, 4);
        write_values(fout, ekf.x_nom.ba, 3);
        write_values(fout, ekf.x_nom.bg, 3);
        write_values(fout, &phi.dt, 1);
        write_values(fout, phi.A, 9);
        write_values(fout, phi.B, 9);
        write_values(fout, phi.W, 9);
        write_values(fout, qd, ERR_DIM);
        write_values(fout, P_next, U_UPPER_SIZE - 1);
        fprintf(fout, "%.9g\n", P_next[U_UPPER_SIZE - 1]);
        count++;
    }
    fclose(fin);
    fclose(fout);
    printf("cases_processed=%d\n", count);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc >= 2 && argv[1][0] == 's') {
        return run_static();
    }
    if (argc >= 4 && argv[1][0] == 'c') {
        return run_cases(argv[2], argv[3]);
    }
    fprintf(stderr, "usage: %s static | cases in.csv out.csv\n", argv[0]);
    return 2;
}
