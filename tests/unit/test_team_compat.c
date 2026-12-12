#include <string.h>
#include "ekf_fixed_adapter.h"
#include "ekf_fixed_math.h"
#include "ekf_team_compat.h"
#include "test_util.h"

int main(void)
{
    ekf_scalar_t u120[U_UPPER_SIZE], u105[S3_U_UPPER_SIZE], back[U_UPPER_SIZE], qd15[ERR_DIM], qd12[S3_NOISE_DIM];
    int r, c, i, seen[S3_U_UPPER_SIZE];
    TEST_BEGIN("team compat (System 1/3 layouts)");

    CHECK_EQ(S3_U_UPPER_SIZE, ERR_DIM * (ERR_DIM - 1) / 2, "S3 U size = n(n-1)/2");
    memset(seen, 0, sizeof seen);
    for (c = 1; c < ERR_DIM; c++)
        for (r = 0; r < c; r++) seen[S3_U_IDX(r, c)]++;
    for (i = 0; i < S3_U_UPPER_SIZE; i++) CHECK_EQ(seen[i], 1, "S3_U_IDX bijective");

    for (c = 0; c < ERR_DIM; c++)
        for (r = 0; r <= c; r++) u120[U_IDX(r, c)] = (r == c) ? 1.0f : (ekf_scalar_t)(0.01 * (r + 1) + 0.001 * c);
    s4_u120_to_u105(u120, u105);
    s4_u105_to_u120(u105, back);
    CHECK(memcmp(u120, back, sizeof u120) == 0, "U120 -> U105 -> U120 exact, diagonal 1");

    for (i = 0; i < ERR_DIM; i++) qd15[i] = 0;
    for (i = 3; i < ERR_DIM; i++) qd15[i] = (ekf_scalar_t)(1e-4 * (1 + i / 3));
    CHECK_EQ(s4_qd15_to_qd12(qd15, qd12), 0, "isotropic Qd with zero position converts");
    CHECK_NEAR(qd12[0], qd15[3], 0, "q_d[0] = Qd dv");
    CHECK_NEAR(qd12[9], qd15[12], 0, "q_d[9] = Qd dbg");
    qd15[4] = 2 * qd15[3];
    CHECK_EQ(s4_qd15_to_qd12(qd15, qd12), -1, "anisotropic Qd flagged");
    qd15[4] = qd15[3];
    qd15[0] = 1e-6f;
    CHECK_EQ(s4_qd15_to_qd12(qd15, qd12), -1, "nonzero position Qd flagged");

    for (i = 0; i < ERR_DIM; i++) CHECK(s4_dmin_normalized(i) > 0, "D_MIN normalized positive");
    CHECK(s4_dmin_normalized(12) > ldexp(1.0, -23), "D_MIN of gyro bias above Q1.23 LSB");

    printf("%d checks, %d failed\n", t_checks, t_fails);
    return t_fails != 0;
}
