#include "ekf_team_compat.h"
#include "ekf_fixed_adapter.h"

void s4_u120_to_u105(const ekf_scalar_t u120[U_UPPER_SIZE], ekf_scalar_t u105[S3_U_UPPER_SIZE])
{
    int r, c;
    for (c = 1; c < ERR_DIM; c++)
        for (r = 0; r < c; r++) u105[S3_U_IDX(r, c)] = u120[U_IDX(r, c)];
}

void s4_u105_to_u120(const ekf_scalar_t u105[S3_U_UPPER_SIZE], ekf_scalar_t u120[U_UPPER_SIZE])
{
    int r, c;
    for (c = 0; c < ERR_DIM; c++) {
        u120[U_IDX(c, c)] = (ekf_scalar_t)1;
        for (r = 0; r < c; r++) u120[U_IDX(r, c)] = u105[S3_U_IDX(r, c)];
    }
}

int s4_qd15_to_qd12(const ekf_scalar_t qd15[ERR_DIM], ekf_scalar_t qd12[S3_NOISE_DIM])
{
    int g, k, ok = 0;
    for (k = 0; k < 3; k++)
        if (qd15[IDX_DP_X + k] != (ekf_scalar_t)0) ok = -1;
    for (g = 1; g < 5; g++) {
        const ekf_scalar_t *src = &qd15[3 * g];
        for (k = 1; k < 3; k++)
            if (src[k] != src[0]) ok = -1;
        for (k = 0; k < 3; k++) qd12[3 * (g - 1) + k] = src[k];
    }
    return ok;
}

double s4_dmin_normalized(int i)
{
    const double s = s4_scale(i);
    return S3_D_MIN / (s * s);
}
