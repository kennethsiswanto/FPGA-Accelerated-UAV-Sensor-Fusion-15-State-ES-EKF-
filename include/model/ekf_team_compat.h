/* Konversi antara layout ICD (System 1, System 4) dan layout System 3 (ekf_types_v2.h). */
#ifndef EKF_TEAM_COMPAT_H
#define EKF_TEAM_COMPAT_H

#include "ekf_types.h"

#define S3_U_UPPER_SIZE 105
#define S3_NOISE_DIM    12
#define S3_U_IDX(r, c)  ((((c) * ((c) - 1)) / 2) + (r)) /* r < c */
#define S3_D_MIN        1.5e-5

void s4_u120_to_u105(const ekf_scalar_t u120[U_UPPER_SIZE], ekf_scalar_t u105[S3_U_UPPER_SIZE]);
void s4_u105_to_u120(const ekf_scalar_t u105[S3_U_UPPER_SIZE], ekf_scalar_t u120[U_UPPER_SIZE]);

/* Qd System 1 (15 diagonal) -> q_d System 3 (12). Mengembalikan 0 jika Qd posisi nol dan
 * tiap sumbu isotropik, -1 jika tidak (konversi akan kehilangan informasi). */
int s4_qd15_to_qd12(const ekf_scalar_t qd15[ERR_DIM], ekf_scalar_t qd12[S3_NOISE_DIM]);

/* EKF_D_MIN System 3 pada domain D ternormalisasi System 4 untuk state i. */
double s4_dmin_normalized(int i);

#endif
