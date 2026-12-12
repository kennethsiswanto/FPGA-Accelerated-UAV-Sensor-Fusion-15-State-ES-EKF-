/* ekf_types.h -- Kontrak header dari Dokumen Kesepakatan Teknis (ICD) ES-EKF.
 * JANGAN diubah tanpa persetujuan tim; disalin apa adanya dari ICD Bagian I.5. */
#ifndef EKF_TYPES_H
#define EKF_TYPES_H

#include <stdint.h>
#include <stdbool.h>

#define NOM_DIM 16
#define ERR_DIM 15
#define U_UPPER_SIZE 120 // ERR_DIM * (ERR_DIM + 1) / 2

// Indeks untuk Error State (dx[15]) dan Baris/Kolom Matriks 15x15
#define IDX_DP_X 0
#define IDX_DP_Y 1
#define IDX_DP_Z 2
#define IDX_DV_X 3
#define IDX_DV_Y 4
#define IDX_DV_Z 5
#define IDX_DTH_X 6
#define IDX_DTH_Y 7
#define IDX_DTH_Z 8
#define IDX_DBA_X 9
#define IDX_DBA_Y 10
#define IDX_DBA_Z 11
#define IDX_DBG_X 12
#define IDX_DBG_Y 13
#define IDX_DBG_Z 14

// Makro pengalamatan matriks 15x15 Row-Major standar
#define MAT15_IDX(r, c) ((r) * ERR_DIM + (c))

// Makro pengalamatan Upper-Triangular Column-Major (untuk matriks U pada UDU^T)
// Syarat wajib: r <= c (baris <= kolom)
#define U_IDX(r, c) (((c) * ((c) + 1)) / 2 + (r))

typedef float ekf_scalar_t; // Akan diubah oleh Orang 4 saat pengujian fixed-point

typedef struct {
    ekf_scalar_t p[3];  // Posisi NED [m]
    ekf_scalar_t v[3];  // Kecepatan NED [m/s]
    ekf_scalar_t q[4];  // Quaternion [qw, qx, qy, qz]
    ekf_scalar_t ba[3]; // Bias Accel [m/s^2]
    ekf_scalar_t bg[3]; // Bias Gyro [rad/s]
} nominal_state_t;

typedef struct {
    nominal_state_t x_nom;
    ekf_scalar_t dx[ERR_DIM];      // Error state vector (15x1)
    ekf_scalar_t U[U_UPPER_SIZE];  // Unit upper-triangular matrix (diagonal utama selalu = 1.0)
    ekf_scalar_t D[ERR_DIM];       // Elemen diagonal matriks D (15x1)
} es_ekf_t;

#endif // EKF_TYPES_H
