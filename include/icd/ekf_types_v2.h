#ifndef EKF_TYPES_V2_H
#define EKF_TYPES_V2_H

#include <stdint.h>
#include <stdbool.h>

/* ============================================================================
 * KESEPAKATAN TEKNIKAL ROLE 3 (REVISI v2.1 - PASCA AUDIT PRE-RTL)
 * 1. NOISE_DIM default = 12 (3 accel, 3 gyro, 3 accel bias RW, 3 gyro bias RW).
 *    Dapat di-override saat kompilasi dengan -DNOISE_DIM=6.
 * 2. Input dinamika dari Role 1 menggunakan struct terkompresi ekf_imu_dyn_t
 *    atau blok Phi_k langsung (thornton_mwgs_time_update_phi).
 * 3. Koreksi sensor Role 2 menggunakan Sequential Scalar Update (Bierman),
 *    versi dense (Magnetometer) dan sparse (GNSS Pos/Vel, Baro).
 * 4. Outlier Gating (Chi-Square) dilengkapi pre-check batas kasar inovasi
 *    (EKF_INNOV_MAX) untuk mencegah overflow kuadrat pada ap_fixed<48, 16>.
 * 5. Pemisahan tipe data asimetris dengan mode saturasi eksplisit AP_SAT
 *    (mencegah AP_WRAP) dan tipe ekf_inv_t untuk reciprocal.
 * 6. EKF_D_MIN dinaikkan ke 1.0e-4f agar 1/EKF_D_MIN = 10.000 aman dari
 *    overflow pada ap_fixed<48, 16> (maks +32.767).
 * 7. Matriks U disimpan murni 105 elemen (strictly upper-triangular, r < c)
 *    dengan guard batas indeks pada makro U_IDX(r, c).
 * 8. Penambahan counter clamp_count dan flag error_clamp pada es_ekf_t untuk
 *    evaluasi paper (Role 4) dan status register AXI4-Lite (Role 5).
 * ============================================================================ */

/* Dimensi State & Noise */
#define NOM_DIM       16
#define ERR_DIM       15

/* Default p = 12 (Akurasi tinggi). Compile dengan -DNOISE_DIM=6 untuk uji speed */
#ifndef NOISE_DIM
#define NOISE_DIM     12
#endif

#if (NOISE_DIM != 6) && (NOISE_DIM != 12)
#error "NOISE_DIM harus bernilai 6 atau 12"
#endif

#define MWGS_COLS     (ERR_DIM + NOISE_DIM)
#define U_UPPER_SIZE  105   /* ERR_DIM * (ERR_DIM - 1) / 2 (strictly r < c) */

/* Batas bawah diagonal D untuk proteksi underflow & overflow reciprocal.
 * 1.0 / 1.0e-4f = 10.000 <= 32.767 (aman untuk ap_fixed<48, 16, AP_TRN, AP_SAT>) */
#define EKF_D_MIN     1.0e-4f

/* Batas validasi dt IMU [s] untuk menolak dt <= 0 atau spike akibat packet drop */
#ifndef EKF_DT_MIN
#define EKF_DT_MIN    1.0e-4f
#endif
#ifndef EKF_DT_MAX
#define EKF_DT_MAX    0.2f
#endif

/* Batas kasar inovasi sebelum innov * innov agar tidak overflow ap_fixed<48, 16>
 * (150.0^2 = 22.500 < 32.767) */
#define EKF_INNOV_MAX 150.0f

/* Faktor skala opsional untuk q_d bias random walk (~1e-10) agar tidak underflow
 * saat migrasi ke ap_fixed<27, 9, AP_TRN, AP_SAT> (resolusi 3.81e-6).
 * Default 1.0f untuk simulasi float; sesuaikan S_max saat kuantisasi Role 4. */
#ifndef EKF_QD_SCALE
#define EKF_QD_SCALE  1.0f
#endif

/* Indeks Error State (dx[15]) dan Baris/Kolom Matriks 15x15 */
#define IDX_DP_X      0
#define IDX_DP_Y      1
#define IDX_DP_Z      2
#define IDX_DV_X      3
#define IDX_DV_Y      4
#define IDX_DV_Z      5
#define IDX_DTH_X     6
#define IDX_DTH_Y     7
#define IDX_DTH_Z     8
#define IDX_DBA_X     9
#define IDX_DBA_Y     10
#define IDX_DBA_Z     11
#define IDX_DBG_X     12
#define IDX_DBG_Y     13
#define IDX_DBG_Z     14

/* Makro Pengalamatan 1D Array (BRAM-Friendly) */
#define MAT3_IDX(r, c)   ((r) * 3 + (c))
#define MAT15_IDX(r, c)  ((r) * ERR_DIM + (c))
#define W_IDX(r, c)      ((r) * MWGS_COLS + (c))

/* Strictly Upper-Triangular Column-Major untuk U[105]. Syarat wajib: 0 <= r < c < ERR_DIM.
 * Guard internal mencegah akses out-of-bounds jika r >= c. */
static inline int ekf_u_idx_safe(int r, int c) {
    return (r >= 0 && r < c && c < ERR_DIM) ? (((c * (c - 1)) / 2) + r) : 0;
}
#define U_IDX(r, c) ekf_u_idx_safe((int)(r), (int)(c))

/* Normalisasi per kelompok state S_max = 2^k untuk [p, v, theta, ba, bg] (acuan porting HLS).
 * Mencegah underflow q_d (bias random walk ~1e-10) dan saturasi U/W pada domain fixed-point;
 * seluruh faktor skala berupa pangkat dua sehingga konversi menjadi bit-shift gratis di FPGA.
 * Lihat docs/FIXED_POINT_STANDARD.md untuk aturan desain & hasil audit Role 4. */
#define EKF_SCALE_LOG2 { 1, -4, -5, -7, -11 }

/* Pemisahan Tipe Data untuk Dual-Precision & DSP48E2 (Standar Resmi Pre-HLS v2).
 * Saat beralih ke Vitis HLS ap_fixed (aktifkan EKF_USE_AP_FIXED atau __SYNTHESIS__ di C++),
 * seluruh tipe wajib memakai rounding AP_RND dan mode saturasi eksplisit AP_SAT (bukan AP_WRAP). */
#if defined(EKF_USE_AP_FIXED) || defined(__SYNTHESIS__)
#include "ap_fixed.h"
typedef float                                    ekf_scalar_t;
typedef ap_fixed<32, 12, AP_RND, AP_SAT>         ekf_nom_t;  /* Nominal state x_nom */
typedef ap_fixed<18,  5, AP_RND, AP_SAT>         ekf_err_t;  /* Error state dx, y_tilde, f */
typedef ap_fixed<24,  6, AP_RND, AP_SAT>         ekf_u_t;    /* Faktor U & workspace W Thornton */
typedef ap_fixed<27,  8, AP_RND, AP_SAT>         ekf_d_t;    /* Faktor diagonal D & q_d */
typedef ap_fixed<48, 16, AP_RND, AP_SAT>         ekf_acc_t;  /* Akumulator DSP48E2 (MAC) */
typedef ap_fixed<32, 15, AP_RND, AP_SAT>         ekf_inv_t;  /* Reciprocal 1/d_j & 1/alpha */
typedef ap_fixed<27,  5, AP_RND, AP_SAT>         ekf_dyn_t;  /* Dinamika dt, R_q, a, w, blok Phi */
#else
typedef float ekf_scalar_t; /* Kompatibilitas umum / sensor packet */
typedef float ekf_nom_t;    /* Target FPGA: ap_fixed<32, 12, AP_RND, AP_SAT> */
typedef float ekf_err_t;    /* Target FPGA: ap_fixed<18,  5, AP_RND, AP_SAT> */
typedef float ekf_u_t;      /* Target FPGA: ap_fixed<24,  6, AP_RND, AP_SAT> */
typedef float ekf_d_t;      /* Target FPGA: ap_fixed<27,  8, AP_RND, AP_SAT> */
typedef float ekf_acc_t;    /* Target FPGA: ap_fixed<48, 16, AP_RND, AP_SAT> */
typedef float ekf_inv_t;    /* Target FPGA: ap_fixed<32, 15, AP_RND, AP_SAT> */
typedef float ekf_dyn_t;    /* Target FPGA: ap_fixed<27,  5, AP_RND, AP_SAT> */
#endif

/* Struktur Nominal State (16-DOF) */
typedef struct {
    ekf_nom_t p[3];   /* Posisi NED [m] */
    ekf_nom_t v[3];   /* Kecepatan NED [m/s] */
    ekf_nom_t q[4];   /* Quaternion Hamilton scalar-first [qw, qx, qy, qz] */
    ekf_nom_t ba[3];  /* Bias Accel Body Frame [m/s^2] */
    ekf_nom_t bg[3];  /* Bias Gyro Body Frame [rad/s] */
} nominal_state_t;

/* Struktur Utama ES-EKF */
typedef struct {
    nominal_state_t x_nom;
    ekf_err_t dx[ERR_DIM];       /* Error state vector (15x1) */
    ekf_u_t   U[U_UPPER_SIZE];   /* Strictly upper-triangular U (diagonal = 1.0 implisit) */
    ekf_d_t   D[ERR_DIM];        /* Elemen diagonal matriks D (15x1) */
    uint32_t  clamp_count;       /* Counter kejadian clamping D ke EKF_D_MIN (Role 4) */
    bool      error_clamp;       /* Flag status clamping untuk register AXI4-Lite (Role 5) */
} es_ekf_t;

/* Input Dinamika Terkompresi dari Role 1 (tanpa render matriks Phi 15x15 penuh) */
typedef struct {
    ekf_err_t dt;            /* Langkah waktu IMU [s] */
    ekf_err_t R_q[9];        /* Matriks rotasi Body->NED 3x3 (row-major) */
    ekf_err_t a_unbiased[3]; /* Percepatan tanpa bias [ax, ay, az] di Body Frame [m/s^2] */
    ekf_err_t w_unbiased[3]; /* Kecepatan sudut tanpa bias [wx, wy, wz] di Body Frame [rad/s] */
} ekf_imu_dyn_t;

/* Workspace Statis untuk Thornton MWGS (Bebas malloc) */
typedef struct {
    ekf_u_t W[ERR_DIM * MWGS_COLS]; /* Matriks augmented [Phi*U | G] */
    ekf_d_t D_bar[MWGS_COLS];       /* Vektor bobot diagonal [D | Q_d] */
} ekf_mwgs_ws_t;

/* Paket Data Sensor (Role 5) */
typedef enum {
    SENS_IMU_ONLY     = 0,
    SENS_GNSS_POS_VEL = 1,
    SENS_BARO         = 2,
    SENS_MAG          = 3
} sensor_type_e;

typedef struct {
    uint32_t      timestamp_us;
    ekf_scalar_t  dt;
    sensor_type_e type;
    ekf_scalar_t  imu_acc[3];
    ekf_scalar_t  imu_gyr[3];
    ekf_scalar_t  meas[6];
} sensor_frame_t;

/* ============================================================================
 * PROTOTYPE FUNGSI ROLE 3 (ekf_algebra_v2.c) - NAMA & SIGNATURE TETAP SAMA
 * ============================================================================ */

void ekf_algebra_init_cov(es_ekf_t *ekf, const ekf_d_t d_init[ERR_DIM]);

void thornton_mwgs_time_update(
    es_ekf_t *ekf,
    const ekf_imu_dyn_t *dyn,
    const ekf_d_t q_d[NOISE_DIM],
    ekf_mwgs_ws_t *ws
);

bool bierman_scalar_update(
    es_ekf_t *ekf,
    const ekf_err_t h[ERR_DIM],
    ekf_err_t y_tilde,
    ekf_d_t R_var,
    ekf_d_t gate_thresh
);

bool bierman_scalar_update_sparse(
    es_ekf_t *ekf,
    uint8_t state_idx,
    ekf_err_t y_tilde,
    ekf_d_t R_var,
    ekf_d_t gate_thresh
);

#ifdef EKF_DEBUG_PC
void ekf_reconstruct_P(const es_ekf_t *ekf, double P_out[ERR_DIM * ERR_DIM]);
#endif

#endif /* EKF_TYPES_V2_H */
