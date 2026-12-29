/* s4_s3emu.h -- Model bit-accurate Thornton MWGS dan Bierman sparse milik Role 3
 * (third_party/team/s3/ekf_algebra_v2.c, revisi pre-RTL v2.1) di atas emulator ap_fixed.
 *
 * Tujuan (audit Role 4): menjalankan algoritma Role 3 PERSIS seperti akan disintesis
 * dengan tipe ekf_types_v2.h, lalu mengukur rentang dinamis, saturasi, underflow,
 * clamp D, kehilangan ortogonalitas, dan galat kovarians terhadap kembaran float-nya.
 *
 * Dua opsi perbaikan yang diusulkan Role 4 dapat dinyalakan lewat konfigurasi:
 *   recip_fix  : pembagi 1/x dihitung dari x dalam presisi akumulator, bukan setelah
 *                x dipotong ke ekf_inv_t (lihat s3emu_recip di .c).
 *   scale_log2 : normalisasi per kelompok state dengan faktor pangkat dua (S_max),
 *                sehingga q_d bias random walk tidak underflow di ekf_d_t.
 */
#ifndef S4_S3EMU_H
#define S4_S3EMU_H

#include <stdbool.h>
#include <stdint.h>

#include "s4_apfx.h"

#define S3E_N  15  /* ERR_DIM */
#define S3E_NU 105 /* U strictly upper, diagonal 1 implisit */
#define S3E_NQ 12  /* NOISE_DIM */
#define S3E_UIDX(r, c) ((((c) * ((c) - 1)) / 2) + (r))

/* Variabel yang dicatat rentang dan kesalahannya. */
typedef enum {
    S3V_DX, S3V_U, S3V_D, S3V_W, S3V_QD, S3V_DYN, S3V_YT, S3V_F, S3V_G, S3V_S, S3V_INNOV,
    S3V_ALPHA, S3V_INV, S3V_LAMBDA, S3V_RATIO, S3V_K, S3V_SCALE, S3V_DJ, S3V_NUM, S3V_UPD,
    S3V_NOM, S3V_COUNT
} s3emu_var_t;

extern const char *const s3emu_var_name[S3V_COUNT];
extern const char *const s3emu_var_type[S3V_COUNT];

typedef struct {
    const char *name;
    apfx_fmt_t nom, err, u, d, acc, inv; /* W = 0 pada semua: kembaran float (double) */
    apfx_fmt_t dyn;                      /* dt, R_q, a, w, dan blok Phi (System_3: = err) */
    apfx_mode_t mode;
    double d_min, dt_max, innov_max;     /* konstanta ekf_types_v2.h */
    bool recip_fix;
    int scale_log2[5];                   /* per kelompok: p, v, th, ba, bg (0 = tanpa skala) */
} s3emu_cfg_t;

typedef struct {
    apfx_stat_t v[S3V_COUNT];
    uint64_t clamp_count, thornton_calls, thornton_skipped, bierman_calls, bierman_rejected;
    double e_orth_max, e_orth_sum;
} s3emu_stats_t;

/* Disimpan dalam domain ternormalisasi bila scale_log2 != 0. */
typedef struct {
    double dx[S3E_N], U[S3E_NU], D[S3E_N];
} s3emu_state_t;

void s3emu_stats_reset(s3emu_stats_t *st);

/* Konfigurasi siap pakai. */
s3emu_cfg_t s3emu_cfg_s3types(apfx_mode_t mode); /* tipe System_3 apa adanya */
s3emu_cfg_t s3emu_cfg_proposal(apfx_mode_t mode); /* usulan Role 4 (lihat system4.h bagian 4) */
s3emu_cfg_t s3emu_cfg_twin(const s3emu_cfg_t *c); /* sama, tanpa kuantisasi */

/* Inisialisasi U = I, dx = 0, D = D0 fisik (tanpa clamp, sama dengan main_pipeline.c). */
void s3emu_init(s3emu_state_t *s, const s3emu_cfg_t *c, s3emu_stats_t *st, const float D0[S3E_N]);

/* Sama dengan thornton_mwgs_time_update(). q_d dalam satuan fisik (12 elemen Role 3). */
void s3emu_thornton(s3emu_state_t *s, const s3emu_cfg_t *c, s3emu_stats_t *st, float dt,
                    const float R_q[9], const float a_unb[3], const float w_unb[3],
                    const float q_d[S3E_NQ]);

/* Sama dengan bierman_scalar_update_sparse(). y_tilde dan R_var dalam satuan fisik. */
bool s3emu_bierman_sparse(s3emu_state_t *s, const s3emu_cfg_t *c, s3emu_stats_t *st, int idx,
                          float y_tilde, float R_var, float gate);

/* dx dan P = S U D U^T S dalam satuan fisik (untuk injeksi dan metrik). */
void s3emu_get_dx(const s3emu_state_t *s, const s3emu_cfg_t *c, float dx[S3E_N]);
void s3emu_clear_dx(s3emu_state_t *s);
void s3emu_get_P(const s3emu_state_t *s, const s3emu_cfg_t *c, double P[S3E_N * S3E_N]);

/* Kuantisasi state nominal (p, v, q, ba, bg) ke ekf_nom_t, ditulis kembali ke float. */
void s3emu_quant_nominal(const s3emu_cfg_t *c, s3emu_stats_t *st, float *x, int n);

#endif
