/* s4_apfx.h -- Emulasi bit-accurate tipe Vitis HLS ap_fixed<W, I, Q, O> dalam C99.
 *
 * Konsep (UG1399 Vitis HLS):
 *   ap_fixed<W, I>  W = total bit, I = bit integer TERMASUK bit tanda, F = W - I bit pecahan.
 *   Rentang         [-2^(I-1), 2^(I-1) - 2^-F],  resolusi (LSB) = 2^-F.
 *   Contoh          ap_fixed<18,5>  -> [-16, +16),  LSB = 2^-13 = 1.22e-4
 *                   ap_fixed<27,9>  -> [-256, +256), LSB = 2^-18 = 3.81e-6
 *                   ap_fixed<48,16> -> [-32768, +32768), LSB = 2^-32
 *   Q (kuantisasi)  AP_TRN : potong ke arah minus tak hingga (floor). Default Vitis.
 *                   AP_RND : bulatkan ke plus tak hingga (floor(x + LSB/2)).
 *   O (overflow)    AP_WRAP: buang bit atas (two's complement). Default Vitis, berbahaya:
 *                            +16.5 pada <18,5> menjadi -15.5 (tanda terbalik).
 *                   AP_SAT : jepit ke nilai maksimum/minimum.
 *
 * Kenapa perlu emulator: tim belum punya Vitis HLS di PC. Dengan fungsi apfx_q() setiap
 * penugasan ke variabel bertipe ap_fixed di kode C++ HLS dapat ditiru di C biasa, sehingga
 * efek overflow, underflow, AP_TRN vs AP_RND, dan AP_SAT vs AP_WRAP dapat diukur sebelum RTL.
 *
 * Batas: nilai antara dihitung dalam double (53 bit mantisa), lalu dikuantisasi saat
 * "disimpan". Ini sama dengan semantik ap_fixed (hasil kali/jumlah dihitung lebar penuh,
 * dipotong saat penugasan) kecuali untuk hasil kali > 53 bit signifikan, yang bulatannya
 * jauh di bawah LSB tipe tujuan.
 */
#ifndef S4_APFX_H
#define S4_APFX_H

#include <stdint.h>

typedef enum { APQ_TRN = 0, APQ_RND = 1 } apfx_qmode_t;
typedef enum { APO_SAT = 0, APO_WRAP = 1 } apfx_omode_t;

/* W == 0 berarti "tanpa kuantisasi" (double murni), dipakai sebagai kembaran float. */
typedef struct {
    int W;
    int I;
} apfx_fmt_t;

typedef struct {
    apfx_qmode_t q;
    apfx_omode_t o;
} apfx_mode_t;

/* Statistik per variabel: rentang nilai sebelum kuantisasi dan kejadian kesalahan. */
typedef struct {
    double min, max;  /* min/max nilai asli (sebelum dipotong) */
    uint64_t n;       /* jumlah penugasan */
    uint64_t n_sat;   /* nilai di luar rentang: dijepit (SAT) atau dibungkus (WRAP) */
    uint64_t n_uflow; /* nilai != 0 yang menjadi 0 (underflow ke nol) */
    uint64_t n_nan;   /* NaN/Inf masuk (tidak ada di hardware; dicatat sebagai bug input) */
} apfx_stat_t;

void apfx_stat_reset(apfx_stat_t *st);

/* Kuantisasi x ke ap_fixed<f.W, f.I, m.q, m.o>. st boleh NULL. */
double apfx_q(double x, apfx_fmt_t f, apfx_mode_t m, apfx_stat_t *st);

/* Nilai maksimum dan LSB format (untuk laporan). */
double apfx_max(apfx_fmt_t f);
double apfx_lsb(apfx_fmt_t f);

#endif
