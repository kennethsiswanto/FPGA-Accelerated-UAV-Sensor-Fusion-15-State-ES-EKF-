/* Semantik emulator ap_fixed (UG1399) dan angka-angka yang dikutip dokumen audit Role 4. */
#include "s4_apfx.h"
#include "test_util.h"

int main(void)
{
    const apfx_mode_t trn_sat = {APQ_TRN, APO_SAT}, rnd_sat = {APQ_RND, APO_SAT}, trn_wrap = {APQ_TRN, APO_WRAP};
    const apfx_fmt_t f8_4 = {8, 4}, err = {18, 5}, d = {27, 9}, acc = {48, 16}, inv = {32, 18}, none = {0, 0};
    apfx_stat_t st;
    TEST_BEGIN("ap_fixed emulator");

    /* ap_fixed<8,4>: LSB 1/16, rentang [-8, 7.9375]. */
    CHECK_NEAR(apfx_q(1.04, f8_4, trn_sat, NULL), 1.0, 0, "TRN: floor");
    CHECK_NEAR(apfx_q(1.04, f8_4, rnd_sat, NULL), 1.0625, 0, "RND: ke +inf pada setengah LSB");
    CHECK_NEAR(apfx_q(-1.03, f8_4, trn_sat, NULL), -1.0625, 0, "TRN negatif ke arah -inf");
    CHECK_NEAR(apfx_q(-1.03, f8_4, rnd_sat, NULL), -1.0, 0, "RND negatif");
    CHECK_NEAR(apfx_q(8.5, f8_4, trn_sat, NULL), 7.9375, 0, "SAT atas");
    CHECK_NEAR(apfx_q(-9.0, f8_4, trn_sat, NULL), -8.0, 0, "SAT bawah");
    CHECK_NEAR(apfx_q(8.5, f8_4, trn_wrap, NULL), -7.5, 0, "WRAP: 136 - 256 = -120 -> -7.5");
    CHECK_NEAR(apfx_q(0.123456789, none, trn_sat, NULL), 0.123456789, 0, "W = 0: tanpa kuantisasi");

    /* ekf_err_t / ekf_u_t = ap_fixed<18,5>: [-16, 16), LSB 2^-13. */
    CHECK_NEAR(apfx_max(err), 16.0 - ldexp(1.0, -13), 0, "maks <18,5>");
    CHECK_NEAR(apfx_q(16.5, err, trn_wrap, NULL), -15.5, 0, "WRAP membalik tanda (+16.5 -> -15.5)");
    CHECK_NEAR(apfx_q(16.5, err, trn_sat, NULL), apfx_max(err), 0, "SAT menjepit");

    /* Audit: q_d bias random walk 1e-10 hilang di ekf_d_t = ap_fixed<27,9> (LSB 3.81e-6). */
    apfx_stat_reset(&st);
    CHECK_NEAR(apfx_lsb(d), 3.814697265625e-6, 0, "LSB <27,9>");
    CHECK_NEAR(apfx_q(1e-10, d, trn_sat, &st), 0.0, 0, "1e-10 -> 0");
    CHECK_EQ(st.n_uflow, 1, "underflow tercatat");

    /* Audit: 1/1.5e-5 = 66667 melampaui ap_fixed<48,16> (maks 32768); 1/1e-4 aman. */
    apfx_stat_reset(&st);
    CHECK_NEAR(apfx_q(1.0 / 1.5e-5, acc, trn_sat, &st), apfx_max(acc), 0, "1/1.5e-5 tersaturasi");
    CHECK_EQ(st.n_sat, 1, "saturasi tercatat");
    CHECK_NEAR(apfx_q(1.0 / 1e-4, acc, trn_sat, NULL), 10000.0, 1e-6, "1/1e-4 muat");

    /* Temuan baru: ekf_inv_t = ap_fixed<32,18> hanya punya 14 bit pecahan. Membuat pembagi
     * bertipe ekf_inv_t membuat 1e-4 menjadi 2^-14, jadi 1/x = 16384, bukan 10000. */
    CHECK_NEAR(apfx_q(1e-4, inv, trn_sat, NULL), ldexp(1.0, -14), 0, "1e-4 dipotong ke 2^-14");
    CHECK_NEAR(1.0 / apfx_q(1e-4, inv, trn_sat, NULL), 16384.0, 0, "1/x salah 64 %");
    CHECK_NEAR(apfx_q(1.0 / 1e-4, inv, trn_sat, NULL), 10000.0, 1e-3, "pembagi presisi penuh: benar");

    /* Statistik min/max memakai nilai sebelum dipotong. */
    apfx_stat_reset(&st);
    (void)apfx_q(-3.0, err, trn_sat, &st);
    (void)apfx_q(20.0, err, trn_sat, &st);
    CHECK_NEAR(st.min, -3.0, 0, "min");
    CHECK_NEAR(st.max, 20.0, 0, "max asli");
    CHECK_EQ(st.n, 2, "jumlah penugasan");

    return TEST_END();
}
