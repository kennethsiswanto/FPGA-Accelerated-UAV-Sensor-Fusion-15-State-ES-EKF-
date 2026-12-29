# Standar Fixed-Point Pre-HLS (Acuan Resmi Role 1–5)

**Branch:** `v2-pre-rtl` | **Target FPGA:** AMD Xilinx Kria KV260 (Zynq UltraScale+ MPSoC, DSP48E2) | **Referensi Header:** `include/icd/ekf_types_v2.h`

Dokumen ini mengunci keputusan tipe `ap_fixed<W, I, Q, O>` dan skema normalisasi state berdasarkan audit kuantisasi bit-accurate Role 4 ([ROLE4_AUDIT_PRE_RTL.md](ROLE4_AUDIT_PRE_RTL.md)) pada pipeline terintegrasi (`tools/s4_team_audit.c`).

---

## 1. Tabel Standar Tipe `ap_fixed` (`include/icd/ekf_types_v2.h`)

Aktif otomatis saat kompilasi Vitis HLS (`#if defined(EKF_USE_AP_FIXED) || defined(__SYNTHESIS__)`):

| Tipe | Format Resmi Vitis HLS | Rentang | Resolusi (LSB) | Penggunaan Utama |
| :--- | :--- | :---: | :---: | :--- |
| `ekf_nom_t` | `ap_fixed<32, 12, AP_RND, AP_SAT>` | $[-2048,\,+2048)$ | $2^{-20} \approx 9.54 \times 10^{-7}$ | Nominal state $x_{\text{nom}}$ (posisi, kecepatan, kuaternion, bias) |
| `ekf_err_t` | `ap_fixed<18,  5, AP_RND, AP_SAT>` | $[-16,\,+16)$ | $2^{-13} \approx 1.22 \times 10^{-4}$ | Error state $\delta x$, inovasi ternormalisasi $\tilde{y}_n$, vektor $f$ |
| `ekf_u_t` | `ap_fixed<24,  6, AP_RND, AP_SAT>` | $[-32,\,+32)$ | $2^{-18} \approx 3.81 \times 10^{-6}$ | Faktor $U[105]$ & workspace Thornton $W[15 \times 27]$ |
| `ekf_d_t` | `ap_fixed<27,  8, AP_RND, AP_SAT>` | $[-128,\,+128)$ | $2^{-19} \approx 1.91 \times 10^{-6}$ | Diagonal $D[15]$ & process noise $q_d[12]$ (pas port A DSP48E2 27-bit) |
| `ekf_acc_t` | `ap_fixed<48, 16, AP_RND, AP_SAT>` | $[-32768,\,+32768)$ | $2^{-32} \approx 2.33 \times 10^{-10}$ | Akumulator MAC 48-bit DSP48E2 ($d_j$, $S$, $\alpha$, $\lambda$, $k$) |
| `ekf_inv_t` | `ap_fixed<32, 15, AP_RND, AP_SAT>` | $[-16384,\,+16384)$ | $2^{-17} \approx 7.63 \times 10^{-6}$ | Reciprocal $1/d_j$ & $1/\alpha$ (aman untuk $1/\text{EKF\_D\_MIN} = 10{,}000$) |
| `ekf_dyn_t` | `ap_fixed<27,  5, AP_RND, AP_SAT>` | $[-16,\,+16)$ | $2^{-22} \approx 2.38 \times 10^{-7}$ | Input dinamika ($dt$, $R_q$, $a$, $\omega$) & blok aktif $\Phi_k$ ($A, B, W$) |

---

## 2. Normalisasi Per Kelompok State (`EKF_SCALE_LOG2`)

```c
#define EKF_SCALE_LOG2 { 1, -4, -5, -7, -11 }   /* s_i = 2^k untuk [p, v, theta, ba, bg] */
```

- **Alasan:** Di satuan fisik, $q_d$ bias gyro ($\sim 10^{-10}$) mengalami underflow total (100% menjadi 0) di `ap_fixed<27, 9>`, sedangkan entri $U$ dan $W$ mencapai $\pm 272$ (saturasi di `ap_fixed<18, 5>`).
- **Transformasi:** $\delta x_n = \delta x / s_i$, $D_n = D / s_i^2$, $U_n(i,j) = U(i,j)\cdot s_j/s_i$, $q_{d,n} = q_d / s_g^2$, $\Phi_n(i,j) = \Phi(i,j)\cdot s_j/s_i$.
- **Biaya Hardware:** Karena seluruh $s_i$ adalah pangkat dua, seluruh penskalaan pada antarmuka IP Core menjadi **bit-shift murni (0 DSP, 0 LUT aritmetika)**.

---

## 3. Aturan Wajib Implementasi Vitis HLS (Role 1–5)

1. **Wajib `AP_RND` + `AP_SAT`:** Mode default Vitis (`AP_WRAP`) menyebabkan wrap-around yang meledakkan RMSE posisi (> 30–250 m); `AP_TRN` menambah bias akumulatif dan $E_{\text{cov}}$ ~7x lebih besar dibanding `AP_RND`.
2. **Jangan Potong Penyebut Reciprocal:** Tulis `(ekf_inv_t)((ekf_acc_t)1.0f / (ekf_acc_t)d_j)` dan `(ekf_inv_t)((ekf_acc_t)1.0f / alpha)` agar penyebut tidak terpotong sebelum pembagian (sudah dikunci di `src/algebra/ekf_algebra_v2.c`).
3. **Batas Guard Numerik:** Pertahankan `EKF_D_MIN = 1.0e-4f` (pada domain $D_n$ saat HLS) dan `EKF_INNOV_MAX = 150.0f` sebelum kuadrat inovasi; pastikan $16^2 > \gamma \cdot S_{n,\text{maks}}$ agar outlier tersaturasi pada `ekf_err_t` tetap tertolak oleh Mahalanobis gate.
4. **Kesiapan AXI4-Lite & BRAM:** Propagasikan register status `clamp_count` & `error_clamp` ke AXI4-Lite, pastikan jalur `reset_init` membersihkan BRAM (`U, D, dx, x_nom`, circular buffer `head=0, count=0`), dan perhitungkan lonjakan burst delayed GNSS replay (16–32x langkah normal) terhadap budget 10 ms @ 100 Hz.

---

## 4. Ringkasan Bukti Audit (`flight_input.csv`, 2000 langkah)

| Konfigurasi | RMSE Pos [m] | RMSE Vel [m/s] | RMSE Yaw [rad] | Clamp D | $E_{\text{orth}}$ maks | Status |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Tipe lama `ekf_types_v2.h` (`TRN, WRAP`) | 31.88–252.1 | 7.06–43.0 | 1.56–1.79 | 7 522 | 0.80 | **GAGAL (Divergen)** |
| Tipe lama `ekf_types_v2.h` (`TRN, SAT`) | 1.55–1.95 | 1.91–3.13 | 1.50–1.74 | 11 141 | 0.89 | **GAGAL (Saturasi U/W & underflow $q_d$)** |
| **Standar Resmi Pre-HLS (`RND, SAT` + `S_max`)** | **0.57–0.58** | **0.21–0.22** | **0.0052–0.0054** | **0** | **$1.2 \times 10^{-3}$** | **LULUS (0 saturasi U/W/D, 0 underflow $q_d$)** |
