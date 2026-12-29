# Audit Pre-RTL Role 4: kuantisasi kode tim dengan tipe `ap_fixed`

Dokumen ini menjawab lima item Role 4 di *To-Do List Perbaikan Audit 15-State ES-EKF (Pre-RTL)*,
memakai kode tim yang sebenarnya (Role 1, 2, 3 dan pipeline integrasi System 5), bukan model studi.
Semua angka berasal dari `tools/s4_team_audit.c` pada `flight_input.csv` integrasi (2000 langkah IMU
100 Hz, 20 detik) dan dapat diulang dengan `make audit`.

## 1. Cara kerja audit

```
flight_input.csv ─┬─ run 0  TEAM float     : kode Role 3 asli (float) lewat bridge integrasi
                  ├─ run 1  twin S3        : emulator tanpa kuantisasi  ── harus = run 0
                  ├─ run 2..5  tipe S3     : emulator dengan ap_fixed System_3 (TRN/RND/WRAP/+fix)
                  ├─ run 6  twin usulan    : emulator tanpa kuantisasi + normalisasi S_max
                  └─ run 7..8  usulan      : emulator dengan tipe usulan Role 4 (RND/TRN)
                     setiap langkah: predict Role 1 → Thornton → Bierman baro/yaw/GNSS tertunda → injeksi Role 2
```

Tiga komponen yang dibuat untuk audit ini:

| File | Isi |
|---|---|
| `include/team/s4_apfx.h`, `src/team/s4_apfx.c` | Emulator `ap_fixed<W,I,Q,O>` Vitis HLS di C99: AP_TRN/AP_RND, AP_SAT/AP_WRAP, statistik min/max, saturasi, underflow |
| `include/team/s4_s3emu.h`, `src/team/s4_s3emu.c` | Thornton MWGS dan Bierman sparse Role 3, baris per baris, dengan setiap penugasan dikuantisasi sesuai tipe `ekf_types_v2.h` |
| `tools/s4_team_audit.c` | Pipeline integrasi (alur sama dengan `main_pipeline.c`), banyak konfigurasi berjalan lockstep, laporan otomatis |

Kode tim disalin apa adanya ke `third_party/team/` (sumber dan commit di `SOURCES.md`).

**Bagaimana kita tahu emulatornya benar?** `tests/unit/test_s3emu.c` menjalankan 40 langkah acak
Thornton + Bierman pada kode float Role 3 dan pada emulator tanpa kuantisasi. Hasil D, U, dan dx harus
sama (galat relatif < 1e-4, sisa beda float vs double). Pada data terbang, run 1 juga identik dengan
run 0 (RMSE posisi 0,87099 m di keduanya, E_cov maks 2,5e-5).

### Konsep: penugasan ap_fixed

Di C++ HLS, ekspresi `a * b + c` dihitung lebar penuh, lalu **dipotong saat disimpan** ke variabel
bertipe `ap_fixed`. Emulator meniru persis aturan itu:

```c
/* C++ HLS (Role 3):  ekf_u_t u_ij = (ekf_u_t)(num * (ekf_acc_t)inv_dj);   */
uij = Q(u, num * inv, S3V_U);          /* s4_s3emu.c: hitung double, potong ke ekf_u_t */

/* C++ HLS:  acc += (ekf_acc_t)D_bar[k] * w_jk * w_jk;                    */
dj = Q(acc, dj + Dbar[k] * wjk * wjk, S3V_DJ);
```

`Q()` memanggil `apfx_q()`, yang menggeser nilai ke domain integer, membulatkan, lalu menjepit:

```c
s = ldexp(x, f.W - f.I);                           /* x * 2^F, F = bit pecahan        */
r = (m.q == APQ_TRN) ? floor(s) : floor(s + 0.5);  /* TRN: ke -inf, RND: ke +inf       */
if (r > hi || r < lo) {                            /* di luar W bit bertanda           */
    if (m.o == APO_SAT) r = (r > hi) ? hi : lo;    /* AP_SAT: jepit                    */
    else { /* AP_WRAP: ambil W bit terbawah, tanda bisa terbalik */ }
}
```

## 2. Hasil utama

| # | Konfigurasi | RMSE pos [m] | RMSE vel [m/s] | RMSE yaw [rad] | clamp D | E_cov rata2 | E_cov maks | dpos maks vs twin |
|---|---|---|---|---|---|---|---|---|
| 0 | TEAM float (kode asli) | 0.871 | 0.532 | 0.0110 | (10 793) | – | – | – |
| 2 | Tipe System_3, TRN SAT | 1.547 | 1.908 | **1.495** | 12 742 | 7.07 | 65.1 | 6.05 m |
| 3 | Tipe System_3, RND SAT | 0.552 | 0.060 | 0.0061 | 66 995 | 0.875 | 0.992 | 1.60 m |
| 4 | Tipe System_3, TRN **WRAP** | **252.1** | 43.0 | 1.787 | 7 492 | 22.1 | 165 | 641 m |
| 5 | Tipe System_3 + perbaikan reciprocal | 0.569 | 0.316 | 0.0139 | 68 977 | 0.685 | 0.985 | 1.98 m |
| 6 | Twin usulan (tanpa kuantisasi) | 0.570 | 0.208 | 0.0052 | 0 | – | – | – |
| **7** | **Usulan Role 4, RND SAT** | **0.571** | **0.208** | **0.0052** | **0** | **0.43 %** | **0.96 %** | **3.0 cm** |
| 8 | Usulan Role 4, TRN SAT | 0.571 | 0.209 | 0.0052 | 1 277 | 2.98 % | 4.49 % | 3.3 cm |

Ringkasnya: dengan tipe `ekf_types_v2.h` apa adanya, filter **tidak layak disintesis**, karena sikap
divergen dan kovarians menyimpang 65×. Usulan Role 4 membuat versi fixed-point sama dengan kembarannya
dalam 1 %, tanpa saturasi, tanpa underflow q_d, dan tanpa clamp D.

> Run 3 (RND) terlihat lebih dekat ke ground truth daripada float, tetapi E_cov 0,99 dan selisih posisi
> 1,6 m terhadap kembarannya menunjukkan itu **filter yang berbeda**: U tersaturasi, D di-clamp 66 995 kali.
> Kedekatan ke GT di sini kebetulan, bukan tanda kuantisasi yang baik. Karena itu yang dipakai untuk menilai
> kuantisasi adalah E_cov terhadap kembaran, bukan RMSE terhadap GT.

## 3. Lima item audit Role 4

### Item 1: overflow reciprocal `1/EKF_D_MIN` di `ekf_acc_t`

**Masalah awal.** `1/1.5e-5 = 66 667` melampaui `ap_fixed<48,16>` (maks 32 768). System_3 v2.1 sudah
menaikkan `EKF_D_MIN` ke `1e-4` dan menambah tipe `ekf_inv_t = ap_fixed<32,18>`. Terukur: nilai 1/x
maksimum 16 384, jadi overflow memang hilang.

**Bug baru yang ditemukan emulator.** Kode Role 3 menulis:

```c
ekf_inv_t inv_dj = (ekf_inv_t)1.0f / (ekf_inv_t)d_j;   /* ekf_algebra_v2.c */
```

Pembagi `d_j` ikut dipotong ke `ekf_inv_t`, yang hanya punya **14 bit pecahan** (LSB 6,1e-5).
Untuk `d_j = 1e-4`, pembaginya menjadi 2⁻¹⁴, sehingga 1/x = 16 384, bukan 10 000 (galat 64 %).
`R_mag = 0.0025` menjadi 0,00244 (galat 2,4 % pada gain). Test `test_s3emu` membuktikannya: galat gain
Bierman > 0,5 % dengan kode asli, < 0,3 % setelah diperbaiki.

**Perbaikan** (`recip_fix` di emulator; usulan untuk Role 3):

```c
ekf_inv_t inv_dj = (ekf_inv_t)(1.0 / d_j);   /* pembagi tetap dalam presisi ekf_d_t / ekf_acc_t */
```

Selain itu, `ekf_inv_t` cukup `ap_fixed<32,15>`: 1/x ≤ 1/EKF_D_MIN = 10 000 butuh 15 bit integer,
dan 3 bit sisanya dipindah ke pecahan.

### Item 2: underflow q_d (bias random walk) di `ekf_d_t`

**Terukur:** dengan noise tim (`sigma_acc = sigma_gyr = 0.005`, `sigma_ba_rw = 1e-3`, `sigma_bg_rw = 1e-4`,
dt = 0,01), **seluruh 12 elemen q_d menjadi 0** (58 176 dari 58 176 penugasan). Bukan hanya bias gyro
(1e-10), tetapi juga accel/gyro (2,5e-7) yang sudah di bawah LSB `ap_fixed<27,9>` (3,81e-6).
Artinya filter fixed-point System_3 berjalan **tanpa process noise sama sekali**.

**Kenapa `EKF_QD_SCALE` tunggal di `ekf_types_v2.h` tidak cukup.** Mengalikan q_d saja dengan konstanta
mengubah model noise (secara matematika salah). Mengalikan seluruh D, q_d, dan R dengan konstanta yang sama
memang aman, tetapi tidak menyelesaikan rasio dinamisnya: D posisi ~2 m², q_d bias gyro 1e-10, rasio 2·10¹⁰
(35 bit). Yang dibutuhkan adalah **normalisasi per kelompok state** (S_max):

```
dx_n = dx / s_i          D_n = D / s_i²          U_n(i,j) = U(i,j) · s_j / s_i
q_d_n = q_d / s_g²        Phi_n(i,j) = Phi(i,j) · s_j / s_i
y_n = y / s_idx,  R_n = R / s_idx²   (h_n tetap e_idx, jadi Bierman sparse tidak berubah)
```

Dengan `s` pangkat dua, semua perkalian skala menjadi **geser bit (gratis di hardware)**. Di emulator:

```c
c_pv = Q(dyn, dt * sh(c, 0, 1), -1);          /* blok dp-dv: dt * s_v / s_p */
Fvba[3*r+0] = Q(dyn, -r0 * dt * s_vba, -1);   /* blok dv-dba: * s_ba / s_v   */
Dbar[S3E_N + i] = Q(d, qd_in[i] / (sg * sg), S3V_QD);   /* q_d per kelompok */
```

Test `test_s3emu` memastikan normalisasi tidak mengubah matematika: P dan dx fisik sama (galat < 1e-9).

**Aturan memilih S_max** (penting, karena pilihan awal saya sempat salah):

| Aturan | Kenapa |
|---|---|
| (a) \|dx_n\| dan \|y_n\| yang diterima < 16 | rentang `ekf_err_t = ap_fixed<18,5>` |
| (b) 16² > γ·S_n,maks | **Temuan:** `y_tilde` dikonversi ke `ekf_err_t` sebelum gating. Outlier yang tersaturasi ke ±16 bisa **lolos gate** bila 9·S_n > 256. Pilihan awal s_θ = 2⁻⁷ membuat outlier yaw (±π/2⁻⁷ ≈ 402 → 16) diterima. |
| (c) q_d_n ≥ ~20 LSB `ekf_d_t` | tidak underflow, presisi ≤ 5 % |
| (d) D_n,maks < 2^(I−1) dengan headroom | tidak saturasi |

Hasil: **s = 2^{+1, −4, −5, −7, −11}** untuk p, v, θ, ba, bg. q_d_n terkecil 6,4e-5 (34 LSB), D_n maks 83,9 (< 128).

### Item 3: mode saturasi AP_SAT

Run 4 (AP_WRAP, default Vitis bila `AP_SAT` lupa ditulis) membuat posisi meledak ke **RMSE 252 m**.
Satu wrap-around pada U membalik tanda koreksi. System_3 v2.1 sudah menulis `AP_SAT` di semua tipe;
audit ini menjadi buktinya.

Temuan tambahan: **AP_RND jauh lebih baik daripada AP_TRN.** AP_TRN selalu membulatkan ke bawah, jadi
galatnya bias dan menumpuk. Contohnya `dt = 0.01` menjadi 0,009888 (−1,1 %) di `ap_fixed<18,5>`. Pada
usulan, TRN memberi E_cov 7× lebih besar dan memicu 1 277 clamp D yang tidak terjadi dengan RND.
Usulan: `AP_RND` untuk semua tipe penyimpanan (biayanya satu penjumlah per konversi).

### Item 4: logging rentang dinamis dan jumlah saturasi

Setiap penugasan bertipe dicatat min/max (nilai sebelum dipotong), saturasi, dan underflow ke nol.
Tabel lengkap ada di `results/team_audit/team_audit.md` dan `ranges.csv`. Inti untuk tipe System_3:

| Variabel | Tipe | Rentang terukur | Batas tipe | Saturasi | Underflow |
|---|---|---|---|---|---|
| U | `ap_fixed<18,5>` | −168 … 210 | ±16 | 136 957 | 289 |
| W | `ap_fixed<18,5>` | −272 … 272 | ±16 | 384 556 | 64 945 |
| q_d | `ap_fixed<27,9>` | 1e-10 … 2,5e-7 | LSB 3,8e-6 | 0 | **58 176 (semua)** |
| y_tilde | `ap_fixed<18,5>` | −7,1 … 78,6 | ±16 | 1 | 0 |
| 1/x | `ap_fixed<32,18>` | 0,035 … 16 384 | 131 072 | 0 | 0 |
| lambda | `ap_fixed<48,16>` | −1 670 … 2 149 | ±32 768 | 0 | 0 |

U dan W dalam satuan fisik mencapai ratusan karena kopling posisi–bias. Itu alasan kedua normalisasi:
dengan S_max, \|U_n\| maks 13,1 sehingga `ap_fixed<24,6>` (±32) cukup dengan headroom 2×.

### Item 5: metrik ilmiah

Tool menghitung untuk setiap konfigurasi:

| Metrik | Definisi |
|---|---|
| RMSE posisi 3D, Z | terhadap GT `gt_px, gt_py, gt_pz` |
| RMSE kecepatan | terhadap beda pusat posisi GT (dataset tidak punya kecepatan GT) |
| RMSE yaw | terhadap `gt_yaw`, dibungkus ke [−π, π] |
| E_cov | ‖P − P_twin‖_F / ‖P_twin‖_F, P 15×15 lengkap = S·U·D·Uᵀ·S |
| E_orth | maks \|⟨w_i, w_j⟩_D̄\| / √(⟨w_i,w_i⟩⟨w_j,w_j⟩) baris W akhir MWGS (harus 0) |
| AP_TRN vs AP_RND | run 2 vs 3, dan 8 vs 7 |

Roll dan pitch **tidak bisa** dihitung karena `flight_input.csv` hanya punya GT yaw. Ini perlu ditulis
sebagai batasan di paper, atau dataset ditambah GT sikap penuh.

## 4. Temuan untuk role lain (tidak diubah oleh Role 4)

1. **Role 3: `EKF_D_MIN = 1e-4` dalam satuan fisik terlalu tinggi.** P0 tim adalah D_θ = 1e-4,
   D_ba = 5e-5, D_bg = 2e-5. Jadi sikap dan bias langsung berada di lantai clamp sejak awal. Algoritma float
   itu sendiri melakukan 10 793 clamp (dihitung pada run 1, yang identik dengan kode float). Clamp di tengah MWGS juga merusak ortogonalitas (E_orth 3,6e-3 bahkan
   dalam double). Dengan D_MIN di domain ternormalisasi, lantai fisiknya menjadi 1e-4·s² dan clamp = 0.
   Akibatnya pada kembaran tanpa kuantisasi, RMSE posisi 0,87 → 0,57 m, kecepatan 0,53 → 0,21 m/s,
   yaw 0,011 → 0,005 rad.
2. **Role 3/5: `clamp_count` dan `error_clamp` hilang di integrasi.** `ekf_algebra_v2_adapter.c` membuat
   `es_ekf_t` baru (memset 0) di setiap panggilan dan tidak menyalin counter kembali, sehingga flag AXI4-Lite
   `error_clamp` selalu 0.
3. **Role 3: pre-check `EKF_INNOV_MAX`.** Di semantik `ap_fixed`, `innov * innov` dihitung lebar penuh
   (96 bit) dan tidak overflow saat dibandingkan. Pre-check tetap berguna bila hasil kuadrat pernah disimpan
   ke `ekf_acc_t`. Yang lebih berbahaya adalah aturan (b) di atas: saturasi `y_tilde` sebelum gating.
4. **Role 1:** input dinamika (`dt`, `R_q`, `a`, `w`) dan blok Φ butuh presisi lebih dari `ekf_err_t`.
   Tipe `ekf_dyn_t = ap_fixed<27,5>` menurunkan E_cov dari 8,5 % ke 1 %.

## 5. Usulan perubahan `ekf_types_v2.h` (untuk didiskusikan dengan Role 3)

```c
#ifdef EKF_USE_AP_FIXED
typedef ap_fixed<32, 12, AP_RND, AP_SAT> ekf_nom_t;  /* tetap, TRN -> RND                     */
typedef ap_fixed<18,  5, AP_RND, AP_SAT> ekf_err_t;  /* dx, y_tilde, f                        */
typedef ap_fixed<24,  6, AP_RND, AP_SAT> ekf_u_t;    /* 18 -> 24 bit, juga workspace W         */
typedef ap_fixed<27,  8, AP_RND, AP_SAT> ekf_d_t;    /* lebar sama (port DSP 27), I 9 -> 8     */
typedef ap_fixed<48, 16, AP_RND, AP_SAT> ekf_acc_t;  /* tetap                                  */
typedef ap_fixed<32, 15, AP_RND, AP_SAT> ekf_inv_t;  /* I 18 -> 15, pembagi tidak dipotong      */
typedef ap_fixed<27,  5, AP_RND, AP_SAT> ekf_dyn_t;  /* BARU: dt, R_q, a, w, blok F_* Thornton   */
#endif
/* Normalisasi S_max (log2) per kelompok p, v, th, ba, bg; EKF_D_MIN berlaku pada D_n. */
#define EKF_SCALE_LOG2 { 1, -4, -5, -7, -11 }
```

Biaya: `ekf_u_t` 24 bit melebihi port B DSP48E2 (18 bit), sehingga perkalian U × D butuh 2 DSP atau
U ditaruh di port A (27 bit). Penyimpanan U: 105 × 24 = 2 520 bit (dari 1 890).

## 6. Batasan

- **Jalur nominal** (predict Role 1, injeksi Role 2) masih float. Yang dikuantisasi hanya penyimpanan `x_nom`
  ke `ekf_nom_t` setelah setiap langkah.
- **Bierman dense** (magnetometer 3-axis) belum diemulasi, karena pipeline integrasi hanya memakai versi sparse.
- **Data hanya 20 detik.** Item 4 meminta log terbang terpanjang; jalankan ulang
  `s4_team_audit <log_panjang.csv>` begitu dataset System 5 tersedia, karena headroom U (13,1 dari 32)
  dan D (83,9 dari 128) harus dicek ulang.
- Hasil kali > 53 bit dihitung dalam double. Galatnya jauh di bawah LSB tipe tujuan, tetapi ini bukan
  pengganti C-simulation Vitis HLS. Begitu Vitis tersedia, usulan di bagian 5 harus diverifikasi dengan
  `ap_fixed.h` asli.

## 7. Menjalankan

```bash
make audit                                   # laporan: results/team_audit/team_audit.md
./build/bin/s4_team_audit <data.csv> <folder> sweep   # bandingkan kandidat lebar bit
./scripts/run_all_tests.sh                   # termasuk test_apfx, test_s3emu, dan audit
```
