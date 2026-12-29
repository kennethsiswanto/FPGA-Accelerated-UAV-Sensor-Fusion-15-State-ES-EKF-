# Status To-Do List Audit Pre-RTL: Role 1

Sumber: `TDL_Senin.pdf`, 6 item Role 1. Basis kode: repo tim `kennethsiswanto/FPGA-Accelerated-UAV-Sensor-Fusion-15-State-ES-EKF-`, commit `2e69d42`.

## Ringkasan

| # | Item | Status | Perubahan utama |
| --- | --- | --- | --- |
| 1 | Validasi `dt` | Selesai | `ekf_predict()` mengembalikan status. `main_pipeline.c` melewati Thornton jika sampel ditolak |
| 2 | ENU ke NED | Selesai | `ekf_frame.h`, dipakai di semua titik konversi `main_pipeline.c` |
| 3 | Guard normalisasi | Selesai | jendela \|q\|² dan batas rotasi per langkah |
| 4 | Aliasing `ekf_quat_mul()` | Selesai | hasil disimpan di variabel lokal dulu |
| 5 | Evaluasi orde-2 | Selesai | orde-2 diaktifkan untuk kuaternion dan blok W |
| 6 | Handoff Φₖ dan `qd` | Selesai | Φₖ dihitung sekali di Role 1, `qd` berukuran 12 |

Uji: seluruh uji repo tim lulus, 15/15 uji Python, 18/18 self-test C, dan uji handoff.

## Hasil pada `flight_input.csv` (2000 langkah, 100 Hz)

| Metrik | Sebelum | Sesudah |
| --- | --- | --- |
| RMSE posisi 3D | 0,6075 m | 0,6073 m |
| RMSE Z | 0,0710 m | 0,0710 m |
| RMSE yaw | 0,4166° | 0,4166° |
| NEES posisi (ideal 3) | 2,01 | 2,01 |

Pada data normal akurasinya praktis sama. Manfaatnya terlihat saat satu bagian data IMU dirusak:

| Gangguan (mulai t = 7 s) | RMSE 3D sebelum | RMSE 3D sesudah |
| --- | --- | --- |
| `dt` = NaN, 1 sampel | NaN, filter mati | 0,60 m |
| `dt` = 5 s, 1 sampel | 99,4 m | 0,60 m |
| `dt` = −0,01 s, 20 sampel | 1,21 m | 0,70 m |
| `wz` = 700 rad/s, 1 sampel | 0,68 m | 0,60 m |
| `wz` = NaN, 1 sampel | NaN, filter mati | 0,60 m |

## Rincian

### 1. Validasi dt

Diterima jika `EKF_DT_MIN` (1e-4 s) ≤ dt ≤ `EKF_DT_MAX` (0,05 s). Perbandingan ditulis agar NaN gagal tanpa `isnan()`. Jika ditolak, p, v, q, U, dan D tidak berubah. Jumlah penolakan dicetak di ringkasan pipeline.

Konsekuensi: gerak selama jeda yang ditolak tidak diintegrasikan. Posisi tertinggal sebesar v·Δt sampai koreksi GNSS berikutnya.

### 2. ENU ke NED

| Besaran | Pemetaan |
| --- | --- |
| Posisi, kecepatan, percepatan, GNSS | (E, N, U) → (N, E, −U) |
| `wz` (sumbu z ke atas) | −wz |
| `gt_yaw`, `mag_yaw` | ψ_ned = π/2 − ψ_enu |
| Kovarians keluaran | P_EE = P[y,y], P_NN = P[x,x], tanda P_EU dan P_NU dibalik |

Kode lama hanya membalik z (determinan −1, left-handed).

RMSE tidak berubah karena dataset ini tidak dapat memperlihatkan bug tersebut: `wx` dan `wy` selalu nol, dan percepatan di CSV sudah dalam kerangka dunia, lalu diputar ke body dengan q hasil estimasi. Kesalahan tanda di kode lama saling meniadakan. Pada IMU body sungguhan dengan roll dan pitch, bug itu akan tampak. Dataset dengan IMU body mentah diperlukan untuk membuktikannya di tingkat pipeline.

### 3. Guard normalisasi

- \|q\|² harus di antara 0,75 dan 1,25. Di luar itu q tidak diubah.
- Rotasi per langkah maksimum 1 rad (`EKF_DTHETA2_MAX`). Batas ini perlu karena dengan orde-2 lonjakan 3,5 rad menghasilkan \|q\|² = 1,01, sehingga lolos dari guard pertama.
- Kuaternion diperiksa sebelum p dan v ditulis, jadi langkah yang ditolak tidak mengubah apa pun.

### 4. Aliasing

`ekf_quat_mul(q, dq, q)` aman. Uji gagal jika versi lama dikembalikan.

### 5. Orde-2

| Laju, IMU 100 Hz | Galat sikap 10 s, orde-1 | orde-2 | Kovarians sikap 1 s, orde-1 | orde-2 |
| --- | --- | --- | --- | --- |
| 3 rad/s | 0,129° | 2,9e-6° | ×1,063 | ×1,00001 |
| 6 rad/s | 1,031° | 9,3e-5° | ×1,288 | ×1,0002 |
| 10 rad/s | 4,768° | 1,2e-3° | ×2,137 | ×1,0017 |

Nilai ideal kovarians adalah ×1. Orde-2 menambah sekitar 20 perkalian per langkah, tanpa pembagian atau akar. Pada dataset tim (0,4 rad/s) kedua orde memberi RMSE yang sama, jadi manfaatnya hanya pada manuver cepat. ICD menetapkan orde-1, sehingga default baru ini perlu disetujui tim. Kembali ke orde-1: `-DEKF_QUAT_EXP_ORDER=1`.

### 6. Handoff

`p = 12` adalah jumlah sumber noise: accel, gyro, bias accel, dan bias gyro, masing-masing 3 sumbu.

```c
if (ekf_predict(ekf, acc, gyr, dt, noise, &phi, qd) != EKF_PREDICT_OK) return false;
ekf_bridge_thornton_time_update(ekf, &phi, qd);
```

`ekf_phi_t` berisi dt, A, B, W, dan R(q̂ₖ₋₁). R dipakai Thornton untuk memetakan noise accelerometer. Setelah Thornton, U·D·Uᵀ sama dengan Φ P Φᵀ + G Q_d Gᵀ (galat relatif maksimum 6,5e-7, 500 langkah).

## Yang perlu dibahas dengan tim

1. **Role 3:** tanda tangan bridge berubah dan `thornton_mwgs_time_update_phi()` ditambahkan. Fungsi Thornton lama tetap ada, hasilnya sama bit demi bit pada 5000 kasus acak.
2. **Role 3:** konversi U[120] ke U[105] masih ada di bridge (item Role 3).
3. **Role 4:** model fixed-point (`ekf_s4_ref_*.c`) masih memakai Φₖ orde-1.
4. **Role 5:** accelerometer NaN belum ditolak (`isfinite()` input CSV), dan kecepatan awal masih ditulis tetap di `main_pipeline.c`.
