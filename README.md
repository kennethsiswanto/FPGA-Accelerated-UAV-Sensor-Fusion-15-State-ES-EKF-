# System 4 — Fixed-Point & Bit-Accurate Model

Menentukan format bit (Q-format) dan skala agar ES-EKF 15-DOF tetap akurat di FPGA.

## Hasil
Konfigurasi terbaik (`include/system4.h`), lulus 4 test sintetis 60 s tanpa saturasi:

| Variabel | Format |
|---|---|
| p, v, q, bias (nominal) | Q16.16, Q8.24, Q2.30, Q4.28 |
| dx, U, D, ΔΦ (error/kovarians) | Q4.20, Q7.17, Q1.31, Q1.23 |

16-bit seragam gagal. D butuh 32 bit. Tipe System 3 (U 18-bit, D 27-bit) ditolak. Detail: `results/proof/best_config_proof.md`.

## Isi
| Folder | Fungsi |
|---|---|
| `include/system4.h` | Konfigurasi terbaik, ambang penerimaan, template DUT |
| `include/core`, `src/core` | Aritmetika fixed-point, divider, CORDIC |
| `include/model`, `src/model` | Adapter float↔fixed, model studi, konversi layout System 1–3 |
| `include/analysis`, `src/analysis` | Dataset sintetis, metrik RMSE, referensi dense |
| `tests/unit`, `tests/proof` | Unit test dan bukti konfigurasi terbaik |
| `docs/` | Kontrak antarmuka dan analisis |

## Jalankan
```bash
./scripts/run_all_tests.sh              # build + semua test
./scripts/run_all_tests.sh --analysis   # + analisis dan plot
./build/bin/system4_proof results       # bukti konfigurasi terbaik
```
Butuh `gcc` (C99), `make`, `python3` (hanya untuk plot).

## Integrasi dengan tim
Header ICD resmi ada di `third_party/icd/`. Perbedaan dengan System 1–3 (U 120 vs 105, Φₖ vs `imu_dyn`, Qd 15 vs 12) ada di `docs/INTERFACE_CONTRACT.md` bagian 8.
Belum ada: magnetometer, ekspor `.mem`, integrasi modul asli System 1–3.
