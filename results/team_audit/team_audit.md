# Audit Role 4 terhadap pipeline integrasi (dibangkitkan otomatis)

Data: `datasets/flight_input.csv` (2000 langkah IMU 100 Hz). Terintegrasi penuh (v2).
Twin = konfigurasi yang sama tanpa kuantisasi. E_cov = ||P - P_twin||_F / ||P_twin||_F.
Ground truth hanya posisi dan yaw; kecepatan acuan = beda pusat posisi GT.

| # | Konfigurasi | RMSE pos [m] | RMSE vel [m/s] | RMSE yaw [rad] | GNSS | clamp D | E_cov rata2 | E_cov maks | dpos maks [m] | E_orth maks | NaN |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | TEAM float (System_3 asli) | 0.8705 | 0.5322 | 0.0110 | 178 | 10734 | - | - | - | - | 0 |
| 1 | EMU twin S3 (tanpa kuantisasi) | 0.8709 | 0.5325 | 0.0110 | 178 | 10779 | 2.76e-03 | 7.44e-03 | 1.77e-02 | 5.31e-15 | 0 |
| 2 | S3 types TRN SAT | 1.9500 | 3.1337 | 1.7424 | 178 | 11141 | 9.14e+00 | 8.56e+01 | 4.08e+00 | 8.94e-01 | 0 |
| 3 | S3 types RND SAT | 0.5455 | 0.0598 | 0.0062 | 178 | 66995 | 8.75e-01 | 9.92e-01 | 1.59e+00 | 7.72e-02 | 0 |
| 4 | S3 types TRN WRAP | 31.8775 | 7.0599 | 1.5644 | 178 | 7522 | 2.07e+01 | 1.40e+02 | 4.07e+01 | 8.01e-01 | 0 |
| 5 | S3 types + recip fix | 0.5057 | 0.2611 | 0.0116 | 178 | 68556 | 6.84e-01 | 9.83e-01 | 1.78e+00 | 2.43e-01 | 0 |
| 6 | EMU twin usulan (S_max) | 0.5935 | 0.2327 | 0.0060 | 178 | 0 | - | - | - | 2.96e-15 | 0 |
| 7 | Usulan Role 4 RND SAT | 0.5848 | 0.2164 | 0.0054 | 178 | 0 | 8.47e-02 | 2.85e-01 | 1.51e-01 | 1.17e-03 | 0 |
| 8 | Usulan Role 4 TRN SAT | 0.5847 | 0.2171 | 0.0056 | 178 | 1277 | 1.03e-01 | 2.99e-01 | 1.67e-01 | 2.89e-02 | 0 |

## Rentang dinamis dan kesalahan: run 2 (S3 types TRN SAT)

| Variabel | Tipe | Format | min | max | maks format | LSB | penugasan | saturasi | underflow ke 0 |
|---|---|---|---|---|---|---|---|---|---|
| dx | err | ap_fixed<18,5> | -4.44 | 3.15 | 16 | 0.000122 | 34095 | 0 | 212 |
| U | u | ap_fixed<18,5> | -107 | 73.5 | 16 | 0.000122 | 731341 | 123662 | 262 |
| D | d | ap_fixed<27,9> | 0.0001 | 3.83 | 256 | 3.81e-06 | 99605 | 0 | 0 |
| W | u | ap_fixed<18,5> | -272 | 272 | 16 | 0.000122 | 14442192 | 347359 | 62270 |
| q_d | d | ap_fixed<27,9> | 1e-10 | 2.5e-07 | 256 | 3.81e-06 | 58176 | 0 | 58176 |
| dyn (dt,R,a,w) | dyn | ap_fixed<18,5> | -17 | 10.4 | 16 | 0.000122 | 77568 | 68 | 10 |
| y_tilde | err | ap_fixed<18,5> | -7.14 | 78.9 | 16 | 0.000122 | 2858 | 1 | 2 |
| f | err | ap_fixed<18,5> | -16 | 16 | 16 | 0.000122 | 28158 | 0 | 0 |
| g | acc | ap_fixed<48,16> | -0.496 | 6.22 | 3.28e+04 | 2.33e-10 | 28158 | 0 | 0 |
| S_total | acc | ap_fixed<48,16> | 0.0026 | 25.5 | 3.28e+04 | 2.33e-10 | 31016 | 0 | 0 |
| innov | acc | ap_fixed<48,16> | -7.15 | 16 | 3.28e+04 | 2.33e-10 | 2858 | 0 | 0 |
| alpha | acc | ap_fixed<48,16> | 0.0026 | 25.5 | 3.28e+04 | 2.33e-10 | 26870 | 0 | 0 |
| 1/x (inv) | inv | ap_fixed<32,18> | 0.0391 | 1.64e+04 | 1.31e+05 | 6.1e-05 | 101863 | 0 | 0 |
| lambda | acc | ap_fixed<48,16> | -1.28e+03 | 1.96e+03 | 3.28e+04 | 2.33e-10 | 26870 | 0 | 0 |
| ratio | acc | ap_fixed<48,16> | 0.149 | 1.01 | 3.28e+04 | 2.33e-10 | 26870 | 0 | 0 |
| k_vec | acc | ap_fixed<48,16> | -1.51 | 23.3 | 3.28e+04 | 2.33e-10 | 222301 | 0 | 2 |
| scale | acc | ap_fixed<48,16> | -19.9 | 11.3 | 3.28e+04 | 2.33e-10 | 2273 | 0 | 0 |
| d_j_acc | acc | ap_fixed<48,16> | 0 | 3.83 | 3.28e+04 | 2.33e-10 | 1963440 | 0 | 68 |
| num | acc | ap_fixed<48,16> | -1.18 | 7.08 | 3.28e+04 | 2.33e-10 | 13744080 | 0 | 28 |
| W_acc | acc | ap_fixed<48,16> | -272 | 272 | 3.28e+04 | 2.33e-10 | 16362000 | 0 | 0 |
| x_nom | nom | ap_fixed<32,12> | -20.8 | 16.6 | 2.05e+03 | 9.54e-07 | 108272 | 0 | 0 |

## Rentang dinamis dan kesalahan: run 7 (Usulan Role 4 RND SAT)

| Variabel | Tipe | Format | min | max | maks format | LSB | penugasan | saturasi | underflow ke 0 |
|---|---|---|---|---|---|---|---|---|---|
| dx | err | ap_fixed<18,5> | -3.93 | 6.75 | 16 | 0.000122 | 42660 | 0 | 4046 |
| U | u | ap_fixed<24,6> | -13.1 | 11.3 | 32 | 3.81e-06 | 775308 | 0 | 4325 |
| D | d | ap_fixed<27,8> | 0.00021 | 419 | 128 | 1.91e-06 | 103603 | 671 | 0 |
| W | u | ap_fixed<24,6> | -13.1 | 13.1 | 32 | 3.81e-06 | 14442192 | 0 | 302503 |
| q_d | d | ap_fixed<27,8> | 6.4e-05 | 0.000419 | 128 | 1.91e-06 | 58176 | 0 | 0 |
| dyn (dt,R,a,w) | dyn | ap_fixed<27,5> | -9.99 | 1 | 16 | 2.38e-07 | 77568 | 0 | 27 |
| y_tilde | err | ap_fixed<18,5> | -5.23 | 39.6 | 16 | 0.000122 | 2858 | 1 | 1 |
| f | err | ap_fixed<18,5> | -1.78 | 2.38 | 16 | 0.000122 | 28158 | 0 | 1923 |
| g | acc | ap_fixed<48,16> | -1.94 | 0.973 | 3.28e+04 | 2.33e-10 | 28158 | 0 | 0 |
| S_total | acc | ap_fixed<48,16> | 0.0308 | 2.67 | 3.28e+04 | 2.33e-10 | 31016 | 0 | 0 |
| innov | acc | ap_fixed<48,16> | -5.23 | 16 | 3.28e+04 | 2.33e-10 | 2858 | 0 | 0 |
| alpha | acc | ap_fixed<48,16> | 0.0308 | 2.67 | 3.28e+04 | 2.33e-10 | 30868 | 0 | 0 |
| 1/x (inv) | inv | ap_fixed<32,15> | 0.00781 | 4.77e+03 | 1.64e+04 | 7.63e-06 | 106432 | 0 | 0 |
| lambda | acc | ap_fixed<48,16> | -32.7 | 3.1 | 3.28e+04 | 2.33e-10 | 30868 | 0 | 0 |
| ratio | acc | ap_fixed<48,16> | 0.551 | 1 | 3.28e+04 | 2.33e-10 | 30868 | 0 | 0 |
| k_vec | acc | ap_fixed<48,16> | -2.16 | 6.09 | 3.28e+04 | 2.33e-10 | 266268 | 0 | 7 |
| scale | acc | ap_fixed<48,16> | -16.2 | 16.3 | 3.28e+04 | 2.33e-10 | 2844 | 0 | 0 |
| d_j_acc | acc | ap_fixed<48,16> | 0 | 128 | 3.28e+04 | 2.33e-10 | 1963440 | 0 | 7762 |
| num | acc | ap_fixed<48,16> | -35.9 | 33.9 | 3.28e+04 | 2.33e-10 | 13744080 | 0 | 5430 |
| W_acc | acc | ap_fixed<48,16> | -13.1 | 13.1 | 3.28e+04 | 2.33e-10 | 16362000 | 0 | 2192 |
| x_nom | nom | ap_fixed<32,12> | -20 | 16 | 2.05e+03 | 9.54e-07 | 117408 | 0 | 61 |

S_max usulan (log2 per kelompok p, v, th, ba, bg): 1, -4, -5, -7, -11
