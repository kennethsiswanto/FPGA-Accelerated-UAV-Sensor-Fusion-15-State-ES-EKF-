# ES-EKF Time Update (Prediction Step)

Prediction step of a 15-state quaternion Error-State Extended Kalman Filter (ES-EKF) for IMU/GNSS fusion on a UAV, written as a reference for an FPGA implementation. It is available in pure Python and in C99, with no external matrix library.

Every IMU sample (200 to 1000 Hz), `ekf_predict()`:

1. removes the estimated IMU bias,
2. computes the rotation matrix R(q) once,
3. builds the state transition matrix Φₖ and the process noise Q_d from the state **before** integration,
4. integrates position, velocity and attitude,
5. re-normalizes the quaternion without a square root.

Φₖ and Q_d are then passed to the covariance update (Thornton, UDUᵀ form), which is not part of this repository.

## Repository layout

```
c/
  ekf_types.h          shared data types from the team ICD (do not edit)
  ekf_predict.h/.c     prediction step: no malloc, no sqrt, no sin/cos
  test_predict_main.c  test harness (static test and C vs Python cases)
  Makefile
python/
  es_ekf_predict.py    pure Python reference model, same structure as the C code
  test_predict.py      9 verification tests (numpy is used only here)

## Requirements

- Python 3.8 or newer, with numpy (only for the tests)
- gcc (C99), and make on Linux/macOS

## Build and test

Build the C code first, because test T9 compares the C output with Python.

### Linux / macOS / WSL

```bash
cd c
make            # builds test_predict and test_predict_o2
make check      # 60 s static test
cd ../python
python3 test_predict.py
```

### Windows (PowerShell, gcc from WinLibs or MSYS2)

```powershell
cd c
gcc -std=c99 -O2 -Wall -Wextra -Wpedantic -Wshadow -Wconversion -Werror -o test_predict.exe ekf_predict.c test_predict_main.c
.\test_predict.exe static
cd ..\python
python test_predict.py
```

Expected result: `9/9 tests passed`.

## Interface

```c
es_ekf_t ekf;
ekf_noise_t noise = { 0.05f, 0.005f, 1.0e-3f, 1.0e-4f };
ekf_phi_t phi;
ekf_scalar_t qd[ERR_DIM];

ekf_init_baseline(&ekf);
/* every IMU sample: */
ekf_predict(&ekf, acc_m, gyr_m, dt, &noise, &phi, qd);
thornton_time_update(&ekf, &phi, qd);   /* covariance update, not in this repo */
```

```python
import es_ekf_predict as ek

ekf = ek.EsEkf()
noise = ek.ImuNoise()
phi, qd = ek.ekf_predict(ekf, acc_m, gyr_m, dt, noise)
```

Φₖ is passed as `ekf_phi_t`: 28 scalars (`dt`, `A[9]`, `B[9]`, `W[9]`) instead of 225. All other entries are constant:

|     | δp | δv | δθ | δbₐ | δb_g |
| --- | --- | --- | --- | --- | --- |
| δp  | I | I·dt | 0 | 0 | 0 |
| δv  | 0 | I | A | B | 0 |
| δθ  | 0 | 0 | W | 0 | −I·dt |
| δbₐ | 0 | 0 | 0 | I | 0 |
| δb_g | 0 | 0 | 0 | 0 | I |

with A = −R[a]ₓ·dt, B = −R·dt and W = I − [ω]ₓ·dt.

## Configuration

| Setting | C | Python | Default |
| --- | --- | --- | --- |
| Quaternion increment order | `-DEKF_QUAT_EXP_ORDER=2` | `quat_order=2` | 1 (ICD) |
| Initial covariance P₀ | `EKF_P0_*` in `ekf_predict.h` | `P0_*` in `es_ekf_predict.py` | 1, 0.5, 0.05, 0.01, 0.0001 |
| Noise densities | `ekf_noise_t` | `ImuNoise` | placeholder values |

## Test results

| Test | Result |
| --- | --- |
| T1 Hamilton convention, R(q) = R_bⁿ | max error 1.6e-15 |
| T2 analytic Φₖ vs numerical Jacobian | error 2.1e-4 (200 Hz) to 3.2e-6 (1600 Hz), ratio 4.00 per halving of dt |
| T3 sparse Φₖ vs dense | max error 4.4e-16, 45 of 225 entries non-zero |
| T4 packed P' vs Φ P Φᵀ + Q_d | relative error 2.2e-16 |
| T5 `udu_to_packed` vs U D Uᵀ | max error 8.9e-16 |
| T6 static, 60 s at 200 Hz | position drift 0 m (limit 1 mm), P stays positive definite |
| T7 attitude, 10 s constant rotation | order-1: 0.032° at 3 rad/s, 200 Hz |
| T8 cost of the P propagation | 1170 vs 6750 MAC (−82.7%), memory 120 vs 225 (−46.7%) |
| T9 C float32 vs Python float64 | max relative error 1.2e-7 |

## Open points

1. The noise values Q are placeholders until they are tuned.
2. Q_d is diagonal only if the accelerometer noise is the same on all three axes.
3. Φₖ must be built from q̂ₖ₋₁, before the state is integrated.
4. Without GNSS, the position standard deviation passes 10 m after about 3 s, so a fixed-point implementation needs saturation.
