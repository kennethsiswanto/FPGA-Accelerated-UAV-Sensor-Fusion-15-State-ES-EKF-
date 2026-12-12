"""
test_predict.py - Verification of the prediction step (9 tests).

numpy is used ONLY here, as an independent reference. The module under test
(es_ekf_predict.py) stays pure Python.

Run from the python/ folder (build ../c first so that test T9 can run):
    python test_predict.py
"""
import math
import os
import random
import subprocess
import sys

import numpy as np

import es_ekf_predict as ek

HERE = os.path.dirname(os.path.abspath(__file__))
C_DIR = os.path.join(HERE, "..", "c")
RESULTS = []


def record(name, passed, detail):
    RESULTS.append((name, passed, detail))
    print(f"[{'PASS' if passed else 'FAIL'}] {name}: {detail}")


# ---------------------------------------------------------------------------
# Independent numpy helpers
# ---------------------------------------------------------------------------
def np_quat_exp(theta):
    """Exact rotation vector -> quaternion."""
    a = np.linalg.norm(theta)
    if a < 1e-15:
        return np.array([1.0, *(0.5 * theta)])
    return np.array([math.cos(a / 2), *(math.sin(a / 2) * theta / a)])


def np_quat_mul(p, q):
    pw, pv = p[0], p[1:]
    qw, qv = q[0], q[1:]
    return np.array([pw * qw - pv @ qv, *(pw * qv + qw * pv + np.cross(pv, qv))])


def np_quat_conj(q):
    return np.array([q[0], -q[1], -q[2], -q[3]])


def np_quat_log(q):
    """Quaternion -> rotation vector."""
    q = q / np.linalg.norm(q)
    if q[0] < 0:
        q = -q
    v = q[1:]
    s = np.linalg.norm(v)
    if s < 1e-15:
        return 2.0 * v
    return 2.0 * math.atan2(s, q[0]) * v / s


def random_state(rng):
    q = np.array([rng.gauss(0, 1) for _ in range(4)])
    q /= np.linalg.norm(q)
    return ek.NominalState(
        p=[rng.uniform(-500, 500) for _ in range(3)],
        v=[rng.uniform(-15, 15) for _ in range(3)],
        q=list(q),
        ba=[rng.uniform(-0.3, 0.3) for _ in range(3)],
        bg=[rng.uniform(-0.02, 0.02) for _ in range(3)],
    )


def random_imu(rng):
    acc = [rng.uniform(-5, 5), rng.uniform(-5, 5), -ek.G + rng.uniform(-5, 5)]
    gyr = [rng.uniform(-3, 3) for _ in range(3)]
    return acc, gyr


def random_spd_packed(rng, n=ek.ERR_DIM):
    """Random symmetric positive-definite P, scaled like P0. Returns (packed, numpy)."""
    A = np.array([[rng.gauss(0, 1) for _ in range(n)] for _ in range(n)])
    P = A @ A.T + n * np.eye(n)
    scale = np.diag([1.0] * 3 + [0.5] * 3 + [0.05] * 3 + [0.01] * 3 + [1e-4] * 3)
    S = np.sqrt(scale)
    P = S @ P @ S / n
    packed = [0.0] * ek.U_UPPER_SIZE
    for c in range(n):
        for r in range(c + 1):
            packed[ek.U_IDX(r, c)] = P[r, c]
    return packed, P


def packed_to_np(Pp, n=ek.ERR_DIM):
    P = np.zeros((n, n))
    for c in range(n):
        for r in range(c + 1):
            P[r, c] = P[c, r] = Pp[ek.U_IDX(r, c)]
    return P


# ---------------------------------------------------------------------------
# T1. Quaternion convention and rotation matrix
# ---------------------------------------------------------------------------
def test_quaternion_conventions():
    rng = random.Random(1)
    worst = 0.0
    for _ in range(500):
        p = np.array([rng.gauss(0, 1) for _ in range(4)]); p /= np.linalg.norm(p)
        q = np.array([rng.gauss(0, 1) for _ in range(4)]); q /= np.linalg.norm(q)
        v = np.array([rng.gauss(0, 1) for _ in range(3)])
        Rp = np.array(ek.quat_to_rot(list(p))).reshape(3, 3)
        Rq = np.array(ek.quat_to_rot(list(q))).reshape(3, 3)
        Rpq = np.array(ek.quat_to_rot(ek.quat_mul(list(p), list(q)))).reshape(3, 3)
        rotated = np_quat_mul(np_quat_mul(q, np.array([0.0, *v])), np_quat_conj(q))[1:]
        worst = max(worst,
                    np.abs(Rq @ v - rotated).max(),        # R(q) rotates body -> NED
                    np.abs(Rpq - Rp @ Rq).max(),           # R(p q) = R(p) R(q)
                    np.abs(Rq.T @ Rq - np.eye(3)).max(),   # orthonormal
                    abs(np.linalg.det(Rq) - 1.0),
                    np.abs(np.array(ek.quat_mul(list(p), list(q))) - np_quat_mul(p, q)).max())
    record("T1 Hamilton quaternion & R(q) = R_b^n", worst < 1e-12,
           f"max error {worst:.2e} over 500 random samples")


# ---------------------------------------------------------------------------
# T2. Analytic Phi_k vs numerical Jacobian
# ---------------------------------------------------------------------------
def numerical_phi(x0, acc, gyr, dt, eps=1e-6):
    """Central-difference Jacobian: perturb the state, propagate, measure the error."""
    x_ref = ek.ekf_predict_nominal(x0.copy(), acc, gyr, dt)

    def error_after(dx):
        xt = x0.copy()
        xt.p = [x0.p[i] + dx[0 + i] for i in range(3)]
        xt.v = [x0.v[i] + dx[3 + i] for i in range(3)]
        xt.q = list(np_quat_mul(np.array(x0.q), np_quat_exp(np.array(dx[6:9]))))
        xt.ba = [x0.ba[i] + dx[9 + i] for i in range(3)]
        xt.bg = [x0.bg[i] + dx[12 + i] for i in range(3)]
        xt = ek.ekf_predict_nominal(xt, acc, gyr, dt)
        e = np.zeros(15)
        e[0:3] = np.array(xt.p) - np.array(x_ref.p)
        e[3:6] = np.array(xt.v) - np.array(x_ref.v)
        e[6:9] = np_quat_log(np_quat_mul(np_quat_conj(np.array(x_ref.q)), np.array(xt.q)))
        e[9:12] = np.array(xt.ba) - np.array(x_ref.ba)
        e[12:15] = np.array(xt.bg) - np.array(x_ref.bg)
        return e

    J = np.zeros((15, 15))
    for j in range(15):
        d = np.zeros(15); d[j] = eps
        J[:, j] = (error_after(d) - error_after(-d)) / (2 * eps)
    return J


def test_jacobian():
    rng = random.Random(7)
    dts = [1 / 200, 1 / 400, 1 / 800, 1 / 1600]
    worst_by_dt = {dt: 0.0 for dt in dts}
    for _ in range(20):
        x0 = random_state(rng)
        acc, gyr = random_imu(rng)
        for dt in dts:
            Phi = np.array(ek.phi_to_dense(ek.ekf_build_phi(x0, acc, gyr, dt))).reshape(15, 15)
            J = numerical_phi(x0, acc, gyr, dt)
            worst_by_dt[dt] = max(worst_by_dt[dt], np.abs(J - Phi).max())
    errs = [worst_by_dt[d] for d in dts]
    ratios = [errs[i] / errs[i + 1] for i in range(len(errs) - 1)]
    # Phi = I + F dt is first order, so the error must be O(dt^2): ratio ~4 when dt halves.
    ok = all(3.5 < r < 4.5 for r in ratios) and errs[0] < 1e-2
    detail = ", ".join(f"dt=1/{round(1/d)}: {e:.2e}" for d, e in zip(dts, errs))
    record("T2 analytic Phi vs numerical Jacobian (error must be O(dt^2))", ok,
           f"{detail}; ratio when dt halves = {', '.join(f'{r:.2f}' for r in ratios)}")
    return errs, ratios


# ---------------------------------------------------------------------------
# T3. Sparse Phi_k operations
# ---------------------------------------------------------------------------
def test_phi_sparse_ops():
    rng = random.Random(3)
    worst = 0.0
    for _ in range(200):
        x0 = random_state(rng)
        acc, gyr = random_imu(rng)
        phi = ek.ekf_build_phi(x0, acc, gyr, 0.005)
        F = np.array(ek.phi_to_dense(phi)).reshape(15, 15)
        v = [rng.gauss(0, 1) for _ in range(15)]
        worst = max(worst, np.abs(np.array(ek.phi_mul_vec(phi, v)) - F @ np.array(v)).max())
        for i in range(15):
            row = np.zeros(15)
            nz = ek.phi_row_nz(phi, i)
            assert len(nz) <= ek.PHI_MAX_NNZ
            for c, val in nz:
                row[c] = val
            worst = max(worst, np.abs(row - F[i]).max())
    nnz_total = sum(len(ek.phi_row_nz(phi, i)) for i in range(15))
    nnz_dense = int(np.count_nonzero(F))
    record("T3 sparse Phi (mul_vec, row_nz) == dense Phi", worst < 1e-12 and nnz_total == nnz_dense,
           f"max error {worst:.1e}; non-zeros in Phi = {nnz_total} of 225")
    return nnz_total


# ---------------------------------------------------------------------------
# T4. Packed covariance propagation vs dense numpy
# ---------------------------------------------------------------------------
def test_cov_packed():
    rng = random.Random(11)
    noise = ek.ImuNoise()
    worst = 0.0
    for _ in range(100):
        x0 = random_state(rng)
        acc, gyr = random_imu(rng)
        dt = 0.005
        phi = ek.ekf_build_phi(x0, acc, gyr, dt)
        qd = ek.ekf_build_qd(dt, noise)
        Pp, P = random_spd_packed(rng)
        F = np.array(ek.phi_to_dense(phi)).reshape(15, 15)
        ref = F @ P @ F.T + np.diag(qd)
        got = packed_to_np(ek.cov_predict_packed(Pp, phi, qd))
        worst = max(worst, (np.abs(got - ref) / (np.abs(ref).max())).max())
    record("T4 packed P' (sparse + symmetric) == Phi P Phi^T + Qd (dense numpy)", worst < 1e-13,
           f"max relative error {worst:.1e} over 100 random cases")


# ---------------------------------------------------------------------------
# T5. U D U^T -> packed P (test tool for the Thornton update)
# ---------------------------------------------------------------------------
def test_udu_to_packed():
    rng = random.Random(5)
    worst = 0.0
    for _ in range(50):
        U = [0.0] * ek.U_UPPER_SIZE
        U_np = np.eye(15)
        for c in range(15):
            for r in range(c + 1):
                val = 1.0 if r == c else rng.gauss(0, 0.3)
                U[ek.U_IDX(r, c)] = val
                U_np[r, c] = val
        D = [rng.uniform(1e-4, 2.0) for _ in range(15)]
        ref = U_np @ np.diag(D) @ U_np.T
        got = packed_to_np(ek.udu_to_packed(U, D))
        worst = max(worst, np.abs(got - ref).max())
    record("T5 udu_to_packed == U D U^T (tool for testing Thornton)", worst < 1e-12,
           f"max error {worst:.1e}")


# ---------------------------------------------------------------------------
# T6. Static test (ICD): 60 s at rest must not move the position
# ---------------------------------------------------------------------------
def test_static():
    ekf = ek.EsEkf()
    noise = ek.ImuNoise()
    P = ek.diag_to_packed(ekf.D)
    acc = [0.0, 0.0, -ek.G]
    gyr = [0.0, 0.0, 0.0]
    for _ in range(12000):  # 60 s at 200 Hz
        phi, qd = ek.ekf_predict(ekf, acc, gyr, 0.005, noise)
        P = ek.cov_predict_packed(P, phi, qd)
    drift = max(abs(c) for c in ekf.x_nom.p)
    eig_min = float(np.linalg.eigvalsh(packed_to_np(P)).min())
    ok = drift <= 1e-3 and eig_min > 0
    record("T6 static 60 s at 200 Hz (prediction only)", ok,
           f"max position drift {drift:.2e} m; min eigenvalue of P {eig_min:.2e} (> 0)")
    return packed_to_np(P)


# ---------------------------------------------------------------------------
# T7. Attitude accuracy: order-1 (ICD) vs order-2
# ---------------------------------------------------------------------------
def attitude_error(rate, hz, T=10.0, order=1):
    """Constant rotation for T seconds; returns (angle error [deg], | |q|^2 - 1 |)."""
    axis = np.array([0.3, -0.5, 0.81]); axis /= np.linalg.norm(axis)
    w = rate * axis
    dt = 1.0 / hz
    x = ek.NominalState()
    steps = int(round(T * hz))
    for _ in range(steps):
        ek.ekf_predict_nominal(x, [0.0, 0.0, -ek.G], list(w), dt, quat_order=order)
    q_true = np_quat_exp(w * steps * dt)
    err = np_quat_log(np_quat_mul(np_quat_conj(q_true), np.array(x.q)))
    return math.degrees(np.linalg.norm(err)), abs(sum(c * c for c in x.q) - 1.0)


def test_attitude_accuracy():
    rows = []
    for rate in (1.0, 3.0, 10.0):
        for hz in (200, 500, 1000):
            e1, n1 = attitude_error(rate, hz, order=1)
            e2, n2 = attitude_error(rate, hz, order=2)
            rows.append((rate, hz, e1, e2, max(n1, n2)))
    worst_norm = max(r[4] for r in rows)
    e_typ = [r for r in rows if r[0] == 3.0 and r[1] == 200][0][2]
    record("T7 attitude accuracy, 10 s constant rotation", worst_norm < 1e-6,
           f"order-1 at 3 rad/s, 200 Hz: {e_typ:.4f} deg; max | |q|^2 - 1 | {worst_norm:.1e}")
    return rows


# ---------------------------------------------------------------------------
# T8. Operation and memory count
# ---------------------------------------------------------------------------
def test_op_count():
    rng = random.Random(2)
    x0 = random_state(rng)
    acc, gyr = random_imu(rng)
    phi = ek.ekf_build_phi(x0, acc, gyr, 0.005)
    qd = ek.ekf_build_qd(0.005, ek.ImuNoise())
    Pp, _ = random_spd_packed(rng)
    ops = {"mac": 0}
    ek.cov_predict_packed(Pp, phi, qd, ops)
    dense = 2 * 15 ** 3
    record("T8 MAC count of the P propagation", ops["mac"] < dense,
           f"sparse + symmetric {ops['mac']} MAC vs dense {dense} MAC "
           f"(saves {100 * (1 - ops['mac'] / dense):.1f}%); P memory 120 vs 225 "
           f"(saves {100 * (1 - 120 / 225):.1f}%)")
    return ops["mac"], dense


# ---------------------------------------------------------------------------
# T9. C (float32) vs Python (float64)
# ---------------------------------------------------------------------------
def find_c_binary():
    for name in ("test_predict", "test_predict.exe"):
        path = os.path.join(C_DIR, name)
        if os.path.exists(path):
            return path
    return None


def test_c_vs_python():
    exe = find_c_binary()
    if exe is None:
        record("T9 C vs Python", False, "C binary not built (run make in ../c, see README)")
        return
    rng = random.Random(42)
    noise = ek.ImuNoise()
    to_f32 = lambda values: [float(np.float32(v)) for v in values]  # same inputs on both sides
    cases = []
    in_path = os.path.join(C_DIR, "cases_in.csv")
    out_path = os.path.join(C_DIR, "cases_out.csv")
    with open(in_path, "w") as f:
        for _ in range(300):
            x0 = ek.NominalState.from_list(to_f32(random_state(rng).to_list()))
            acc, gyr = random_imu(rng)
            acc, gyr = to_f32(acc), to_f32(gyr)
            dt = float(np.float32(rng.choice([0.001, 0.002, 0.005])))
            Pp, _ = random_spd_packed(rng)
            Pp = to_f32(Pp)
            cases.append((x0, acc, gyr, dt, Pp))
            f.write(",".join(f"{v:.9g}" for v in x0.to_list() + acc + gyr + [dt] + Pp) + "\n")
    subprocess.run([exe, "cases", in_path, out_path], check=True, capture_output=True)
    with open(out_path) as f:
        c_rows = [[float(v) for v in line.split(",")] for line in f if line.strip()]

    worst = {"x_nom": 0.0, "phi": 0.0, "qd": 0.0, "P": 0.0}
    for (x0, acc, gyr, dt, Pp), c_row in zip(cases, c_rows):
        e = ek.EsEkf(x_nom=x0.copy())
        phi, qd = ek.ekf_predict(e, acc, gyr, dt, noise)
        P_next = ek.cov_predict_packed(Pp, phi, qd)
        py = {"x_nom": e.x_nom.to_list(), "phi": phi.to_list(), "qd": qd, "P": P_next}
        cs = {"x_nom": c_row[0:16], "phi": c_row[16:44], "qd": c_row[44:59], "P": c_row[59:179]}
        for k in worst:
            a, b = np.array(py[k]), np.array(cs[k])
            scale = max(1.0, np.abs(a).max()) if k != "qd" else max(1e-12, np.abs(a).max())
            worst[k] = max(worst[k], (np.abs(a - b) / scale).max())
    ok = len(c_rows) == len(cases) and all(v < 2e-6 for v in worst.values())
    record("T9 C (float32) vs Python (float64), 300 random cases", ok,
           "max relative error " + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    for p in (in_path, out_path):
        os.remove(p)


def main():
    test_quaternion_conventions()
    test_jacobian()
    test_phi_sparse_ops()
    test_cov_packed()
    test_udu_to_packed()
    P_static = test_static()
    att_rows = test_attitude_accuracy()
    test_op_count()
    test_c_vs_python()

    print("\nAttitude error after 10 s of constant rotation [deg]:")
    print(f"{'rate [rad/s]':>12} {'IMU [Hz]':>9} {'order-1 (ICD)':>14} {'order-2':>10}")
    for rate, hz, e1, e2, _ in att_rows:
        print(f"{rate:>12.1f} {hz:>9d} {e1:>14.5f} {e2:>10.2e}")
    print("\nDiagonal of P after 60 s of prediction without correction:")
    print("  ", ", ".join(f"{v:.3g}" for v in np.diag(P_static)[[0, 3, 6, 9, 12]]),
          "(dp_x, dv_x, dth_x, dba_x, dbg_x)")
    failed = [r for r in RESULTS if not r[1]]
    print(f"\n{len(RESULTS) - len(failed)}/{len(RESULTS)} tests passed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
