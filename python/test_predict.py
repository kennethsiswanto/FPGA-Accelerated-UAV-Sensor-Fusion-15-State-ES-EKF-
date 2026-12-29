"""
test_predict.py - Verification of the prediction step (15 tests).

numpy is used ONLY here, as an independent reference. The modules under test
(es_ekf_predict.py, es_ekf_frame.py) stay pure Python.

T1-T9   core model (conventions, Phi_k, covariance propagation, static, attitude, cost, C vs Python)
T10-T15 audit fixes: dt validation, normalization guard and all-or-nothing, C self-test
        (aliasing, guards, handoff, frames), order-1 vs order-2, handoff contract, ENU -> NED

Run from the python/ folder (build ../c first so that T9 and T12 can run):
    python test_predict.py
"""
import math
import os
import random
import subprocess
import sys

import numpy as np

import es_ekf_frame as fr
import es_ekf_predict as ek

HERE = os.path.dirname(os.path.abspath(__file__))
C_DIR = os.path.join(HERE, "..", "c")
RESULTS = []

NAN = float("nan")
INF = float("inf")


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


def np_skew(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]], dtype=float)


def np_rot_exp(S):
    """Exact exp(S) for a skew matrix S (Rodrigues)."""
    v = np.array([S[2, 1], S[0, 2], S[1, 0]])
    a = np.linalg.norm(v)
    if a < 1e-15:
        return np.eye(3) + S
    K = S / a
    return np.eye(3) + math.sin(a) * K + (1 - math.cos(a)) * (K @ K)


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


def np_noise_cov(R, qd):
    """G diag(qd) G^T for the 12-entry noise layout (accel through R, the others through I)."""
    G = np.zeros((15, 12))
    G[3:6, 0:3] = np.array(R).reshape(3, 3)
    G[6:9, 3:6] = np.eye(3)
    G[9:12, 6:9] = np.eye(3)
    G[12:15, 9:12] = np.eye(3)
    return G @ np.diag(qd) @ G.T


def predict_nominal(x0, acc, gyr, dt, order=None):
    """Copy of x0 after one nominal step (asserts the step was accepted)."""
    x = x0.copy()
    status = ek.ekf_predict_nominal(x, acc, gyr, dt, quat_order=order)
    assert status == ek.PREDICT_OK, status
    return x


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
def numerical_phi(x0, acc, gyr, dt, order, eps=1e-6):
    """Central-difference Jacobian: perturb the state, propagate, measure the error."""
    x_ref = predict_nominal(x0, acc, gyr, dt, order)

    def error_after(dx):
        xt = x0.copy()
        xt.p = [x0.p[i] + dx[0 + i] for i in range(3)]
        xt.v = [x0.v[i] + dx[3 + i] for i in range(3)]
        xt.q = list(np_quat_mul(np.array(x0.q), np_quat_exp(np.array(dx[6:9]))))
        xt.ba = [x0.ba[i] + dx[9 + i] for i in range(3)]
        xt.bg = [x0.bg[i] + dx[12 + i] for i in range(3)]
        xt = predict_nominal(xt, acc, gyr, dt, order)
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
    summary = []
    ok = True
    for order in (1, 2):
        worst_by_dt = {dt: 0.0 for dt in dts}
        for _ in range(20):
            x0 = random_state(rng)
            acc, gyr = random_imu(rng)
            for dt in dts:
                Phi = np.array(ek.phi_to_dense(ek.ekf_build_phi(x0, acc, gyr, dt, order))).reshape(15, 15)
                J = numerical_phi(x0, acc, gyr, dt, order)
                worst_by_dt[dt] = max(worst_by_dt[dt], np.abs(J - Phi).max())
        errs = [worst_by_dt[d] for d in dts]
        ratios = [errs[i] / errs[i + 1] for i in range(len(errs) - 1)]
        # A and B are first order in dt, so the error must be O(dt^2): ratio ~4 when dt halves.
        ok = ok and all(3.5 < r < 4.5 for r in ratios) and errs[0] < 1e-2
        summary.append(f"order-{order}: dt=1/200 {errs[0]:.2e}, 1/1600 {errs[-1]:.2e}, "
                       f"ratio {', '.join(f'{r:.2f}' for r in ratios)}")
    record("T2 analytic Phi vs numerical Jacobian (error must be O(dt^2))", ok, "; ".join(summary))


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


# ---------------------------------------------------------------------------
# T4. Packed covariance propagation vs dense numpy (same inputs as Thornton)
# ---------------------------------------------------------------------------
def test_cov_packed():
    rng = random.Random(11)
    noise = ek.ImuNoise()
    worst = 0.0
    for case in range(100):
        x0 = random_state(rng)
        acc, gyr = random_imu(rng)
        dt = 0.005
        phi = ek.ekf_build_phi(x0, acc, gyr, dt)
        if case % 2 == 0:
            qd = ek.ekf_build_qd(dt, noise)
        else:                                   # non-isotropic noise: Q_vel = R diag(qd) R^T is not diagonal
            qd = [rng.uniform(1e-6, 1e-3) for _ in range(12)]
        Pp, P = random_spd_packed(rng)
        F = np.array(ek.phi_to_dense(phi)).reshape(15, 15)
        ref = F @ P @ F.T + np_noise_cov(phi.R, qd)
        got = packed_to_np(ek.cov_predict_packed(Pp, phi, qd))
        worst = max(worst, (np.abs(got - ref) / (np.abs(ref).max())).max())
    record("T4 packed P' == Phi P Phi^T + G Qd G^T (dense numpy), isotropic and per-axis noise",
           worst < 1e-13, f"max relative error {worst:.1e} over 100 random cases")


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
    P = ek.udu_to_packed(ekf.U, ekf.D)
    acc = [0.0, 0.0, -ek.G]
    gyr = [0.0, 0.0, 0.0]
    rejected = 0
    for _ in range(12000):  # 60 s at 200 Hz
        status, phi, qd = ek.ekf_predict(ekf, acc, gyr, 0.005, noise)
        if status != ek.PREDICT_OK:
            rejected += 1
            continue
        P = ek.cov_predict_packed(P, phi, qd)
    drift = max(abs(c) for c in ekf.x_nom.p)
    eig_min = float(np.linalg.eigvalsh(packed_to_np(P)).min())
    ok = drift <= 1e-3 and eig_min > 0 and rejected == 0
    record("T6 static 60 s at 200 Hz (prediction only)", ok,
           f"max position drift {drift:.2e} m; min eigenvalue of P {eig_min:.2e} (> 0); rejected steps {rejected}")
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
        assert ek.ekf_predict_nominal(x, [0.0, 0.0, -ek.G], list(w), dt, quat_order=order) == ek.PREDICT_OK
    q_true = np_quat_exp(w * steps * dt)
    err = np_quat_log(np_quat_mul(np_quat_conj(q_true), np.array(x.q)))
    return math.degrees(np.linalg.norm(err)), abs(sum(c * c for c in x.q) - 1.0)


def test_attitude_accuracy():
    rows = []
    for rate in (1.0, 3.0, 10.0):
        for hz in (100, 200, 500, 1000):
            e1, n1 = attitude_error(rate, hz, order=1)
            e2, n2 = attitude_error(rate, hz, order=2)
            rows.append((rate, hz, e1, e2, n1, n2))
    norm1 = max(r[4] for r in rows)
    norm2 = max(r[5] for r in rows)
    # After a normalization step the residual is |q|^2 - 1 ~ -(3/4) eps^2 with eps = |dq|^2 - 1.
    # Order-2: eps ~ theta^4/192 (negligible). Order-1: eps = theta^2/4, worst case 10 rad/s at 100 Hz:
    # theta = 0.1 -> 4.7e-6.
    bound1 = 0.75 * (0.1 ** 2 / 4) ** 2 * 1.05
    e_typ = [r for r in rows if r[0] == 3.0 and r[1] == 200][0][2]
    record("T7 attitude accuracy, 10 s constant rotation", norm2 < 1e-6 and norm1 < bound1,
           f"order-1 at 3 rad/s, 200 Hz: {e_typ:.4f} deg; max | |q|^2 - 1 |: order-2 {norm2:.1e}, "
           f"order-1 {norm1:.1e} (theory {bound1 / 1.05:.1e} at 10 rad/s, 100 Hz)")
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
    ek.cov_predict_packed(Pp, phi, qd, ops=ops)
    dense = 2 * 15 ** 3
    record("T8 MAC count of the P propagation", ops["mac"] < dense,
           f"sparse + symmetric {ops['mac']} MAC vs dense {dense} MAC "
           f"(saves {100 * (1 - ops['mac'] / dense):.1f}%); P memory 120 vs 225 "
           f"(saves {100 * (1 - 120 / 225):.1f}%)")


# ---------------------------------------------------------------------------
# T9. C (float32) vs Python (float64)
# ---------------------------------------------------------------------------
def find_c_binary():
    """Path of the built C test binary, or None if it is missing or older than the C sources.
    Looks in ../c (stand-alone module) and in ../build/bin (team repository layout)."""
    root = os.path.join(HERE, "..")
    layouts = [
        (C_DIR, ("test_predict", "test_predict.exe"),
         ("c/ekf_predict.c", "c/ekf_predict.h", "c/ekf_frame.h", "c/test_predict_main.c")),
        (os.path.join(root, "build", "bin"), ("test_predict_main", "test_predict_main.exe"),
         ("src/predict/ekf_predict.c", "include/predict/ekf_predict.h", "include/predict/ekf_frame.h",
          "tests/unit/test_predict_main.c")),
    ]
    for folder, names, sources in layouts:
        for name in names:
            path = os.path.join(folder, name)
            if os.path.exists(path):
                newest = max(os.path.getmtime(os.path.join(root, f)) for f in sources)
                return path if os.path.getmtime(path) >= newest else None
    return None


def test_c_vs_python():
    exe = find_c_binary()
    if exe is None:
        record("T9 C vs Python", False, "C binary missing or older than the sources: rebuild it (make in ../c, see README)")
        return
    rng = random.Random(42)
    noise = ek.ImuNoise()
    to_f32 = lambda values: [float(np.float32(v)) for v in values]  # same inputs on both sides
    cases = []
    in_path = os.path.join(os.path.dirname(exe), "cases_in.csv")
    out_path = os.path.join(os.path.dirname(exe), "cases_out.csv")
    with open(in_path, "w") as f:
        for n in range(340):
            x0 = ek.NominalState.from_list(to_f32(random_state(rng).to_list()))
            acc, gyr = random_imu(rng)
            if n >= 300:
                # 40 rejected steps: bad dt (zero, negative, tiny, large) and a rotation spike
                kind = n % 5
                dt = [0.0, -0.005, 1e-9, 0.5][kind] if kind < 4 else 0.005
                if kind == 4:
                    gyr = [1000.0, 0.0, 0.0]
            else:
                dt = rng.choice([0.001, 0.002, 0.005, 0.01])
            acc, gyr, dt = to_f32(acc), to_f32(gyr), float(np.float32(dt))
            Pp, _ = random_spd_packed(rng)
            Pp = to_f32(Pp)
            cases.append((x0, acc, gyr, dt, Pp))
            f.write(",".join(f"{v:.9g}" for v in x0.to_list() + acc + gyr + [dt] + Pp) + "\n")
    subprocess.run([exe, "cases", in_path, out_path], check=True, capture_output=True)
    with open(out_path) as f:
        c_rows = [[float(v) for v in line.split(",")] for line in f if line.strip()]

    worst = {"x_nom": 0.0, "phi": 0.0, "qd": 0.0, "P": 0.0}
    status_ok = True
    n_rejected = 0
    n_phi = 37
    for (x0, acc, gyr, dt, Pp), c_row in zip(cases, c_rows):
        e = ek.EsEkf(x_nom=x0.copy())
        status, phi, qd = ek.ekf_predict(e, acc, gyr, dt, noise)
        status_ok = status_ok and (int(c_row[0]) == status)
        c_x = c_row[1:17]
        if status != ek.PREDICT_OK:
            n_rejected += 1
            # rejected: state unchanged on both sides, everything else zero in the C output
            worst["x_nom"] = max(worst["x_nom"], float(np.abs(np.array(x0.to_list()) - np.array(c_x)).max()))
            continue
        py = {"x_nom": e.x_nom.to_list(), "phi": phi.to_list(), "qd": qd,
              "P": ek.cov_predict_packed(Pp, phi, qd)}
        o = 17
        cs = {"x_nom": c_x, "phi": c_row[o:o + n_phi], "qd": c_row[o + n_phi:o + n_phi + ek.NOISE_DIM],
              "P": c_row[o + n_phi + ek.NOISE_DIM:]}
        for k in worst:
            a, b = np.array(py[k]), np.array(cs[k])
            scale = max(1.0, np.abs(a).max()) if k != "qd" else max(1e-12, np.abs(a).max())
            worst[k] = max(worst[k], (np.abs(a - b) / scale).max())
    ok = len(c_rows) == len(cases) and status_ok and all(v < 2e-6 for v in worst.values())
    record("T9 C (float32) vs Python (float64), 340 cases incl. 40 rejected steps", ok,
           f"status identical: {status_ok}; rejected {n_rejected}; max relative error "
           + ", ".join(f"{k} {v:.1e}" for k, v in worst.items()))
    for p in (in_path, out_path):
        os.remove(p)


# ---------------------------------------------------------------------------
# T10. dt validation (audit item 1)
# ---------------------------------------------------------------------------
def snapshot(ekf):
    return (list(ekf.x_nom.to_list()), list(ekf.U), list(ekf.D), list(ekf.dx))


def test_dt_validation():
    noise = ek.ImuNoise()
    acc, gyr = [0.3, -0.2, -9.7], [0.1, 0.2, -0.3]
    bad = [0.0, -0.005, NAN, INF, -INF, 1e-9, 0.06, 1.0]
    good = [1e-4, 0.005, 0.01, 0.05]

    def tilted():
        e = ek.EsEkf(x_nom=ek.NominalState(p=[10, -4, -30], v=[5, 1, -0.5], q=[0.8, 0.2, -0.4, 0.4],
                                           ba=[0.05, 0, 0], bg=[0, 0, -0.01]))
        return e

    rejected = all(ek.ekf_predict(tilted(), acc, gyr, dt, noise) == (ek.PREDICT_BAD_DT, None, None) for dt in bad)
    untouched = True
    for dt in bad:
        e = tilted()
        before = snapshot(e)
        ek.ekf_predict(e, acc, gyr, dt, noise)
        untouched = untouched and snapshot(e) == before
    accepted = all(ek.ekf_predict(tilted(), acc, gyr, dt, noise)[0] == ek.PREDICT_OK for dt in good)

    # What the guard prevents: dt = 0 or negative makes qd zero or negative (UDU^T loses positive definiteness)
    qd_bad = min(ek.ekf_build_qd(-0.005, noise))
    record("T10 dt <= 0, NaN, Inf, tiny and spike dt are rejected; filter state untouched",
           rejected and untouched and accepted and qd_bad < 0,
           f"rejected {len(bad)}/{len(bad)}, accepted {len(good)}/{len(good)}, state unchanged: {untouched}; "
           f"without the check dt=-0.005 would give qd = {qd_bad:.1e} (< 0)")


# ---------------------------------------------------------------------------
# T11. |q|^2 guard in the Taylor normalization and all-or-nothing step (audit item 3)
# ---------------------------------------------------------------------------
def test_quat_guard():
    noise = ek.ImuNoise()
    taylor_raw = lambda q: [c * 0.5 * (3.0 - sum(v * v for v in q)) for c in q]   # the unguarded formula
    cases = {"|q|^2 = 1.21": [1.1, 0, 0, 0], "|q|^2 = 1": [1.0, 0, 0, 0]}
    inside_ok = all(ek.quat_normalize_taylor(q)[0] == ek.PREDICT_OK for q in cases.values())
    out = {"0.25": [0.5, 0, 0, 0], "3 (scale 0)": [1.0, 1.0, 1.0, 0.0], "4 (scale < 0)": [2.0, 0, 0, 0],
           "NaN": [NAN, 0, 0, 0]}
    same = lambda a, b: all(x == y or (x != x and y != y) for x, y in zip(a, b))   # NaN-safe equality
    outside_ok = True
    for q in out.values():
        status, q_out = ek.quat_normalize_taylor(q)
        outside_ok = outside_ok and status == ek.PREDICT_BAD_QUAT and same(q_out, q)   # rejected, unchanged
    # What the unguarded formula does with these inputs
    collapsed = taylor_raw([1.0, 1.0, 1.0, 0.0])           # norm2 = 3: all zeros
    flipped = taylor_raw([2.0, 0.0, 0.0, 0.0])             # norm2 = 4: sign flipped, |q| = 1 -> 2
    # Rotation spike: 1000 rad/s must be rejected and leave p, v, q untouched
    e = ek.EsEkf(x_nom=ek.NominalState(p=[1, 2, 3], v=[4, 5, 6], q=[0.8, 0.2, -0.4, 0.4]))
    before = snapshot(e)
    r0 = ek.ekf_predict(e, [0.3, -0.2, -9.7], [700.0, 0.0, 0.0], 0.005, noise)   # 3.5 rad, |q|^2 near 1
    r1 = ek.ekf_predict(e, [0.3, -0.2, -9.7], [1000.0, 0.0, 0.0], 0.005, noise)
    r2 = ek.ekf_predict(e, [0.3, -0.2, -9.7], [0.0, NAN, 0.0], 0.005, noise)
    atomic = (r0[0] == ek.PREDICT_BAD_QUAT and r1[0] == ek.PREDICT_BAD_QUAT and r2[0] == ek.PREDICT_BAD_QUAT and snapshot(e) == before)
    record("T11 |q|^2 guard: bad quaternion and rotation spike are rejected, step is all-or-nothing",
           inside_ok and outside_ok and atomic and collapsed == [0.0] * 4 and flipped[0] < 0,
           f"inside window accepted: {inside_ok}; |q|^2 = 0.25 / 3 / 4 / NaN rejected and unchanged: {outside_ok}; "
           f"unguarded: |q|^2 = 3 -> {collapsed}, |q|^2 = 4 -> {flipped} (sign flipped); "
           f"700 and 1000 rad/s spikes and NaN gyro leave the state unchanged: {atomic}")


# ---------------------------------------------------------------------------
# T12. C self-test: aliasing of ekf_quat_mul, guards, handoff, frames (audit items 1, 3, 4, 6, 2)
# ---------------------------------------------------------------------------
def test_c_selftest():
    exe = find_c_binary()
    if exe is None:
        record("T12 C self-test", False, "C binary missing or older than the sources: rebuild it (make in ../c, see README)")
        return
    res = subprocess.run([exe, "selftest"], capture_output=True, text=True)
    lines = [ln for ln in res.stdout.splitlines() if ln.startswith(("PASS", "FAIL"))]
    failed = [ln for ln in lines if ln.startswith("FAIL")]
    record("T12 C self-test (dt, |q|^2 guard, quat_mul aliasing, handoff, frames)",
           res.returncode == 0 and len(lines) >= 18 and not failed,
           f"{len(lines) - len(failed)}/{len(lines)} checks passed" + ("" if not failed else "; " + "; ".join(failed)))


# ---------------------------------------------------------------------------
# T13. Order-1 vs order-2 (audit item 5): attitude, W block of Phi_k, covariance
# ---------------------------------------------------------------------------
def w_block(w, dt, order):
    S = np_skew(np.array(w) * dt)
    W = np.eye(3) - S
    return W + 0.5 * (S @ S) if order == 2 else W


def covariance_inflation(rate, hz, order, axis):
    """trace(P_theta) / trace(P0) after 1 s of W only. Exact rotation keeps it at 1."""
    W = w_block(rate * axis, 1.0 / hz, order)
    P = np.eye(3)
    for _ in range(hz):
        P = W @ P @ W.T
    return np.trace(P) / 3.0


def test_order_evaluation():
    axis = np.array([0.3, -0.5, 0.81]); axis /= np.linalg.norm(axis)
    rows, ok = [], True
    for rate in (1.0, 3.0, 6.0, 10.0):
        for hz in (100, 200, 1000):
            e1, _ = attitude_error(rate, hz, order=1)
            e2, _ = attitude_error(rate, hz, order=2)
            w = rate * axis
            exact = np_rot_exp(-np_skew(w / hz))
            we1 = np.abs(w_block(w, 1.0 / hz, 1) - exact).max()
            we2 = np.abs(w_block(w, 1.0 / hz, 2) - exact).max()
            c1 = covariance_inflation(rate, hz, 1, axis)
            c2 = covariance_inflation(rate, hz, 2, axis)
            rows.append((rate, hz, e1, e2, we1, we2, c1, c2))
            ok = ok and e2 < e1 and we2 < we1 and abs(c2 - 1.0) < abs(c1 - 1.0)
    pick = lambda r, h: [x for x in rows if x[0] == r and x[1] == h][0]
    r = pick(6.0, 100)
    ok = ok and r[2] > 0.5 and r[3] < 1e-3 and r[6] > 1.2 and abs(r[7] - 1.0) < 1e-3
    record("T13 order-2 vs order-1 (attitude, W block, covariance), 100-1000 Hz, 1-10 rad/s", ok,
           f"6 rad/s, 100 Hz: attitude error order-1 {r[2]:.3f} deg vs order-2 {r[3]:.1e} deg; "
           f"attitude covariance after 1 s x{r[6]:.3f} vs x{r[7]:.6f}")
    return rows


# ---------------------------------------------------------------------------
# T14. Handoff contract to Thornton (audit item 6)
# ---------------------------------------------------------------------------
def test_handoff():
    rng = random.Random(14)
    noise = ek.ImuNoise()
    worst, ok_len, moved = 0.0, True, True
    for _ in range(100):
        x0 = random_state(rng)
        acc, gyr = random_imu(rng)
        dt = rng.choice([0.005, 0.01])
        e = ek.EsEkf(x_nom=x0.copy())
        status, phi, qd = ek.ekf_predict(e, acc, gyr, dt, noise)
        ok_len = ok_len and status == ek.PREDICT_OK and len(qd) == 12
        R_before, R_after = np.array(ek.quat_to_rot(x0.q)), np.array(ek.quat_to_rot(e.x_nom.q))
        ref = np.array(ek.ekf_build_phi(x0, acc, gyr, dt).to_list())
        worst = max(worst, np.abs(np.array(phi.R) - R_before).max(), np.abs(np.array(phi.to_list()) - ref).max())
        moved = moved and np.abs(R_after - R_before).max() > 1e-6      # so the check can tell them apart
    expected = [s ** 2 * 0.01 for s in (noise.sigma_acc, noise.sigma_gyr, noise.sigma_ba_rw, noise.sigma_bg_rw)
                for _ in range(3)]
    layout = ek.ekf_build_qd(0.01, noise) == expected
    record("T14 handoff: Phi_k and R from the state BEFORE integration, qd has 12 entries",
           worst == 0.0 and ok_len and moved and layout,
           f"mismatch {worst:.1e}; qd = [accel x3, gyro x3, accel bias RW x3, gyro bias RW x3]")


# ---------------------------------------------------------------------------
# T15. ENU -> NED conversion keeps the frame right-handed (audit item 2)
# ---------------------------------------------------------------------------
def test_frame_conversion():
    rng = random.Random(15)
    Cw = np.array(fr.C_ENU_TO_NED).reshape(3, 3)
    Cb = np.array(fr.C_FLU_TO_FRD).reshape(3, 3)
    old = np.diag([1.0, 1.0, -1.0])                 # "flip Z only": the reported bug
    det_new, det_old = np.linalg.det(Cw), np.linalg.det(old)
    worst = 0.0
    for _ in range(200):
        v = [rng.gauss(0, 1) for _ in range(3)]
        worst = max(worst, np.abs(np.array(fr.enu_to_ned(v)) - Cw @ v).max(),
                    np.abs(np.array(fr.flu_to_frd(v)) - Cb @ v).max())
        # A rotation expressed in ENU/FLU and in NED/FRD must rotate the same physical vector
        q = np.array([rng.gauss(0, 1) for _ in range(4)]); q /= np.linalg.norm(q)
        R_enu = np.array(ek.quat_to_rot(list(q))).reshape(3, 3)       # body FLU -> world ENU
        R_ned = Cw @ R_enu @ Cb.T                                      # body FRD -> world NED
        b = np.array(v)
        worst = max(worst, np.abs(R_ned @ (Cb @ b) - Cw @ (R_enu @ b)).max(),
                    np.abs(R_ned.T @ R_ned - np.eye(3)).max(), abs(np.linalg.det(R_ned) - 1.0))
    # NED -> ENU is the inverse
    worst = max(worst, max(abs(a - b) for a, b in zip(fr.enu_to_ned(fr.enu_to_ned([1.0, 2.0, 3.0])), [1.0, 2.0, 3.0])))
    # Yaw: body forward axis (FLU x) at heading psi counter-clockwise from East
    yaw_err = 0.0
    for k in range(-179, 180, 7):
        psi = math.radians(k)
        Rz = np.array([[math.cos(psi), -math.sin(psi), 0], [math.sin(psi), math.cos(psi), 0], [0, 0, 1]])
        R_ned = Cw @ Rz @ Cb.T
        yaw_ned = math.atan2(R_ned[1, 0], R_ned[0, 0])               # heading from North, clockwise
        d = (yaw_ned - fr.yaw_enu_to_ned(psi) + math.pi) % (2 * math.pi) - math.pi
        yaw_err = max(yaw_err, abs(d))
    # Rate: wz about Up (CCW) becomes wz about Down with the opposite sign
    w_ned = fr.enu_to_ned([0.0, 0.0, 0.5])
    # What the reported bug gives: a left-handed frame, so a CCW turn is not seen as a turn of the right sign
    old_yaw_bug = old @ np.array([0.0, 0.0, 0.5])
    ok = (abs(det_new - 1.0) < 1e-12 and abs(det_old + 1.0) < 1e-12 and worst < 1e-12 and yaw_err < 1e-12
          and w_ned == [0.0, 0.0, -0.5] and old_yaw_bug[2] == -0.5 and fr.enu_to_ned([1, 0, 0]) == [0, 1, 0])
    record("T15 ENU -> NED is a rotation (det +1); flipping only Z is left-handed (det -1)",
           ok, f"det(swap x,y + flip z) = {det_new:+.0f}, det(flip z only) = {det_old:+.0f}; "
               f"max error {worst:.1e}; yaw_ned = pi/2 - yaw_enu error {yaw_err:.1e}; wz -> {w_ned[2]:+.1f}")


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
    test_dt_validation()
    test_quat_guard()
    test_c_selftest()
    order_rows = test_order_evaluation()
    test_handoff()
    test_frame_conversion()

    print("\nAttitude error after 10 s of constant rotation [deg]:")
    print(f"{'rate [rad/s]':>12} {'IMU [Hz]':>9} {'order-1':>10} {'order-2':>10}")
    for rate, hz, e1, e2, _, _ in att_rows:
        print(f"{rate:>12.1f} {hz:>9d} {e1:>10.5f} {e2:>10.2e}")
    print("\nOrder-1 vs order-2 at the pipeline rate and above "
          "(W error = max element vs exact exp; covariance = trace(P_theta) after 1 s, exact = 1):")
    print(f"{'rate':>6} {'Hz':>5} {'att o1 [deg]':>13} {'att o2 [deg]':>13} {'W err o1':>10} {'W err o2':>10} "
          f"{'cov o1':>8} {'cov o2':>10}")
    for rate, hz, e1, e2, we1, we2, c1, c2 in order_rows:
        print(f"{rate:>6.0f} {hz:>5d} {e1:>13.4f} {e2:>13.2e} {we1:>10.2e} {we2:>10.2e} {c1:>8.4f} {c2:>10.6f}")
    print("\nDiagonal of P after 60 s of prediction without correction:")
    print("  ", ", ".join(f"{v:.3g}" for v in np.diag(P_static)[[0, 3, 6, 9, 12]]),
          "(dp_x, dv_x, dth_x, dba_x, dbg_x)")
    failed = [r for r in RESULTS if not r[1]]
    print(f"\n{len(RESULTS) - len(failed)}/{len(RESULTS)} tests passed")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
