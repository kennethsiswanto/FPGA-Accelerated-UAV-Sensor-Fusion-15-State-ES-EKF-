"""
es_ekf_predict.py - Time update (prediction step) of the 15-state quaternion ES-EKF.

Pure Python (no numpy) with the same structure as ../c/ekf_predict.c, so it can
serve as the reference ("golden") model for the C and hardware versions.

Conventions (ICD): NED navigation frame, FRD body frame, g_n = [0, 0, +g],
Hamilton quaternion [qw, qx, qy, qz], R(q) rotates body -> NED.
Error state order: dp 0-2, dv 3-5, dtheta 6-8, dba 9-11, dbg 12-14.

Handoff to the covariance update (Thornton): Phi_k and qd[NOISE_DIM], both from the state before
integration. Thornton uses the Phi_k blocks as given and does not rebuild them.

Main functions:
    ekf_predict(ekf, acc_m, gyr_m, dt, noise) -> (status, phi, qd)
    cov_predict_packed(P, phi, qd)            -> P'  (reference for Thornton)
"""

G = 9.80665
NOM_DIM = 16
ERR_DIM = 15
NOISE_DIM = 12                               # accel, gyro, accel bias RW, gyro bias RW (x3 each)
U_UPPER_SIZE = ERR_DIM * (ERR_DIM + 1) // 2  # 120

# Status of a prediction step (same values as ekf_status_t in C)
PREDICT_OK, PREDICT_BAD_DT, PREDICT_BAD_QUAT = 0, 1, 2

# Accepted dt range [s] and the |q|^2 window of the Taylor normalization (same as the C macros)
DT_MIN = 1.0e-4
DT_MAX = 5.0e-2
QNORM2_MIN = 0.75
QNORM2_MAX = 1.25
DTHETA2_MAX = 1.0  # largest |w dt|^2 in one step [rad^2]

# Quaternion increment and W block order (EKF_QUAT_EXP_ORDER in C): 1 or 2
QUAT_ORDER = 2

# First index of each 3-element block in the error state
IDX_DP, IDX_DV, IDX_DTH, IDX_DBA, IDX_DBG = 0, 3, 6, 9, 12

PHI_MAX_NNZ = 7  # max non-zeros in one row of Phi_k

# Initial covariance P0 = diag(...), U0 = I
P0_POS = 1.0      # [m^2]
P0_VEL = 0.5      # [(m/s)^2]
P0_ATT = 0.05     # [rad^2]
P0_BACC = 0.01    # [(m/s^2)^2]
P0_BGYR = 0.0001  # [(rad/s)^2]


# --------------------------------------------------------------------------
# Memory addressing (same as the macros in ekf_types.h)
# --------------------------------------------------------------------------
def MAT3_IDX(r, c):
    """3x3 row-major."""
    return r * 3 + c


def MAT15_IDX(r, c):
    """15x15 row-major."""
    return r * ERR_DIM + c


def U_IDX(r, c):
    """Packed upper triangle (U and P), column-major. Requires r <= c."""
    return (c * (c + 1)) // 2 + r


def SYM_IDX(r, c):
    """Packed index of a symmetric P entry, any order of r and c."""
    return U_IDX(r, c) if r <= c else U_IDX(c, r)


# --------------------------------------------------------------------------
# Quaternion and 3D helpers
# --------------------------------------------------------------------------
def skew(u):
    """[u]x, 3x3 row-major."""
    return [0.0, -u[2], u[1],
            u[2], 0.0, -u[0],
            -u[1], u[0], 0.0]


def mat3_vec(M, v):
    return [M[0] * v[0] + M[1] * v[1] + M[2] * v[2],
            M[3] * v[0] + M[4] * v[1] + M[5] * v[2],
            M[6] * v[0] + M[7] * v[1] + M[8] * v[2]]


def mat3_mul(A, B):
    C = [0.0] * 9
    for r in range(3):
        for c in range(3):
            C[3 * r + c] = (A[3 * r + 0] * B[0 + c] +
                            A[3 * r + 1] * B[3 + c] +
                            A[3 * r + 2] * B[6 + c])
    return C


def quat_mul(p, q):
    """Hamilton product p (x) q, scalar first."""
    pw, px, py, pz = p
    qw, qx, qy, qz = q
    return [pw * qw - px * qx - py * qy - pz * qz,
            pw * qx + px * qw + py * qz - pz * qy,
            pw * qy - px * qz + py * qw + pz * qx,
            pw * qz + px * qy - py * qx + pz * qw]


def quat_to_rot(q):
    """Rotation matrix body -> NED, 3x3 row-major."""
    qw, qx, qy, qz = q
    return [1.0 - 2.0 * (qy * qy + qz * qz), 2.0 * (qx * qy - qw * qz), 2.0 * (qx * qz + qw * qy),
            2.0 * (qx * qy + qw * qz), 1.0 - 2.0 * (qx * qx + qz * qz), 2.0 * (qy * qz - qw * qx),
            2.0 * (qx * qz - qw * qy), 2.0 * (qy * qz + qw * qx), 1.0 - 2.0 * (qx * qx + qy * qy)]


def quat_normalize_taylor(q):
    """q * (3 - |q|^2) / 2: Taylor approximation of 1/sqrt(|q|^2) around 1 (no sqrt).

    Returns (status, q_out). If |q|^2 is outside [QNORM2_MIN, QNORM2_MAX] (or NaN) the status is
    PREDICT_BAD_QUAT and q_out is a copy of q, unchanged.
    """
    norm2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3]
    if not (QNORM2_MIN <= norm2 <= QNORM2_MAX):     # written so that NaN fails
        return PREDICT_BAD_QUAT, list(q)
    scale = 0.5 * (3.0 - norm2)
    return PREDICT_OK, [q[0] * scale, q[1] * scale, q[2] * scale, q[3] * scale]


def quat_delta(dtheta, order=None):
    """Small rotation dtheta [rad] as a quaternion, without sin/cos.

    order 1: [1, dtheta/2]
    order 2: [1 - |dtheta|^2/8, dtheta/2 * (1 - |dtheta|^2/24)]   (default QUAT_ORDER)
    """
    order = QUAT_ORDER if order is None else order
    if order == 1:
        return [1.0, 0.5 * dtheta[0], 0.5 * dtheta[1], 0.5 * dtheta[2]]
    angle2 = dtheta[0] * dtheta[0] + dtheta[1] * dtheta[1] + dtheta[2] * dtheta[2]
    w = 1.0 - angle2 / 8.0
    k = 0.5 * (1.0 - angle2 / 24.0)
    return [w, k * dtheta[0], k * dtheta[1], k * dtheta[2]]


# --------------------------------------------------------------------------
# Data structures (same as nominal_state_t, es_ekf_t, ekf_phi_t, ekf_noise_t)
# --------------------------------------------------------------------------
class NominalState:
    __slots__ = ("p", "v", "q", "ba", "bg")

    def __init__(self, p=None, v=None, q=None, ba=None, bg=None):
        self.p = list(p) if p is not None else [0.0, 0.0, 0.0]     # position NED [m]
        self.v = list(v) if v is not None else [0.0, 0.0, 0.0]     # velocity NED [m/s]
        self.q = list(q) if q is not None else [1.0, 0.0, 0.0, 0.0]  # attitude
        self.ba = list(ba) if ba is not None else [0.0, 0.0, 0.0]  # accel bias [m/s^2]
        self.bg = list(bg) if bg is not None else [0.0, 0.0, 0.0]  # gyro bias [rad/s]

    def copy(self):
        return NominalState(self.p, self.v, self.q, self.ba, self.bg)

    def to_list(self):
        """x_nom[16] in ICD order."""
        return self.p + self.v + self.q + self.ba + self.bg

    @staticmethod
    def from_list(x):
        return NominalState(x[0:3], x[3:6], x[6:10], x[10:13], x[13:16])


def baseline_D0():
    """Diagonal of P0 (with U0 = I)."""
    return [P0_POS] * 3 + [P0_VEL] * 3 + [P0_ATT] * 3 + [P0_BACC] * 3 + [P0_BGYR] * 3


class EsEkf:
    """Filter state: nominal state, error state dx, and P = U D U^T."""

    def __init__(self, x_nom=None, D0=None):
        self.x_nom = x_nom if x_nom is not None else NominalState()
        self.dx = [0.0] * ERR_DIM
        self.U = [0.0] * U_UPPER_SIZE
        for i in range(ERR_DIM):
            self.U[U_IDX(i, i)] = 1.0
        self.D = list(D0) if D0 is not None else baseline_D0()


class ImuNoise:
    """Continuous noise densities (Qc). Placeholder values until tuned."""

    def __init__(self, sigma_acc=0.05, sigma_gyr=0.005,
                 sigma_ba_rw=1.0e-3, sigma_bg_rw=1.0e-4):
        self.sigma_acc = sigma_acc      # accelerometer noise     [m/s^2/sqrt(Hz)]
        self.sigma_gyr = sigma_gyr      # gyroscope noise         [rad/s/sqrt(Hz)]
        self.sigma_ba_rw = sigma_ba_rw  # accel bias random walk  [m/s^3/sqrt(Hz)]
        self.sigma_bg_rw = sigma_bg_rw  # gyro bias random walk   [rad/s^2/sqrt(Hz)]


class Phi:
    """Sparse Phi_k: only 28 of the 225 entries change every tick.

             dp    dv    dth   dba   dbg
        dp  [ I    I*dt  0     0     0    ]
        dv  [ 0    I     A     B     0    ]   A = -R [a]x dt
        dth [ 0    0     W     0    -I*dt ]   B = -R dt
        dba [ 0    0     0     I     0    ]   W = I - [w]x dt (+ S^2/2 for order 2)
        dbg [ 0    0     0     0     I    ]

    R = R(q_{k-1}) is not part of Phi_k: it maps the accel noise to the velocity rows (matrix G).
    """
    __slots__ = ("dt", "A", "B", "W", "R")

    def __init__(self, dt, A, B, W, R):
        self.dt = dt
        self.A = A  # attitude error   -> velocity error
        self.B = B  # accel bias error -> velocity error
        self.W = W  # attitude error rotated by the body rate
        self.R = R  # R(q_{k-1}), body -> NED

    def to_list(self):
        return [self.dt] + self.A + self.B + self.W + self.R


# --------------------------------------------------------------------------
# Prediction steps
# --------------------------------------------------------------------------
def dt_valid(dt):
    """True if DT_MIN <= dt <= DT_MAX. NaN and Inf give False."""
    return DT_MIN <= dt <= DT_MAX


def _remove_bias(x, acc_m, gyr_m):
    """Step 2: subtract the estimated bias from the raw IMU reading."""
    acc = [acc_m[i] - x.ba[i] for i in range(3)]
    gyr = [gyr_m[i] - x.bg[i] for i in range(3)]
    return acc, gyr


def _integrate_nominal(x, R, acc, gyr, dt, quat_order=None):
    """Step 4: integrate the nominal state in place. R = R(q_{k-1}). Returns the status.

    All-or-nothing: the attitude is checked first; p, v and q change only if it passes."""
    # Rotate the attitude by gyr*dt, then re-normalize
    dtheta = [gyr[i] * dt for i in range(3)]
    if not dtheta[0] ** 2 + dtheta[1] ** 2 + dtheta[2] ** 2 <= DTHETA2_MAX:   # NaN fails
        return PREDICT_BAD_QUAT
    status, q_new = quat_normalize_taylor(quat_mul(x.q, quat_delta(dtheta, quat_order)))
    if status != PREDICT_OK:
        return status

    # Rotate to NED and compensate gravity
    R_acc = mat3_vec(R, acc)
    acc_ned = [R_acc[0], R_acc[1], R_acc[2] + G]

    # Position first: it uses the old velocity
    half_dt2 = 0.5 * dt * dt
    for i in range(3):
        x.p[i] = x.p[i] + x.v[i] * dt + acc_ned[i] * half_dt2
    for i in range(3):
        x.v[i] = x.v[i] + acc_ned[i] * dt
    x.q = q_new
    # Biases stay constant during prediction
    return PREDICT_OK


def ekf_build_qd(dt, noise):
    """Qd = sigma^2 * dt per noise source: [accel x3, gyro x3, accel bias RW x3, gyro bias RW x3].

    Thornton maps the accel noise through R, so this stays valid for non-isotropic noise too.
    """
    return ([noise.sigma_acc ** 2 * dt] * 3 + [noise.sigma_gyr ** 2 * dt] * 3 +
            [noise.sigma_ba_rw ** 2 * dt] * 3 + [noise.sigma_bg_rw ** 2 * dt] * 3)


def _build_phi_from(R, acc, gyr, dt, order=None):
    """Step 5: A = -R [a]x dt, B = -R dt, W = I - S (+ S^2/2 for order 2), S = [w dt]x."""
    order = QUAT_ORDER if order is None else order
    R_Sacc = mat3_mul(R, skew(acc))
    A = [-R_Sacc[i] * dt for i in range(9)]
    B = [-R[i] * dt for i in range(9)]
    S = skew([w * dt for w in gyr])
    W = [(1.0 if i in (0, 4, 8) else 0.0) - S[i] for i in range(9)]
    if order == 2:
        S2 = mat3_mul(S, S)
        W = [W[i] + 0.5 * S2[i] for i in range(9)]
    return Phi(dt, A, B, W, R)


def ekf_build_phi(x, acc_m, gyr_m, dt, order=None):
    """Phi_k from the state before integration (q_{k-1}, biases_{k-1}). No dt check."""
    acc, gyr = _remove_bias(x, acc_m, gyr_m)
    return _build_phi_from(quat_to_rot(x.q), acc, gyr, dt, order)


def ekf_predict_nominal(x, acc_m, gyr_m, dt, quat_order=None):
    """Integrate the nominal state in place (dt check and all-or-nothing rule as in ekf_predict).
    Returns the status."""
    if not dt_valid(dt):
        return PREDICT_BAD_DT
    acc, gyr = _remove_bias(x, acc_m, gyr_m)
    return _integrate_nominal(x, quat_to_rot(x.q), acc, gyr, dt, quat_order)


def ekf_predict(ekf, acc_m, gyr_m, dt, noise, quat_order=None, cov_update=None):
    """Full prediction step for one IMU sample. Returns (status, phi, qd).

    On PREDICT_OK: ekf.x_nom is updated in place and (phi, qd) are valid. ekf.dx stays 0.
    Otherwise nothing was modified and phi = qd = None.
    If cov_update is given (e.g. the Thornton update), it is called as cov_update(ekf, phi, qd)
    after a successful step.
    """
    if not dt_valid(dt):                                    # 1
        return PREDICT_BAD_DT, None, None
    x = ekf.x_nom
    acc, gyr = _remove_bias(x, acc_m, gyr_m)                # 2
    R = quat_to_rot(x.q)                                    # 3: R(q_{k-1}), used by 4 and 5
    status = _integrate_nominal(x, R, acc, gyr, dt, quat_order)   # 4: all-or-nothing
    if status != PREDICT_OK:
        return status, None, None
    phi = _build_phi_from(R, acc, gyr, dt, quat_order)      # 5: values before integration
    qd = ekf_build_qd(dt, noise)
    if cov_update is not None:
        cov_update(ekf, phi, qd)
    return PREDICT_OK, phi, qd


# --------------------------------------------------------------------------
# Sparse Phi_k helpers
# --------------------------------------------------------------------------
def phi_to_dense(phi):
    """Phi_k as a 15x15 row-major list (225 entries)."""
    F = [0.0] * (ERR_DIM * ERR_DIM)
    for i in range(ERR_DIM):
        F[MAT15_IDX(i, i)] = 1.0
    for k in range(3):
        F[MAT15_IDX(IDX_DP + k, IDX_DV + k)] = phi.dt
        F[MAT15_IDX(IDX_DTH + k, IDX_DBG + k)] = -phi.dt
        for c in range(3):
            F[MAT15_IDX(IDX_DV + k, IDX_DTH + c)] = phi.A[3 * k + c]
            F[MAT15_IDX(IDX_DV + k, IDX_DBA + c)] = phi.B[3 * k + c]
            F[MAT15_IDX(IDX_DTH + k, IDX_DTH + c)] = phi.W[3 * k + c]
    return F


def phi_mul_vec(phi, x, ops=None):
    """y = Phi x, skipping the zero blocks. ops counts MACs if given."""
    y = list(x)  # bias rows are identity
    for k in range(3):
        y[IDX_DP + k] = x[IDX_DP + k] + phi.dt * x[IDX_DV + k]
        y_vel = x[IDX_DV + k]
        y_att = -phi.dt * x[IDX_DBG + k]
        for c in range(3):
            y_vel += phi.A[3 * k + c] * x[IDX_DTH + c] + phi.B[3 * k + c] * x[IDX_DBA + c]
            y_att += phi.W[3 * k + c] * x[IDX_DTH + c]
        y[IDX_DV + k] = y_vel
        y[IDX_DTH + k] = y_att
    if ops is not None:
        ops["mac"] += 3 * (1 + 6 + 4)
    return y


def phi_row_nz(phi, i):
    """(column, value) pairs of the non-zeros in row i. dp = 2, dv = 7, dth = 4, bias = 1."""
    if i < IDX_DV:                      # position row: [I, I*dt]
        k = i - IDX_DP
        return [(i, 1.0), (IDX_DV + k, phi.dt)]
    if i < IDX_DTH:                     # velocity row: [I, A, B]
        k = i - IDX_DV
        nz = [(i, 1.0)]
        nz += [(IDX_DTH + c, phi.A[3 * k + c]) for c in range(3)]
        nz += [(IDX_DBA + c, phi.B[3 * k + c]) for c in range(3)]
        return nz
    if i < IDX_DBA:                     # attitude row: [W, -I*dt]
        k = i - IDX_DTH
        nz = [(IDX_DTH + c, phi.W[3 * k + c]) for c in range(3)]
        nz.append((IDX_DBG + k, -phi.dt))
        return nz
    return [(i, 1.0)]                   # bias rows: [I]


# --------------------------------------------------------------------------
# Reference covariance propagation
# --------------------------------------------------------------------------
def cov_predict_packed(P, phi, qd, ops=None):
    """P' = Phi P Phi^T + G diag(qd) G^T, P stored as the packed upper triangle (120 entries).

    Same inputs as Thornton (phi, qd). G maps accel noise through R, the other noises through I.
    For each row i: t = P * (row i of Phi)^T, then P'(i, j) = (Phi t)_j for j >= i.
    Uses Phi's sparsity and P's symmetry: 1170 MAC instead of 6750.
    """
    P_next = [0.0] * U_UPPER_SIZE
    for i in range(ERR_DIM):
        t = [0.0] * ERR_DIM
        for (k, val) in phi_row_nz(phi, i):
            for l in range(ERR_DIM):
                t[l] += val * P[SYM_IDX(k, l)]
            if ops is not None:
                ops["mac"] += ERR_DIM
        row = phi_mul_vec(phi, t, ops)
        for j in range(i, ERR_DIM):     # upper triangle only
            P_next[U_IDX(i, j)] = row[j]
    R = phi.R
    for i in range(3):                  # velocity block: R diag(qd) R^T
        for j in range(i, 3):
            P_next[U_IDX(IDX_DV + i, IDX_DV + j)] += sum(
                R[MAT3_IDX(i, k)] * qd[k] * R[MAT3_IDX(j, k)] for k in range(3))
        P_next[U_IDX(IDX_DTH + i, IDX_DTH + i)] += qd[3 + i]
        P_next[U_IDX(IDX_DBA + i, IDX_DBA + i)] += qd[6 + i]
        P_next[U_IDX(IDX_DBG + i, IDX_DBG + i)] += qd[9 + i]
    return P_next


def udu_to_packed(U, D):
    """P = U D U^T in packed form, to compare
    Thornton's output with cov_predict_packed."""
    P = [0.0] * U_UPPER_SIZE

    def u(r, c):
        return U[U_IDX(r, c)] if r <= c else 0.0

    for i in range(ERR_DIM):
        for j in range(i, ERR_DIM):
            total = 0.0
            for k in range(j, ERR_DIM):  # U is upper triangular: terms with k < j are 0
                total += u(i, k) * D[k] * u(j, k)
            P[U_IDX(i, j)] = total
    return P


def diag_to_packed(D):
    """Diagonal matrix in packed form."""
    P = [0.0] * U_UPPER_SIZE
    for i in range(ERR_DIM):
        P[U_IDX(i, i)] = D[i]
    return P
