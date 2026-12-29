/* ekf_predict.c - Time update of the 15-state quaternion ES-EKF.
 * Interface: ekf_predict.h. Derivation of Phi_k and Qd: ../docs/derivasi_jacobian.md */
#include "ekf_predict.h"

/* First index of each 3-element block in the error state. */
#define IDX_DP  IDX_DP_X   /* position error  */
#define IDX_DV  IDX_DV_X   /* velocity error  */
#define IDX_DTH IDX_DTH_X  /* attitude error  */
#define IDX_DBA IDX_DBA_X  /* accel bias error */
#define IDX_DBG IDX_DBG_X  /* gyro bias error  */

#define ZERO  ((ekf_scalar_t)0.0f)
#define HALF  ((ekf_scalar_t)0.5f)
#define ONE   ((ekf_scalar_t)1.0f)
#define TWO   ((ekf_scalar_t)2.0f)
#define THREE ((ekf_scalar_t)3.0f)

/* Index of P(r, c) in the packed upper triangle, for any order of r and c. */
static int sym_idx(int r, int c)
{
    return (r <= c) ? U_IDX(r, c) : U_IDX(c, r);
}

/* Quaternion and 3D helpers                                                  */

void ekf_skew(const ekf_scalar_t u[3], ekf_scalar_t S[9])
{
    S[0] = ZERO;   S[1] = -u[2];  S[2] = u[1];
    S[3] = u[2];   S[4] = ZERO;   S[5] = -u[0];
    S[6] = -u[1];  S[7] = u[0];   S[8] = ZERO;
}

/* Hamilton product, scalar first: r = p (x) q. Computed into a local copy first,
 * so calls such as ekf_quat_mul(q, dq, q) are safe. */
void ekf_quat_mul(const ekf_scalar_t p[4], const ekf_scalar_t q[4], ekf_scalar_t r[4])
{
    const ekf_scalar_t r0 = p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3];
    const ekf_scalar_t r1 = p[0] * q[1] + p[1] * q[0] + p[2] * q[3] - p[3] * q[2];
    const ekf_scalar_t r2 = p[0] * q[2] - p[1] * q[3] + p[2] * q[0] + p[3] * q[1];
    const ekf_scalar_t r3 = p[0] * q[3] + p[1] * q[2] - p[2] * q[1] + p[3] * q[0];
    r[0] = r0;
    r[1] = r1;
    r[2] = r2;
    r[3] = r3;
}

/* Rotation matrix body -> NED, row-major. */
void ekf_quat_to_rot(const ekf_scalar_t q[4], ekf_scalar_t R[9])
{
    const ekf_scalar_t w = q[0], x = q[1], y = q[2], z = q[3];
    R[0] = ONE - TWO * (y * y + z * z); R[1] = TWO * (x * y - w * z);       R[2] = TWO * (x * z + w * y);
    R[3] = TWO * (x * y + w * z);       R[4] = ONE - TWO * (x * x + z * z); R[5] = TWO * (y * z - w * x);
    R[6] = TWO * (x * z - w * y);       R[7] = TWO * (y * z + w * x);       R[8] = ONE - TWO * (x * x + y * y);
}

/* q <- q * (3 - |q|^2) / 2. Taylor approximation of 1/sqrt(|q|^2) around 1.
 * Valid only for |q|^2 in (0, 3); inside that range the scale is positive. The accepted window
 * is narrower (EKF_QNORM2_MIN..MAX) because the approximation is poor near its ends.
 * The test is written so that a NaN fails it. */
ekf_status_t ekf_quat_normalize_taylor(ekf_scalar_t q[4])
{
    const ekf_scalar_t norm2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
    ekf_scalar_t scale;
    int i;

    if (!((norm2 >= EKF_QNORM2_MIN) && (norm2 <= EKF_QNORM2_MAX))) {
        return EKF_PREDICT_BAD_QUAT;
    }
    scale = HALF * (THREE - norm2);
    for (i = 0; i < 4; i++) {
        q[i] *= scale;
    }
    return EKF_PREDICT_OK;
}

/* Small rotation dtheta [rad] as a quaternion, without sin/cos. */
static void quat_from_small_angle(const ekf_scalar_t dtheta[3], ekf_scalar_t dq[4])
{
#if EKF_QUAT_EXP_ORDER == 2
    const ekf_scalar_t angle2 = dtheta[0] * dtheta[0] + dtheta[1] * dtheta[1] + dtheta[2] * dtheta[2];
    const ekf_scalar_t k = HALF * (ONE - angle2 * ((ekf_scalar_t)(1.0f / 24.0f)));
    dq[0] = ONE - angle2 * ((ekf_scalar_t)0.125f);
    dq[1] = k * dtheta[0];
    dq[2] = k * dtheta[1];
    dq[3] = k * dtheta[2];
#else
    dq[0] = ONE;
    dq[1] = HALF * dtheta[0];
    dq[2] = HALF * dtheta[1];
    dq[3] = HALF * dtheta[2];
#endif
}

/* Initialization                                                             */

void ekf_init_baseline(es_ekf_t *ekf)
{
    static const ekf_scalar_t P0_DIAG[ERR_DIM] = {
        (ekf_scalar_t)EKF_P0_POS,  (ekf_scalar_t)EKF_P0_POS,  (ekf_scalar_t)EKF_P0_POS,
        (ekf_scalar_t)EKF_P0_VEL,  (ekf_scalar_t)EKF_P0_VEL,  (ekf_scalar_t)EKF_P0_VEL,
        (ekf_scalar_t)EKF_P0_ATT,  (ekf_scalar_t)EKF_P0_ATT,  (ekf_scalar_t)EKF_P0_ATT,
        (ekf_scalar_t)EKF_P0_BACC, (ekf_scalar_t)EKF_P0_BACC, (ekf_scalar_t)EKF_P0_BACC,
        (ekf_scalar_t)EKF_P0_BGYR, (ekf_scalar_t)EKF_P0_BGYR, (ekf_scalar_t)EKF_P0_BGYR
    };
    int i, r, c;

    /* Nominal state: origin, at rest, level, zero bias. */
    for (i = 0; i < 3; i++) {
        ekf->x_nom.p[i]  = ZERO;
        ekf->x_nom.v[i]  = ZERO;
        ekf->x_nom.ba[i] = ZERO;
        ekf->x_nom.bg[i] = ZERO;
    }
    ekf->x_nom.q[0] = ONE;
    ekf->x_nom.q[1] = ZERO;
    ekf->x_nom.q[2] = ZERO;
    ekf->x_nom.q[3] = ZERO;

    /* Error state 0; covariance P0 = U D U^T with U = I and D = P0_DIAG. */
    for (i = 0; i < ERR_DIM; i++) {
        ekf->dx[i] = ZERO;
        ekf->D[i]  = P0_DIAG[i];
    }
    for (c = 0; c < ERR_DIM; c++) {
        for (r = 0; r <= c; r++) {
            ekf->U[U_IDX(r, c)] = (r == c) ? ONE : ZERO;
        }
    }
}

/* Prediction steps                                                           */

/* Written so that NaN fails both comparisons: dt <= 0, NaN, Inf and spikes are rejected. */
int ekf_dt_valid(ekf_scalar_t dt)
{
    return (dt >= EKF_DT_MIN) && (dt <= EKF_DT_MAX);
}

/* Step 2: subtract the estimated bias from the raw IMU reading. */
static void remove_bias(const nominal_state_t *x, const ekf_scalar_t acc_m[3],
                        const ekf_scalar_t gyr_m[3], ekf_scalar_t acc[3], ekf_scalar_t gyr[3])
{
    int i;
    for (i = 0; i < 3; i++) {
        acc[i] = acc_m[i] - x->ba[i];
        gyr[i] = gyr_m[i] - x->bg[i];
    }
}

/* Step 5: A = -R [a]x dt,  B = -R dt,  W = I - S (+ S^2/2 for order 2),  S = [w dt]x.
 * S^2 = (w dt)(w dt)^T - |w dt|^2 I. R, acc and gyr are the values BEFORE integration. */
static void build_phi_from(const ekf_scalar_t R[9], const ekf_scalar_t acc[3],
                           const ekf_scalar_t gyr[3], ekf_scalar_t dt, ekf_phi_t *phi)
{
    ekf_scalar_t S_acc[9], S_w[9], wdt[3];
    int r, c, k;
#if EKF_QUAT_EXP_ORDER == 2
    ekf_scalar_t angle2;
#endif

    for (k = 0; k < 3; k++) {
        wdt[k] = gyr[k] * dt;
    }
#if EKF_QUAT_EXP_ORDER == 2
    angle2 = wdt[0] * wdt[0] + wdt[1] * wdt[1] + wdt[2] * wdt[2];
#endif
    ekf_skew(acc, S_acc);
    ekf_skew(wdt, S_w);
    phi->dt = dt;
    for (r = 0; r < 3; r++) {
        for (c = 0; c < 3; c++) {
            ekf_scalar_t R_Sacc = ZERO;   /* (R [a]x)(r, c) */
            ekf_scalar_t w_rc = ((r == c) ? ONE : ZERO) - S_w[3 * r + c];
            for (k = 0; k < 3; k++) {
                R_Sacc += R[3 * r + k] * S_acc[3 * k + c];
            }
#if EKF_QUAT_EXP_ORDER == 2
            w_rc += HALF * (wdt[r] * wdt[c] - ((r == c) ? angle2 : ZERO));
#endif
            phi->A[3 * r + c] = -R_Sacc * dt;
            phi->B[3 * r + c] = -R[3 * r + c] * dt;
            phi->W[3 * r + c] = w_rc;
            phi->R[3 * r + c] = R[3 * r + c];
        }
    }
}

/* Step 4a: position and velocity (constant acceleration over dt). */
static void integrate_position_velocity(nominal_state_t *x, const ekf_scalar_t R[9],
                                        const ekf_scalar_t acc[3], ekf_scalar_t dt)
{
    ekf_scalar_t acc_ned[3];
    const ekf_scalar_t half_dt2 = HALF * dt * dt;
    int i;

    /* Rotate to NED and compensate gravity. */
    for (i = 0; i < 3; i++) {
        acc_ned[i] = R[3 * i + 0] * acc[0] + R[3 * i + 1] * acc[1] + R[3 * i + 2] * acc[2];
    }
    acc_ned[2] += EKF_GRAVITY;

    /* Position first: it uses the old velocity. */
    for (i = 0; i < 3; i++) {
        x->p[i] += x->v[i] * dt + acc_ned[i] * half_dt2;
    }
    for (i = 0; i < 3; i++) {
        x->v[i] += acc_ned[i] * dt;
    }
}

/* Step 4b: rotate the attitude by gyr*dt, then re-normalize. x->q changes only on success:
 * a rotation spike, a NaN or a corrupted q is rejected. */
static ekf_status_t integrate_attitude(nominal_state_t *x, const ekf_scalar_t gyr[3], ekf_scalar_t dt)
{
    ekf_scalar_t dtheta[3], dq[4], q_new[4], angle2 = ZERO;
    ekf_status_t status;
    int i;

    for (i = 0; i < 3; i++) {
        dtheta[i] = gyr[i] * dt;
        angle2 += dtheta[i] * dtheta[i];
    }
    if (!(angle2 <= EKF_DTHETA2_MAX)) {   /* written so that NaN fails */
        return EKF_PREDICT_BAD_QUAT;
    }
    quat_from_small_angle(dtheta, dq);
    ekf_quat_mul(x->q, dq, q_new);
    status = ekf_quat_normalize_taylor(q_new);
    if (status == EKF_PREDICT_OK) {
        for (i = 0; i < 4; i++) {
            x->q[i] = q_new[i];
        }
    }
    return status;
}

/* Step 4: all-or-nothing. The attitude goes first because only it can be rejected; position and
 * velocity use R(q_{k-1}), so the order does not change the result. Biases stay constant. */
static ekf_status_t integrate_nominal(nominal_state_t *x, const ekf_scalar_t R[9],
                                      const ekf_scalar_t acc[3], const ekf_scalar_t gyr[3],
                                      ekf_scalar_t dt)
{
    const ekf_status_t status = integrate_attitude(x, gyr, dt);

    if (status == EKF_PREDICT_OK) {
        integrate_position_velocity(x, R, acc, dt);
    }
    return status;
}

/* qd = sigma^2 * dt per noise source (layout in ekf_predict.h).
 * Thornton maps the accel noise through R, so this stays valid for non-isotropic noise too. */
void ekf_build_qd(const ekf_noise_t *noise, ekf_scalar_t dt, ekf_scalar_t qd[NOISE_DIM])
{
    int k;
    for (k = 0; k < 3; k++) {
        qd[k]     = noise->sigma_acc * noise->sigma_acc * dt;
        qd[3 + k] = noise->sigma_gyr * noise->sigma_gyr * dt;
        qd[6 + k] = noise->sigma_ba_rw * noise->sigma_ba_rw * dt;
        qd[9 + k] = noise->sigma_bg_rw * noise->sigma_bg_rw * dt;
    }
}

void ekf_build_phi(const nominal_state_t *x, const ekf_scalar_t acc_m[3],
                   const ekf_scalar_t gyr_m[3], ekf_scalar_t dt, ekf_phi_t *phi)
{
    ekf_scalar_t acc[3], gyr[3], R[9];
    remove_bias(x, acc_m, gyr_m, acc, gyr);
    ekf_quat_to_rot(x->q, R);
    build_phi_from(R, acc, gyr, dt, phi);
}

ekf_status_t ekf_predict_nominal(nominal_state_t *x, const ekf_scalar_t acc_m[3],
                                 const ekf_scalar_t gyr_m[3], ekf_scalar_t dt)
{
    ekf_scalar_t acc[3], gyr[3], R[9];

    if (!ekf_dt_valid(dt)) {
        return EKF_PREDICT_BAD_DT;
    }
    remove_bias(x, acc_m, gyr_m, acc, gyr);
    ekf_quat_to_rot(x->q, R);
    return integrate_nominal(x, R, acc, gyr, dt);
}

ekf_status_t ekf_predict(es_ekf_t *ekf, const ekf_scalar_t acc_m[3], const ekf_scalar_t gyr_m[3],
                         ekf_scalar_t dt, const ekf_noise_t *noise,
                         ekf_phi_t *phi_out, ekf_scalar_t qd_out[NOISE_DIM])
{
    ekf_scalar_t acc[3], gyr[3], R[9];
    ekf_status_t status;

    if (!ekf_dt_valid(dt)) {                                 /* 1 */
        return EKF_PREDICT_BAD_DT;
    }
    remove_bias(&ekf->x_nom, acc_m, gyr_m, acc, gyr);        /* 2 */
    ekf_quat_to_rot(ekf->x_nom.q, R);                        /* 3: R(q_{k-1}), used by 4 and 5 */
    status = integrate_nominal(&ekf->x_nom, R, acc, gyr, dt);/* 4: all-or-nothing */
    if (status != EKF_PREDICT_OK) {
        return status;
    }
    build_phi_from(R, acc, gyr, dt, phi_out);                /* 5: pre-integration values */
    ekf_build_qd(noise, dt, qd_out);
    return EKF_PREDICT_OK;
}

/* Sparse Phi_k helpers                                                       */

void ekf_phi_to_dense(const ekf_phi_t *phi, ekf_scalar_t Phi[ERR_DIM * ERR_DIM])
{
    int i, k, c;
    for (i = 0; i < ERR_DIM * ERR_DIM; i++) {
        Phi[i] = ZERO;
    }
    for (i = 0; i < ERR_DIM; i++) {
        Phi[MAT15_IDX(i, i)] = ONE;
    }
    for (k = 0; k < 3; k++) {
        Phi[MAT15_IDX(IDX_DP + k, IDX_DV + k)]   = phi->dt;
        Phi[MAT15_IDX(IDX_DTH + k, IDX_DBG + k)] = -phi->dt;
        for (c = 0; c < 3; c++) {
            Phi[MAT15_IDX(IDX_DV + k, IDX_DTH + c)]  = phi->A[3 * k + c];
            Phi[MAT15_IDX(IDX_DV + k, IDX_DBA + c)]  = phi->B[3 * k + c];
            Phi[MAT15_IDX(IDX_DTH + k, IDX_DTH + c)] = phi->W[3 * k + c];
        }
    }
}

/* y = Phi x, skipping the zero blocks. */
void ekf_phi_mul_vec(const ekf_phi_t *phi, const ekf_scalar_t x[ERR_DIM], ekf_scalar_t y[ERR_DIM])
{
    int k, c;
    for (k = 0; k < 3; k++) {
        ekf_scalar_t y_vel = x[IDX_DV + k];
        ekf_scalar_t y_att = -phi->dt * x[IDX_DBG + k];
        for (c = 0; c < 3; c++) {
            y_vel += phi->A[3 * k + c] * x[IDX_DTH + c] + phi->B[3 * k + c] * x[IDX_DBA + c];
            y_att += phi->W[3 * k + c] * x[IDX_DTH + c];
        }
        y[IDX_DP + k]  = x[IDX_DP + k] + phi->dt * x[IDX_DV + k];
        y[IDX_DV + k]  = y_vel;
        y[IDX_DTH + k] = y_att;
        y[IDX_DBA + k] = x[IDX_DBA + k];
        y[IDX_DBG + k] = x[IDX_DBG + k];
    }
}

/* Non-zeros per row: dp = 2, dv = 7, dth = 4, biases = 1. */
int ekf_phi_row_nz(const ekf_phi_t *phi, int i, int cols[EKF_PHI_MAX_NNZ],
                   ekf_scalar_t vals[EKF_PHI_MAX_NNZ])
{
    int k, c, n = 0;
    if (i < IDX_DV) {                 /* position row: [I, I*dt] */
        k = i - IDX_DP;
        cols[n] = i;          vals[n] = ONE;     n++;
        cols[n] = IDX_DV + k; vals[n] = phi->dt; n++;
    } else if (i < IDX_DTH) {         /* velocity row: [I, A, B] */
        k = i - IDX_DV;
        cols[n] = i; vals[n] = ONE; n++;
        for (c = 0; c < 3; c++) {
            cols[n] = IDX_DTH + c; vals[n] = phi->A[3 * k + c]; n++;
        }
        for (c = 0; c < 3; c++) {
            cols[n] = IDX_DBA + c; vals[n] = phi->B[3 * k + c]; n++;
        }
    } else if (i < IDX_DBA) {         /* attitude row: [W, -I*dt] */
        k = i - IDX_DTH;
        for (c = 0; c < 3; c++) {
            cols[n] = IDX_DTH + c; vals[n] = phi->W[3 * k + c]; n++;
        }
        cols[n] = IDX_DBG + k; vals[n] = -phi->dt; n++;
    } else {                          /* bias rows: [I] */
        cols[n] = i; vals[n] = ONE; n++;
    }
    return n;
}

/* Reference covariance propagation                                           */

/* Phi P Phi^T: for each row i,  t = P * (row i of Phi)^T,  then P'(i, j) = (Phi t)_j for j >= i.
 * Uses Phi's sparsity and P's symmetry: 1170 MAC instead of 6750.
 * Then adds G diag(qd) G^T: the velocity block is R diag(qd[0..2]) R^T, the rest is diagonal. */
void ekf_cov_predict_packed(const ekf_scalar_t P_in[U_UPPER_SIZE], const ekf_phi_t *phi,
                            const ekf_scalar_t qd[NOISE_DIM], ekf_scalar_t P_out[U_UPPER_SIZE])
{
    int cols[EKF_PHI_MAX_NNZ];
    ekf_scalar_t vals[EKF_PHI_MAX_NNZ];
    ekf_scalar_t t[ERR_DIM], row[ERR_DIM];
    int i, j, n, l, k, nnz;

    for (i = 0; i < ERR_DIM; i++) {
        for (l = 0; l < ERR_DIM; l++) {
            t[l] = ZERO;
        }
        nnz = ekf_phi_row_nz(phi, i, cols, vals);
        for (n = 0; n < EKF_PHI_MAX_NNZ; n++) {   /* fixed loop bound */
            if (n < nnz) {
                for (l = 0; l < ERR_DIM; l++) {
                    t[l] += vals[n] * P_in[sym_idx(cols[n], l)];
                }
            }
        }
        ekf_phi_mul_vec(phi, t, row);
        for (j = 0; j < ERR_DIM; j++) {
            if (j >= i) {                          /* upper triangle only */
                P_out[U_IDX(i, j)] = row[j];
            }
        }
    }

    for (i = 0; i < 3; i++) {                      /* velocity block: R diag(qd) R^T */
        for (j = i; j < 3; j++) {
            ekf_scalar_t q_ij = ZERO;
            for (k = 0; k < 3; k++) {
                q_ij += phi->R[3 * i + k] * qd[k] * phi->R[3 * j + k];
            }
            P_out[U_IDX(IDX_DV + i, IDX_DV + j)] += q_ij;
        }
        P_out[U_IDX(IDX_DTH + i, IDX_DTH + i)] += qd[3 + i];
        P_out[U_IDX(IDX_DBA + i, IDX_DBA + i)] += qd[6 + i];
        P_out[U_IDX(IDX_DBG + i, IDX_DBG + i)] += qd[9 + i];
    }
}

void ekf_udu_to_packed(const ekf_scalar_t U[U_UPPER_SIZE], const ekf_scalar_t D[ERR_DIM],
                       ekf_scalar_t P[U_UPPER_SIZE])
{
    int i, j, k;
    for (j = 0; j < ERR_DIM; j++) {
        for (i = 0; i <= j; i++) {
            ekf_scalar_t sum = ZERO;
            for (k = j; k < ERR_DIM; k++) {   /* U is upper triangular: terms with k < j are 0 */
                const ekf_scalar_t u_ik = (i == k) ? ONE : U[U_IDX(i, k)];
                const ekf_scalar_t u_jk = (j == k) ? ONE : U[U_IDX(j, k)];
                sum += u_ik * D[k] * u_jk;
            }
            P[U_IDX(i, j)] = sum;
        }
    }
}
