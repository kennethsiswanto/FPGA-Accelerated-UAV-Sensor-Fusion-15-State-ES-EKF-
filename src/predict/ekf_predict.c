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

/* Hamilton product, scalar first: r = p (x) q. */
void ekf_quat_mul(const ekf_scalar_t p[4], const ekf_scalar_t q[4], ekf_scalar_t r[4])
{
    r[0] = p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3];
    r[1] = p[0] * q[1] + p[1] * q[0] + p[2] * q[3] - p[3] * q[2];
    r[2] = p[0] * q[2] - p[1] * q[3] + p[2] * q[0] + p[3] * q[1];
    r[3] = p[0] * q[3] + p[1] * q[2] - p[2] * q[1] + p[3] * q[0];
}

/* Rotation matrix body -> NED, row-major. */
void ekf_quat_to_rot(const ekf_scalar_t q[4], ekf_scalar_t R[9])
{
    const ekf_scalar_t w = q[0], x = q[1], y = q[2], z = q[3];
    R[0] = ONE - TWO * (y * y + z * z); R[1] = TWO * (x * y - w * z);       R[2] = TWO * (x * z + w * y);
    R[3] = TWO * (x * y + w * z);       R[4] = ONE - TWO * (x * x + z * z); R[5] = TWO * (y * z - w * x);
    R[6] = TWO * (x * z - w * y);       R[7] = TWO * (y * z + w * x);       R[8] = ONE - TWO * (x * x + y * y);
}

/* q <- q * (3 - |q|^2) / 2. Taylor approximation of 1/sqrt(|q|^2) around 1. */
void ekf_quat_normalize_taylor(ekf_scalar_t q[4])
{
    const ekf_scalar_t norm2 = q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3];
    const ekf_scalar_t scale = HALF * (THREE - norm2);
    int i;
    for (i = 0; i < 4; i++) {
        q[i] *= scale;
    }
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

/* Step 1: subtract the estimated bias from the raw IMU reading. */
static void remove_bias(const nominal_state_t *x, const ekf_scalar_t acc_m[3],
                        const ekf_scalar_t gyr_m[3], ekf_scalar_t acc[3], ekf_scalar_t gyr[3])
{
    int i;
    for (i = 0; i < 3; i++) {
        acc[i] = acc_m[i] - x->ba[i];
        gyr[i] = gyr_m[i] - x->bg[i];
    }
}

/* Step 3a: A = -R [acc]x dt,  B = -R dt,  W = I - [gyr]x dt. */
static void build_phi_from(const ekf_scalar_t R[9], const ekf_scalar_t acc[3],
                           const ekf_scalar_t gyr[3], ekf_scalar_t dt, ekf_phi_t *phi)
{
    ekf_scalar_t S_acc[9], S_gyr[9];
    int r, c, k;

    ekf_skew(acc, S_acc);
    ekf_skew(gyr, S_gyr);
    phi->dt = dt;
    for (r = 0; r < 3; r++) {
        for (c = 0; c < 3; c++) {
            ekf_scalar_t R_Sacc = ZERO;   /* (R [acc]x)(r, c) */
            for (k = 0; k < 3; k++) {
                R_Sacc += R[3 * r + k] * S_acc[3 * k + c];
            }
            phi->A[3 * r + c] = -R_Sacc * dt;
            phi->B[3 * r + c] = -R[3 * r + c] * dt;
            phi->W[3 * r + c] = ((r == c) ? ONE : ZERO) - S_gyr[3 * r + c] * dt;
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

/* Step 4b + 5: rotate the attitude by gyr*dt, then re-normalize. */
static void integrate_attitude(nominal_state_t *x, const ekf_scalar_t gyr[3], ekf_scalar_t dt)
{
    ekf_scalar_t dtheta[3], dq[4], q_new[4];
    int i;

    for (i = 0; i < 3; i++) {
        dtheta[i] = gyr[i] * dt;
    }
    quat_from_small_angle(dtheta, dq);
    ekf_quat_mul(x->q, dq, q_new);
    ekf_quat_normalize_taylor(q_new);
    for (i = 0; i < 4; i++) {
        x->q[i] = q_new[i];
    }
}

/* Step 4: biases stay constant during prediction. */
static void integrate_nominal(nominal_state_t *x, const ekf_scalar_t R[9], const ekf_scalar_t acc[3],
                              const ekf_scalar_t gyr[3], ekf_scalar_t dt)
{
    integrate_position_velocity(x, R, acc, dt);
    integrate_attitude(x, gyr, dt);
}

/* Step 3b: Qd = diag(sigma^2) * dt. Diagonal only if accel noise is equal on all axes. */
void ekf_build_qd(const ekf_noise_t *noise, ekf_scalar_t dt, ekf_scalar_t qd[ERR_DIM])
{
    const ekf_scalar_t var_vel  = noise->sigma_acc * noise->sigma_acc * dt;
    const ekf_scalar_t var_att  = noise->sigma_gyr * noise->sigma_gyr * dt;
    const ekf_scalar_t var_bacc = noise->sigma_ba_rw * noise->sigma_ba_rw * dt;
    const ekf_scalar_t var_bgyr = noise->sigma_bg_rw * noise->sigma_bg_rw * dt;
    int k;
    for (k = 0; k < 3; k++) {
        qd[IDX_DP + k]  = ZERO;
        qd[IDX_DV + k]  = var_vel;
        qd[IDX_DTH + k] = var_att;
        qd[IDX_DBA + k] = var_bacc;
        qd[IDX_DBG + k] = var_bgyr;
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

void ekf_predict_nominal(nominal_state_t *x, const ekf_scalar_t acc_m[3],
                         const ekf_scalar_t gyr_m[3], ekf_scalar_t dt)
{
    ekf_scalar_t acc[3], gyr[3], R[9];
    remove_bias(x, acc_m, gyr_m, acc, gyr);
    ekf_quat_to_rot(x->q, R);
    integrate_nominal(x, R, acc, gyr, dt);
}

void ekf_predict(es_ekf_t *ekf, const ekf_scalar_t acc_m[3], const ekf_scalar_t gyr_m[3],
                 ekf_scalar_t dt, const ekf_noise_t *noise,
                 ekf_phi_t *phi_out, ekf_scalar_t qd_out[ERR_DIM])
{
    ekf_scalar_t acc[3], gyr[3], R[9];

    remove_bias(&ekf->x_nom, acc_m, gyr_m, acc, gyr);     /* 1 */
    ekf_quat_to_rot(ekf->x_nom.q, R);                     /* 2: R(q_{k-1}), shared by 3 and 4 */
    build_phi_from(R, acc, gyr, dt, phi_out);             /* 3: before the state changes */
    ekf_build_qd(noise, dt, qd_out);
    integrate_nominal(&ekf->x_nom, R, acc, gyr, dt);      /* 4 + 5 */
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

/* For each row i:  t = P * (row i of Phi)^T,  then P'(i, j) = (Phi t)_j for j >= i.
 * Uses Phi's sparsity and P's symmetry: 1170 MAC instead of 6750. */
void ekf_cov_predict_packed(const ekf_scalar_t P_in[U_UPPER_SIZE], const ekf_phi_t *phi,
                            const ekf_scalar_t qd[ERR_DIM], ekf_scalar_t P_out[U_UPPER_SIZE])
{
    int cols[EKF_PHI_MAX_NNZ];
    ekf_scalar_t vals[EKF_PHI_MAX_NNZ];
    ekf_scalar_t t[ERR_DIM], row[ERR_DIM];
    int i, j, n, l, nnz;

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
        P_out[U_IDX(i, i)] += qd[i];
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
                sum += U[U_IDX(i, k)] * D[k] * U[U_IDX(j, k)];
            }
            P[U_IDX(i, j)] = sum;
        }
    }
}
