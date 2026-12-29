/* ekf_predict.h - Time update (prediction step) of the 15-state quaternion ES-EKF.
 *
 * One call to ekf_predict() per IMU sample:
 *   1. validate dt
 *   2. remove the estimated IMU bias
 *   3. compute the rotation matrix R(q) once
 *   4. integrate attitude, position and velocity (all-or-nothing, see ekf_status_t)
 *   5. build Phi_k and qd[NOISE_DIM] from the state BEFORE integration
 * Phi_k and qd are passed as they are to ekf_bridge_thornton_time_update(): the Phi_k blocks are
 * computed once, here, and Thornton does not rebuild them.
 *
 * Hardware-friendly rules (from the ICD):
 *   - no malloc, no recursion, fixed-size buffers only
 *   - no sqrt, sin, cos or division (math.h is not needed)
 *   - matrices are flattened 1D arrays, loops have fixed bounds
 */
#ifndef EKF_PREDICT_H
#define EKF_PREDICT_H

#include "ekf_types.h"

#define EKF_GRAVITY     ((ekf_scalar_t)9.80665f)  /* [m/s^2], NED: +z is down */
#define EKF_PHI_MAX_NNZ 7                         /* max non-zeros in one row of Phi_k */

/* Process noise sources p: 12 = accel, gyro, accel bias RW, gyro bias RW (x3 each). Same meaning
 * and default as NOISE_DIM in ekf_types_v2.h (Role 3). */
#ifndef NOISE_DIM
#define NOISE_DIM 12
#endif
#if NOISE_DIM != 12
#error "ekf_predict and the Thornton bridge use NOISE_DIM = 12"
#endif

/* Quaternion increment q(dtheta) and the W block of Phi_k, without sin/cos.
 * 1: [1, dtheta/2]                                       and  W = I - S
 * 2: [1 - |dtheta|^2/8, dtheta/2 * (1 - |dtheta|^2/24)]  and  W = I - S + S^2/2,  S = [w dt]x
 * Default 2: order 1 drifts 4.8 deg in 10 s at 10 rad/s, 100 Hz (order 2: 0.001 deg) and inflates
 * the attitude covariance 2.1x per second. Order 2 costs about 20 extra multiplications. */
#ifndef EKF_QUAT_EXP_ORDER
#define EKF_QUAT_EXP_ORDER 2
#endif
#if (EKF_QUAT_EXP_ORDER != 1) && (EKF_QUAT_EXP_ORDER != 2)
#error "EKF_QUAT_EXP_ORDER must be 1 or 2"
#endif

/* Accepted range of dt [s]. A NaN, an Inf or a value outside this range is rejected.
 * Override at compile time to match the IMU rate (nominal 100-1000 Hz). */
#ifndef EKF_DT_MIN
#define EKF_DT_MIN ((ekf_scalar_t)1.0e-4f)   /* 10 kHz */
#endif
#ifndef EKF_DT_MAX
#define EKF_DT_MAX ((ekf_scalar_t)5.0e-2f)   /* 20 Hz: still accepts a few dropped IMU packets at 100 Hz */
#endif

/* Window for |q|^2 where the Taylor normalization 1/sqrt(n) ~ (3 - n)/2 is valid.
 * Outside it (or NaN) the scale becomes inaccurate, zero or negative and q would collapse or flip. */
#define EKF_QNORM2_MIN ((ekf_scalar_t)0.75f)
#define EKF_QNORM2_MAX ((ekf_scalar_t)1.25f)

/* Largest rotation in one step, |w dt|^2 [rad^2]. The small-angle series is not valid beyond it, and
 * with order 2 the |q|^2 window alone does not catch it (a 3.5 rad step gives |q|^2 = 1.01).
 * 1 rad per step is 100 rad/s at 100 Hz, about 3x the range of a 2000 deg/s gyro. */
#define EKF_DTHETA2_MAX ((ekf_scalar_t)1.0f)

/* Initial covariance P0 = diag(...), U0 = I (used by ekf_init_baseline). */
#define EKF_P0_POS    1.0f     /* [m^2]         */
#define EKF_P0_VEL    0.5f     /* [(m/s)^2]     */
#define EKF_P0_ATT    0.05f    /* [rad^2]       */
#define EKF_P0_BACC   0.01f    /* [(m/s^2)^2]   */
#define EKF_P0_BGYR   0.0001f  /* [(rad/s)^2]   */

/* Result of a prediction step. */
typedef enum {
    EKF_PREDICT_OK       = 0,
    EKF_PREDICT_BAD_DT   = 1,  /* dt <= 0, NaN, Inf, or outside [EKF_DT_MIN, EKF_DT_MAX] */
    EKF_PREDICT_BAD_QUAT = 2   /* rotation spike (EKF_DTHETA2_MAX), |q|^2 outside its window, or NaN */
} ekf_status_t;

/* Phi_k in sparse form: only 28 of the 225 entries change every tick.
 *
 *          dp     dv     dth    dba    dbg
 *   dp  [  I     I*dt    0      0      0    ]
 *   dv  [  0      I      A      B      0    ]   A = -R [a]x dt
 *   dth [  0      0      W      0    -I*dt  ]   B = -R dt
 *   dba [  0      0      0      I      0    ]   W = I - [w]x dt (+ S^2/2 for order 2)
 *   dbg [  0      0      0      0      I    ]
 *
 * A, B, W are 3x3 row-major. Every other entry is a constant 0 or 1.
 * R is not part of Phi_k: it maps the accel noise to the velocity rows (matrix G in Thornton). */
typedef struct {
    ekf_scalar_t dt;
    ekf_scalar_t A[9];  /* attitude error  -> velocity error */
    ekf_scalar_t B[9];  /* accel bias error -> velocity error */
    ekf_scalar_t W[9];  /* attitude error rotated by the body rate */
    ekf_scalar_t R[9];  /* R(q_{k-1}), body -> NED */
} ekf_phi_t;

/* Continuous noise densities (Qc). Placeholder values until tuned. */
typedef struct {
    ekf_scalar_t sigma_acc;    /* accelerometer noise   [m/s^2/sqrt(Hz)]   */
    ekf_scalar_t sigma_gyr;    /* gyroscope noise       [rad/s/sqrt(Hz)]   */
    ekf_scalar_t sigma_ba_rw;  /* accel bias random walk [m/s^3/sqrt(Hz)]  */
    ekf_scalar_t sigma_bg_rw;  /* gyro bias random walk  [rad/s^2/sqrt(Hz)] */
} ekf_noise_t;

/* ---- Main entry point ---------------------------------------------------- */

/* Full prediction step for one IMU sample.
 *
 * On EKF_PREDICT_OK: ekf->x_nom is updated in place, phi_out and qd_out are valid. Pass both to
 *   ekf_bridge_thornton_time_update(ekf, &phi, qd). ekf->dx is not touched.
 * On any other status: nothing was modified and phi_out / qd_out must not be used.
 *   The caller must skip Thornton for this tick (and raise a status flag).
 *
 * qd_out = sigma^2 * dt: [accel noise x3 | gyro noise x3 | accel bias RW x3 | gyro bias RW x3]. */
ekf_status_t ekf_predict(es_ekf_t *ekf, const ekf_scalar_t acc_m[3], const ekf_scalar_t gyr_m[3],
                         ekf_scalar_t dt, const ekf_noise_t *noise,
                         ekf_phi_t *phi_out, ekf_scalar_t qd_out[NOISE_DIM]);

/* Reset to level, at rest, zero bias; U = I, D = P0 from the EKF_P0_* values. */
void ekf_init_baseline(es_ekf_t *ekf);

/* 1 if EKF_DT_MIN <= dt <= EKF_DT_MAX, else 0. NaN and Inf give 0. */
int ekf_dt_valid(ekf_scalar_t dt);

/* ---- Individual steps (also used by the tests) --------------------------- */

/* Phi_k from the state before integration (q_{k-1}, biases_{k-1}). No dt check. */
void ekf_build_phi(const nominal_state_t *x, const ekf_scalar_t acc_m[3],
                   const ekf_scalar_t gyr_m[3], ekf_scalar_t dt, ekf_phi_t *phi);

/* Integrate the nominal state in place (dt check and all-or-nothing rule as in ekf_predict). */
ekf_status_t ekf_predict_nominal(nominal_state_t *x, const ekf_scalar_t acc_m[3],
                                 const ekf_scalar_t gyr_m[3], ekf_scalar_t dt);

/* Qd = sigma^2 * dt, NOISE_DIM entries (layout above). */
void ekf_build_qd(const ekf_noise_t *noise, ekf_scalar_t dt, ekf_scalar_t qd[NOISE_DIM]);

/* ---- Quaternion and 3D helpers ------------------------------------------- */
void ekf_skew(const ekf_scalar_t u[3], ekf_scalar_t S[9]);                                /* S = [u]x      */
/* r = p (x) q. Safe if r aliases p or q. */
void ekf_quat_mul(const ekf_scalar_t p[4], const ekf_scalar_t q[4], ekf_scalar_t r[4]);
void ekf_quat_to_rot(const ekf_scalar_t q[4], ekf_scalar_t R[9]);                         /* body -> NED   */
/* |q| = 1 without sqrt. If |q|^2 is outside the valid window (or NaN) q is left unchanged
 * and EKF_PREDICT_BAD_QUAT is returned. */
ekf_status_t ekf_quat_normalize_taylor(ekf_scalar_t q[4]);

/* ---- Sparse Phi_k helpers ------------------------------------------------- */
void ekf_phi_to_dense(const ekf_phi_t *phi, ekf_scalar_t Phi[ERR_DIM * ERR_DIM]);          /* 15x15 row-major */
void ekf_phi_mul_vec(const ekf_phi_t *phi, const ekf_scalar_t x[ERR_DIM], ekf_scalar_t y[ERR_DIM]); /* y = Phi x */
/* Non-zero columns and values of row i. Returns the count (<= EKF_PHI_MAX_NNZ). */
int  ekf_phi_row_nz(const ekf_phi_t *phi, int i, int cols[EKF_PHI_MAX_NNZ],
                    ekf_scalar_t vals[EKF_PHI_MAX_NNZ]);

/* ---- Reference covariance propagation (golden model for Thornton) -------- */

/* P_out = Phi P_in Phi^T + G diag(qd) G^T, from the same inputs as Thornton (phi, qd). G maps the
 * accel noise through R, the other noises through I. P is stored as the packed upper triangle
 * (U_IDX, 120 entries). P_in and P_out must be different buffers. */
void ekf_cov_predict_packed(const ekf_scalar_t P_in[U_UPPER_SIZE], const ekf_phi_t *phi,
                            const ekf_scalar_t qd[NOISE_DIM], ekf_scalar_t P_out[U_UPPER_SIZE]);

/* P = U D U^T in packed form, to compare Thornton's output with the model above. */
void ekf_udu_to_packed(const ekf_scalar_t U[U_UPPER_SIZE], const ekf_scalar_t D[ERR_DIM],
                       ekf_scalar_t P[U_UPPER_SIZE]);

#endif /* EKF_PREDICT_H */
