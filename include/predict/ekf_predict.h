/* ekf_predict.h - Time update (prediction step) of the 15-state quaternion ES-EKF.
 *
 * One call to ekf_predict() per IMU sample:
 *   1. remove the estimated IMU bias
 *   2. compute the rotation matrix R(q) once
 *   3. build Phi_k and Qd (from the state BEFORE integration)
 *   4. integrate position, velocity and attitude
 *   5. re-normalize the quaternion (no sqrt)
 * Phi_k and Qd are then passed to the covariance update (Thornton, UDU^T).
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

/* Quaternion increment q(dtheta) without sin/cos.
 * 1: [1, dtheta/2]                                       (ICD default)
 * 2: [1 - |dtheta|^2/8, dtheta/2 * (1 - |dtheta|^2/24)]  (more accurate at high rotation rates) */
#ifndef EKF_QUAT_EXP_ORDER
#define EKF_QUAT_EXP_ORDER 1
#endif

/* Initial covariance P0 = diag(...), U0 = I (used by ekf_init_baseline). */
#define EKF_P0_POS    1.0f     /* [m^2]         */
#define EKF_P0_VEL    0.5f     /* [(m/s)^2]     */
#define EKF_P0_ATT    0.05f    /* [rad^2]       */
#define EKF_P0_BACC   0.01f    /* [(m/s^2)^2]   */
#define EKF_P0_BGYR   0.0001f  /* [(rad/s)^2]   */

/* Phi_k in sparse form: only 28 of the 225 entries change every tick.
 *
 *          dp     dv     dth    dba    dbg
 *   dp  [  I     I*dt    0      0      0    ]
 *   dv  [  0      I      A      B      0    ]   A = -R [a]x dt
 *   dth [  0      0      W      0    -I*dt  ]   B = -R dt
 *   dba [  0      0      0      I      0    ]   W = I - [w]x dt
 *   dbg [  0      0      0      0      I    ]
 *
 * A, B, W are 3x3 row-major. Every other entry is a constant 0 or 1. */
typedef struct {
    ekf_scalar_t dt;
    ekf_scalar_t A[9];  /* attitude error  -> velocity error */
    ekf_scalar_t B[9];  /* accel bias error -> velocity error */
    ekf_scalar_t W[9];  /* attitude error rotated by the body rate */
} ekf_phi_t;

/* Continuous noise densities (Qc). Placeholder values until tuned. */
typedef struct {
    ekf_scalar_t sigma_acc;    /* accelerometer noise   [m/s^2/sqrt(Hz)]   */
    ekf_scalar_t sigma_gyr;    /* gyroscope noise       [rad/s/sqrt(Hz)]   */
    ekf_scalar_t sigma_ba_rw;  /* accel bias random walk [m/s^3/sqrt(Hz)]  */
    ekf_scalar_t sigma_bg_rw;  /* gyro bias random walk  [rad/s^2/sqrt(Hz)] */
} ekf_noise_t;

/* ---- Main entry point ---------------------------------------------------- */

/* Full prediction step for one IMU sample (steps 1-5 above).
 * Updates ekf->x_nom in place and returns Phi_k and Qd. ekf->dx stays 0. */
void ekf_predict(es_ekf_t *ekf, const ekf_scalar_t acc_m[3], const ekf_scalar_t gyr_m[3],
                 ekf_scalar_t dt, const ekf_noise_t *noise,
                 ekf_phi_t *phi_out, ekf_scalar_t qd_out[ERR_DIM]);

/* Reset to level, at rest, zero bias; P0 from the EKF_P0_* values. */
void ekf_init_baseline(es_ekf_t *ekf);

/* ---- Individual steps (also used by the tests) --------------------------- */

/* Phi_k from the state before integration (q_{k-1}, biases_{k-1}). */
void ekf_build_phi(const nominal_state_t *x, const ekf_scalar_t acc_m[3],
                   const ekf_scalar_t gyr_m[3], ekf_scalar_t dt, ekf_phi_t *phi);

/* Integrate the nominal state in place. */
void ekf_predict_nominal(nominal_state_t *x, const ekf_scalar_t acc_m[3],
                         const ekf_scalar_t gyr_m[3], ekf_scalar_t dt);

/* Qd = diag(sigma^2) * dt, 15 diagonal entries. */
void ekf_build_qd(const ekf_noise_t *noise, ekf_scalar_t dt, ekf_scalar_t qd[ERR_DIM]);

/* ---- Quaternion and 3D helpers ------------------------------------------- */
void ekf_skew(const ekf_scalar_t u[3], ekf_scalar_t S[9]);                                /* S = [u]x      */
void ekf_quat_mul(const ekf_scalar_t p[4], const ekf_scalar_t q[4], ekf_scalar_t r[4]);   /* r = p (x) q   */
void ekf_quat_to_rot(const ekf_scalar_t q[4], ekf_scalar_t R[9]);                         /* body -> NED   */
void ekf_quat_normalize_taylor(ekf_scalar_t q[4]);                                        /* |q| = 1, no sqrt */

/* ---- Sparse Phi_k helpers ------------------------------------------------- */
void ekf_phi_to_dense(const ekf_phi_t *phi, ekf_scalar_t Phi[ERR_DIM * ERR_DIM]);          /* 15x15 row-major */
void ekf_phi_mul_vec(const ekf_phi_t *phi, const ekf_scalar_t x[ERR_DIM], ekf_scalar_t y[ERR_DIM]); /* y = Phi x */
/* Non-zero columns and values of row i. Returns the count (<= EKF_PHI_MAX_NNZ). */
int  ekf_phi_row_nz(const ekf_phi_t *phi, int i, int cols[EKF_PHI_MAX_NNZ],
                    ekf_scalar_t vals[EKF_PHI_MAX_NNZ]);

/* ---- Reference covariance propagation (golden model for Thornton) -------- */

/* P_out = Phi P_in Phi^T + Qd. P is stored as the packed upper triangle
 * (U_IDX, 120 entries). P_in and P_out must be different buffers. */
void ekf_cov_predict_packed(const ekf_scalar_t P_in[U_UPPER_SIZE], const ekf_phi_t *phi,
                            const ekf_scalar_t qd[ERR_DIM], ekf_scalar_t P_out[U_UPPER_SIZE]);

/* P = U D U^T in packed form, to compare Thornton's output with the model above. */
void ekf_udu_to_packed(const ekf_scalar_t U[U_UPPER_SIZE], const ekf_scalar_t D[ERR_DIM],
                       ekf_scalar_t P[U_UPPER_SIZE]);

#endif /* EKF_PREDICT_H */
