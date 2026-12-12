#ifndef EKF_ALGEBRA_BRIDGE_H
#define EKF_ALGEBRA_BRIDGE_H

#include <stdbool.h>
#include <stdint.h>
#include "ekf_types.h"

/* ============================================================================
 * Bridge between ICD es_ekf_t (U[120], Qd[15]) and Role 3 ekf_algebra_v2
 * (U[105], q_d[12], ekf_imu_dyn_t).
 * Uses ekf_team_compat.h converters without altering Role 3's internal math.
 * ============================================================================ */

/* Thornton MWGS covariance time update for ICD es_ekf_t.
 * R_q: 3x3 body->NED rotation matrix from x_nom.q BEFORE nominal integration.
 * a_unb, w_unb: unbiased IMU readings [m/s^2], [rad/s] in body frame.
 * qd15: 15-element diagonal process noise from ekf_predict / ekf_build_qd. */
void ekf_bridge_thornton_time_update(
    es_ekf_t *ekf,
    const ekf_scalar_t R_q[9],
    const ekf_scalar_t a_unb[3],
    const ekf_scalar_t w_unb[3],
    ekf_scalar_t dt,
    const ekf_scalar_t qd15[ERR_DIM]
);

/* General dense Bierman scalar update for ICD es_ekf_t.
 * If nis_out != NULL, writes pre-gating NIS = (y_tilde - h*dx)^2 / S. */
bool ekf_bridge_bierman_scalar_update(
    es_ekf_t *ekf,
    const ekf_scalar_t h[ERR_DIM],
    ekf_scalar_t y_tilde,
    ekf_scalar_t R_var,
    ekf_scalar_t gate_thresh,
    float *nis_out
);

/* Sparse Bierman scalar update (h = e_{state_idx}) for ICD es_ekf_t.
 * If nis_out != NULL, writes pre-gating NIS = (y_tilde - dx[state_idx])^2 / S. */
bool ekf_bridge_bierman_scalar_update_sparse(
    es_ekf_t *ekf,
    uint8_t state_idx,
    ekf_scalar_t y_tilde,
    ekf_scalar_t R_var,
    ekf_scalar_t gate_thresh,
    float *nis_out
);

#endif /* EKF_ALGEBRA_BRIDGE_H */
