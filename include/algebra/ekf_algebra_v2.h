#ifndef EKF_ALGEBRA_V2_H
#define EKF_ALGEBRA_V2_H

#include "ekf_types_v2.h"

/* ============================================================================
 * Public API for Role 3: Matrix Algebra (Thornton MWGS & Bierman UD Update)
 * Note: Compiled against ekf_types_v2.h (U[105], strictly upper-triangular).
 *       For callers using ICD ekf_types.h (U[120]), use ekf_algebra_bridge.h.
 * ============================================================================ */

void ekf_algebra_init_cov(es_ekf_t *ekf, const ekf_d_t d_init[ERR_DIM]);

void thornton_mwgs_time_update(
    es_ekf_t *ekf,
    const ekf_imu_dyn_t *dyn,
    const ekf_d_t q_d[NOISE_DIM],
    ekf_mwgs_ws_t *ws
);

bool bierman_scalar_update(
    es_ekf_t *ekf,
    const ekf_err_t h[ERR_DIM],
    ekf_err_t y_tilde,
    ekf_d_t R_var,
    ekf_d_t gate_thresh
);

bool bierman_scalar_update_sparse(
    es_ekf_t *ekf,
    uint8_t state_idx,
    ekf_err_t y_tilde,
    ekf_d_t R_var,
    ekf_d_t gate_thresh
);

#ifdef EKF_DEBUG_PC
void ekf_reconstruct_P(const es_ekf_t *ekf, double P_out[ERR_DIM * ERR_DIM]);
#endif

#endif /* EKF_ALGEBRA_V2_H */
