#ifndef EKF_ALGEBRA_BRIDGE_H
#define EKF_ALGEBRA_BRIDGE_H

#include <stdbool.h>
#include <stdint.h>
#include "ekf_types.h"
#include "ekf_predict.h"   /* ekf_phi_t, NOISE_DIM */

/* ============================================================================
 * Bridge between ICD es_ekf_t (U[120]) and Role 3 ekf_algebra_v2 (U[105]).
 * Uses ekf_team_compat.h converters without altering Role 3's internal math.
 * Preserves ICD contract while propagating Role 3's clamp status registers
 * and matching float NIS precision to Mahalanobis gating (Role 5).
 * ============================================================================ */

/* Initialize covariance U = I, D = clamp(d_init), dx = 0 through Role 3 IP Core
 * and reset clamp status registers (Role 5 soft-reset / reset_init path). */
void ekf_bridge_init_cov(es_ekf_t *ekf, const ekf_scalar_t d_init[ERR_DIM]);

/* Reset / query Role 3 AXI4-Lite clamp status registers (Role 3/4/5). */
void     ekf_bridge_reset_status(void);
uint32_t ekf_bridge_get_clamp_count(void);
bool     ekf_bridge_get_error_clamp(void);

/* Thornton MWGS covariance time update for ICD es_ekf_t.
 * phi, qd: outputs of ekf_predict() for this tick, passed unchanged. */
void ekf_bridge_thornton_time_update(
    es_ekf_t *ekf,
    const ekf_phi_t *phi,
    const ekf_scalar_t qd[NOISE_DIM]
);

/* General dense Bierman scalar update for ICD es_ekf_t.
 * Rejects R_var < S3_D_MIN or non-finite inputs before computing NIS.
 * Computes *nis_out in float precision matching internal Mahalanobis gating. */
bool ekf_bridge_bierman_scalar_update(
    es_ekf_t *ekf,
    const ekf_scalar_t h[ERR_DIM],
    ekf_scalar_t y_tilde,
    ekf_scalar_t R_var,
    ekf_scalar_t gate_thresh,
    float *nis_out
);

/* Sparse Bierman scalar update (h[state_idx] = 1.0) for ICD es_ekf_t.
 * Rejects invalid state_idx, R_var < S3_D_MIN, or non-finite inputs before
 * computing NIS. Computes *nis_out in float precision matching gating. */
bool ekf_bridge_bierman_scalar_update_sparse(
    es_ekf_t *ekf,
    uint8_t state_idx,
    ekf_scalar_t y_tilde,
    ekf_scalar_t R_var,
    ekf_scalar_t gate_thresh,
    float *nis_out
);

#endif /* EKF_ALGEBRA_BRIDGE_H */
