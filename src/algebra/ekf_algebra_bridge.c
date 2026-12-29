/* ekf_algebra_bridge.c -- ICD (ekf_types.h) side of the Role 3 bridge.
 * Converts U[120] <-> U[105] via ekf_team_compat.h (Phi_k and qd[12] pass through unchanged),
 * enforces R_var >= S3_D_MIN before NIS computation (Role 3), computes *nis_out in float
 * precision matching internal Mahalanobis gating (Role 5), and propagates Role 3's
 * clamp_count / error_clamp status registers. */
#include <math.h>
#include "ekf_algebra_bridge.h"
#include "ekf_team_compat.h"

/* Internal flat-array entry points defined in ekf_algebra_v2_adapter.c */
extern void ekf_v2_reset_status(void);
extern uint32_t ekf_v2_get_clamp_count(void);
extern bool ekf_v2_get_error_clamp(void);

extern void ekf_v2_init_cov_raw(
    float dx[15],
    float U105[105],
    float D[15],
    const float d_init[15]
);

extern void ekf_v2_thornton_raw(
    float dx[15],
    float U105[105],
    float D[15],
    float dt,
    const float R_q[9],
    const float A[9],
    const float B[9],
    const float W[9],
    const float q_d[12]
);

extern bool ekf_v2_bierman_dense_raw(
    float dx[15],
    float U105[105],
    float D[15],
    const float h[15],
    float y_tilde,
    float R_var,
    float gate_thresh
);

extern bool ekf_v2_bierman_sparse_raw(
    float dx[15],
    float U105[105],
    float D[15],
    uint8_t state_idx,
    float y_tilde,
    float R_var,
    float gate_thresh
);

void ekf_bridge_reset_status(void) {
    ekf_v2_reset_status();
}

uint32_t ekf_bridge_get_clamp_count(void) {
    return ekf_v2_get_clamp_count();
}

bool ekf_bridge_get_error_clamp(void) {
    return ekf_v2_get_error_clamp();
}

void ekf_bridge_init_cov(es_ekf_t *ekf, const ekf_scalar_t d_init[ERR_DIM]) {
    ekf_scalar_t u105[S3_U_UPPER_SIZE];
    ekf_v2_init_cov_raw(ekf->dx, u105, ekf->D, d_init);
    s4_u105_to_u120(u105, ekf->U);
}

void ekf_bridge_thornton_time_update(
    es_ekf_t *ekf,
    const ekf_phi_t *phi,
    const ekf_scalar_t qd[NOISE_DIM]
) {
    ekf_scalar_t u105[S3_U_UPPER_SIZE];

    s4_u120_to_u105(ekf->U, u105);
    ekf_v2_thornton_raw(ekf->dx, u105, ekf->D, phi->dt, phi->R, phi->A, phi->B, phi->W, qd);
    s4_u105_to_u120(u105, ekf->U);
}

bool ekf_bridge_bierman_scalar_update(
    es_ekf_t *ekf,
    const ekf_scalar_t h[ERR_DIM],
    ekf_scalar_t y_tilde,
    ekf_scalar_t R_var,
    ekf_scalar_t gate_thresh,
    float *nis_out
) {
    ekf_scalar_t u105[S3_U_UPPER_SIZE];
    bool accepted;
    const float d_min = (float)S3_D_MIN;

    if (nis_out) {
        *nis_out = -1.0f;
    }

    /* Role 3 #1: Reject invalid / corrupted R_var < EKF_D_MIN or non-finite input
     * BEFORE computing NIS or calling Role 3 algebra. */
    if (!isfinite((double)R_var) || (float)R_var < d_min || !isfinite((double)y_tilde)) {
        return false;
    }

    /* Role 5 #4: Compute NIS in float precision matching bierman_scalar_update() gating */
    if (nis_out) {
        float S = (float)R_var;
        float h_dot_dx = 0.0f;
        int i, j;
        for (j = 0; j < ERR_DIM; ++j) {
            float f_j = (float)h[j];
            for (i = 0; i < j; ++i) {
                f_j += (float)ekf->U[U_IDX(i, j)] * (float)h[i];
            }
            {
                float g_j = (float)ekf->D[j] * f_j;
                S += f_j * g_j;
                h_dot_dx += (float)h[j] * (float)ekf->dx[j];
            }
        }
        {
            float innov = (float)y_tilde - h_dot_dx;
            if (isfinite((double)innov) && isfinite((double)S) && S >= d_min) {
                *nis_out = (innov * innov) / S;
            }
        }
    }

    s4_u120_to_u105(ekf->U, u105);
    accepted = ekf_v2_bierman_dense_raw(
        ekf->dx, u105, ekf->D, h, y_tilde, R_var, gate_thresh
    );
    if (accepted) {
        s4_u105_to_u120(u105, ekf->U);
    }
    return accepted;
}

bool ekf_bridge_bierman_scalar_update_sparse(
    es_ekf_t *ekf,
    uint8_t state_idx,
    ekf_scalar_t y_tilde,
    ekf_scalar_t R_var,
    ekf_scalar_t gate_thresh,
    float *nis_out
) {
    ekf_scalar_t u105[S3_U_UPPER_SIZE];
    bool accepted;
    const float d_min = (float)S3_D_MIN;

    if (nis_out) {
        *nis_out = -1.0f;
    }

    /* Role 3 #1: Reject invalid state_idx, R_var < EKF_D_MIN, or non-finite input
     * BEFORE computing NIS or calling Role 3 algebra. */
    if (state_idx >= ERR_DIM || !isfinite((double)R_var) ||
        (float)R_var < d_min || !isfinite((double)y_tilde)) {
        return false;
    }

    /* Role 5 #4: Compute NIS in float precision matching bierman_scalar_update_sparse() gating */
    if (nis_out) {
        float S = (float)R_var + (float)ekf->D[state_idx];
        float innov = (float)y_tilde - (float)ekf->dx[state_idx];
        int j;
        for (j = (int)state_idx + 1; j < ERR_DIM; ++j) {
            float f_j = (float)ekf->U[U_IDX((int)state_idx, j)];
            float g_j = (float)ekf->D[j] * f_j;
            S += f_j * g_j;
        }
        if (isfinite((double)innov) && isfinite((double)S) && S >= d_min) {
            *nis_out = (innov * innov) / S;
        }
    }

    s4_u120_to_u105(ekf->U, u105);
    accepted = ekf_v2_bierman_sparse_raw(
        ekf->dx, u105, ekf->D, state_idx, y_tilde, R_var, gate_thresh
    );
    if (accepted) {
        s4_u105_to_u120(u105, ekf->U);
    }
    return accepted;
}
