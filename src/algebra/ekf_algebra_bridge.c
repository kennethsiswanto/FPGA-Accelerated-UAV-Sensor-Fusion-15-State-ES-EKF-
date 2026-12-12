/* ekf_algebra_bridge.c -- ICD (ekf_types.h) side of the Role 3 bridge.
 * Converts U[120] <-> U[105] and Qd[15] -> q_d[12] via ekf_team_compat.h,
 * then delegates directly to ekf_algebra_v2.c through ekf_v2_*_raw(). */
#include "ekf_algebra_bridge.h"
#include "ekf_team_compat.h"

/* Internal flat-array entry points defined in ekf_algebra_v2_adapter.c */
extern void ekf_v2_thornton_raw(
    float dx[15],
    float U105[105],
    float D[15],
    float dt,
    const float R_q[9],
    const float a_unb[3],
    const float w_unb[3],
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

void ekf_bridge_thornton_time_update(
    es_ekf_t *ekf,
    const ekf_scalar_t R_q[9],
    const ekf_scalar_t a_unb[3],
    const ekf_scalar_t w_unb[3],
    ekf_scalar_t dt,
    const ekf_scalar_t qd15[ERR_DIM]
) {
    ekf_scalar_t u105[S3_U_UPPER_SIZE];
    ekf_scalar_t qd12[S3_NOISE_DIM];

    s4_u120_to_u105(ekf->U, u105);
    (void)s4_qd15_to_qd12(qd15, qd12);

    ekf_v2_thornton_raw(ekf->dx, u105, ekf->D, dt, R_q, a_unb, w_unb, qd12);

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

    if (nis_out) {
        double S = (double)R_var;
        double h_dot_dx = 0.0;
        int i, j;
        for (j = 0; j < ERR_DIM; ++j) {
            double f_j = (double)h[j];
            for (i = 0; i < j; ++i) {
                f_j += (double)ekf->U[U_IDX(i, j)] * (double)h[i];
            }
            S += f_j * (double)ekf->D[j] * f_j;
            h_dot_dx += (double)h[j] * (double)ekf->dx[j];
        }
        {
            double innov = (double)y_tilde - h_dot_dx;
            *nis_out = (S > 1e-12) ? (float)((innov * innov) / S) : -1.0f;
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

    if (state_idx >= ERR_DIM) {
        if (nis_out) *nis_out = -1.0f;
        return false;
    }

    if (nis_out) {
        double S = (double)R_var + (double)ekf->D[state_idx];
        double innov = (double)y_tilde - (double)ekf->dx[state_idx];
        int j;
        for (j = (int)state_idx + 1; j < ERR_DIM; ++j) {
            double f_j = (double)ekf->U[U_IDX((int)state_idx, j)];
            S += f_j * (double)ekf->D[j] * f_j;
        }
        *nis_out = (S > 1e-12) ? (float)((innov * innov) / S) : -1.0f;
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
