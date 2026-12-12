/* ekf_algebra_v2_adapter.c -- Role 3 (ekf_types_v2.h) side of the bridge.
 * Compiled strictly against ekf_algebra_v2.h / ekf_types_v2.h (never ekf_types.h)
 * so both layouts remain isolated with zero symbol or macro conflicts. */
#include <string.h>
#include "ekf_algebra_v2.h"

void ekf_v2_thornton_raw(
    float dx[15],
    float U105[105],
    float D[15],
    float dt,
    const float R_q[9],
    const float a_unb[3],
    const float w_unb[3],
    const float q_d[12]
) {
    static ekf_mwgs_ws_t ws;
    es_ekf_t v2;
    ekf_imu_dyn_t dyn;
    ekf_d_t qd_v2[NOISE_DIM];
    int i;

    memset(&v2, 0, sizeof(v2));
    for (i = 0; i < ERR_DIM; ++i) {
        v2.dx[i] = (ekf_err_t)dx[i];
        v2.D[i]  = (ekf_d_t)D[i];
    }
    for (i = 0; i < U_UPPER_SIZE; ++i) {
        v2.U[i] = (ekf_u_t)U105[i];
    }

    dyn.dt = (ekf_err_t)dt;
    for (i = 0; i < 9; ++i) {
        dyn.R_q[i] = (ekf_err_t)R_q[i];
    }
    for (i = 0; i < 3; ++i) {
        dyn.a_unbiased[i] = (ekf_err_t)a_unb[i];
        dyn.w_unbiased[i] = (ekf_err_t)w_unb[i];
    }
    for (i = 0; i < NOISE_DIM; ++i) {
        qd_v2[i] = (ekf_d_t)q_d[i];
    }

    thornton_mwgs_time_update(&v2, &dyn, qd_v2, &ws);

    for (i = 0; i < ERR_DIM; ++i) {
        D[i] = (float)v2.D[i];
    }
    for (i = 0; i < U_UPPER_SIZE; ++i) {
        U105[i] = (float)v2.U[i];
    }
}

bool ekf_v2_bierman_dense_raw(
    float dx[15],
    float U105[105],
    float D[15],
    const float h[15],
    float y_tilde,
    float R_var,
    float gate_thresh
) {
    es_ekf_t v2;
    ekf_err_t h_v2[ERR_DIM];
    bool accepted;
    int i;

    memset(&v2, 0, sizeof(v2));
    for (i = 0; i < ERR_DIM; ++i) {
        v2.dx[i] = (ekf_err_t)dx[i];
        v2.D[i]  = (ekf_d_t)D[i];
        h_v2[i]  = (ekf_err_t)h[i];
    }
    for (i = 0; i < U_UPPER_SIZE; ++i) {
        v2.U[i] = (ekf_u_t)U105[i];
    }

    accepted = bierman_scalar_update(
        &v2, h_v2, (ekf_err_t)y_tilde, (ekf_d_t)R_var, (ekf_d_t)gate_thresh
    );

    if (accepted) {
        for (i = 0; i < ERR_DIM; ++i) {
            dx[i] = (float)v2.dx[i];
            D[i]  = (float)v2.D[i];
        }
        for (i = 0; i < U_UPPER_SIZE; ++i) {
            U105[i] = (float)v2.U[i];
        }
    }
    return accepted;
}

bool ekf_v2_bierman_sparse_raw(
    float dx[15],
    float U105[105],
    float D[15],
    uint8_t state_idx,
    float y_tilde,
    float R_var,
    float gate_thresh
) {
    es_ekf_t v2;
    bool accepted;
    int i;

    memset(&v2, 0, sizeof(v2));
    for (i = 0; i < ERR_DIM; ++i) {
        v2.dx[i] = (ekf_err_t)dx[i];
        v2.D[i]  = (ekf_d_t)D[i];
    }
    for (i = 0; i < U_UPPER_SIZE; ++i) {
        v2.U[i] = (ekf_u_t)U105[i];
    }

    accepted = bierman_scalar_update_sparse(
        &v2, state_idx, (ekf_err_t)y_tilde, (ekf_d_t)R_var, (ekf_d_t)gate_thresh
    );

    if (accepted) {
        for (i = 0; i < ERR_DIM; ++i) {
            dx[i] = (float)v2.dx[i];
            D[i]  = (float)v2.D[i];
        }
        for (i = 0; i < U_UPPER_SIZE; ++i) {
            U105[i] = (float)v2.U[i];
        }
    }
    return accepted;
}
