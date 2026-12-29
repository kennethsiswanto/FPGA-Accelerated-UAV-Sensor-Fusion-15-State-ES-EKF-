/* ekf_algebra_v2_adapter.c -- Role 3 (ekf_types_v2.h) side of the bridge.
 * Compiled strictly against ekf_algebra_v2.h / ekf_types_v2.h (never ekf_types.h)
 * so both layouts remain isolated with zero symbol or macro conflicts.
 *
 * Propagates Role 3's clamp_count and error_clamp status registers across calls
 * and provides ekf_v2_init_cov_raw() for full IP-Core soft-reset (Role 5). */
#include <string.h>
#include "ekf_algebra_v2.h"

static uint32_t g_v2_clamp_count = 0U;
static bool     g_v2_error_clamp = false;

void ekf_v2_reset_status(void) {
    g_v2_clamp_count = 0U;
    g_v2_error_clamp = false;
}

uint32_t ekf_v2_get_clamp_count(void) {
    return g_v2_clamp_count;
}

bool ekf_v2_get_error_clamp(void) {
    return g_v2_error_clamp;
}

void ekf_v2_init_cov_raw(
    float dx[15],
    float U105[105],
    float D[15],
    const float d_init[15]
) {
    es_ekf_t v2;
    ekf_d_t d_in[ERR_DIM];
    int i;

    memset(&v2, 0, sizeof(v2));
    for (i = 0; i < ERR_DIM; ++i) {
        d_in[i] = (ekf_d_t)d_init[i];
    }

    ekf_algebra_init_cov(&v2, d_in);

    /* Reset AXI4-Lite clamp status registers, then record any init clamp */
    g_v2_clamp_count = v2.clamp_count;
    g_v2_error_clamp = v2.error_clamp;

    for (i = 0; i < ERR_DIM; ++i) {
        dx[i] = (float)v2.dx[i];
        D[i]  = (float)v2.D[i];
    }
    for (i = 0; i < U_UPPER_SIZE; ++i) {
        U105[i] = (float)v2.U[i];
    }
}

void ekf_v2_thornton_raw(
    float dx[15],
    float U105[105],
    float D[15],
    float dt,
    const float R_q[9],
    const float A[9],
    const float B[9],
    const float W[9],
    const float q_d[12]
) {
    static ekf_mwgs_ws_t ws;
    es_ekf_t v2;
    int i;

    memset(&v2, 0, sizeof(v2));
    for (i = 0; i < ERR_DIM; ++i) {
        v2.dx[i] = (ekf_err_t)dx[i];
        v2.D[i]  = (ekf_d_t)D[i];
    }
    for (i = 0; i < U_UPPER_SIZE; ++i) {
        v2.U[i] = (ekf_u_t)U105[i];
    }

    thornton_mwgs_time_update_phi(&v2, dt, R_q, A, B, W, q_d, &ws);

    g_v2_clamp_count += v2.clamp_count;
    if (v2.error_clamp) {
        g_v2_error_clamp = true;
    }

    for (i = 0; i < ERR_DIM; ++i) {
        D[i] = (float)v2.D[i];
    }
    for (i = 0; i < U_UPPER_SIZE; ++i) {
        U105[i] = (float)v2.U[i];
    }
}

/* Legacy order-1 dynamics entry point (used by Role 4 test_s3emu to validate
 * the fixed-point emulator directly against thornton_mwgs_time_update()). */
void ekf_v2_thornton_dyn_raw(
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

    g_v2_clamp_count += v2.clamp_count;
    if (v2.error_clamp) {
        g_v2_error_clamp = true;
    }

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
        g_v2_clamp_count += v2.clamp_count;
        if (v2.error_clamp) {
            g_v2_error_clamp = true;
        }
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
        g_v2_clamp_count += v2.clamp_count;
        if (v2.error_clamp) {
            g_v2_error_clamp = true;
        }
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
