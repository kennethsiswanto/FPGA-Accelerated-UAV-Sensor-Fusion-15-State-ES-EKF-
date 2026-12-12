#include "meas_update.h"
#include "ekf_predict.h"
#include <math.h>
#include <string.h>

// MILESTONE: OBSERVATION MODEL
// Mapping internal state vector x to what each sensor actually measures.
// 7-state UAV vector x = [p_x, p_y, p_z, v_x, v_y, v_z, psi]^T.

void get_observation_model(
    const float x[STATE_DIM],
    SensorChannel_t channel,
    float *h_x,
    float H_row[STATE_DIM]
) {
    for (int i = 0; i < STATE_DIM; i++) {
        H_row[i] = 0.0f;
    }

    switch (channel) {
        case CH_GNSS_X:
            *h_x = x[0];
            H_row[0] = 1.0f;
            break;

        case CH_GNSS_Y:
            *h_x = x[1];
            H_row[1] = 1.0f;
            break;

        case CH_GNSS_Z:
        case CH_BARO_Z:
            *h_x = x[2];
            H_row[2] = 1.0f;
            break;

        case CH_MAG_YAW:
            *h_x = x[6];
            H_row[6] = 1.0f;
            break;
    }
}

// Helper: Wrap angle innovation to [-pi, pi] for Magnetometer Yaw
float wrap_pi(float angle) {
    const float PI = 3.14159265f;
    const float TWO_PI = 6.28318530f;
    while (angle > PI)  angle -= TWO_PI;
    while (angle < -PI) angle += TWO_PI;
    return angle;
}

// Helper: Factorize symmetric positive-definite P into P = U * diag(D) * U^T
void cov_to_ud(const float P_in[STATE_DIM][STATE_DIM], float U[STATE_DIM][STATE_DIM], float D[STATE_DIM]) {
    float A[STATE_DIM][STATE_DIM];
    memcpy(A, P_in, sizeof(float) * STATE_DIM * STATE_DIM);

    for (int i = 0; i < STATE_DIM; i++) {
        D[i] = 0.0f;
        for (int j = 0; j < STATE_DIM; j++) {
            U[i][j] = (i == j) ? 1.0f : 0.0f;
        }
    }

    for (int j = STATE_DIM - 1; j >= 0; j--) {
        D[j] = A[j][j];
        float d_inv = (D[j] > 1e-12f) ? (1.0f / D[j]) : 0.0f;
        for (int i = 0; i < j; i++) {
            U[i][j] = A[i][j] * d_inv;
        }
        for (int i = 0; i < j; i++) {
            for (int k = 0; k <= i; k++) {
                A[k][i] -= U[k][j] * A[i][j];
            }
        }
    }
}

// Helper: Reconstruct full covariance matrix P = U * diag(D) * U^T (for inspection/debugging)
void ud_to_cov(const float U[STATE_DIM][STATE_DIM], const float D[STATE_DIM], float P_out[STATE_DIM][STATE_DIM]) {
    for (int i = 0; i < STATE_DIM; i++) {
        for (int j = i; j < STATE_DIM; j++) {
            float sum = 0.0f;
            for (int k = j; k < STATE_DIM; k++) {
                sum += U[i][k] * D[k] * U[j][k];
            }
            P_out[i][j] = sum;
            P_out[j][i] = sum;
        }
    }
}

// --PART 2 & PART 3 : Bierman UD Scalar Update with Pre-Replacement Outlier Gating

bool update_scalar_bierman(
    float x[STATE_DIM],
    float U[STATE_DIM][STATE_DIM],
    float D[STATE_DIM],
    float z_meas,
    float R_var,
    SensorChannel_t channel,
    bool data_valid,
    float gate_threshold,
    float *nis_out
) {
    // [PART 3A] Asynchronous Gating: 0-cycle bypass if sensor packet is not ready
    if (!data_valid) {
        return false;
    }

    if (nis_out) *nis_out = -1.0f; // -1 indicates inactive/skipped step
    if (!data_valid) {
        return false;
    }

    float h_x = 0.0f;
    float H[STATE_DIM];
    float f[STATE_DIM]; // f = U^T * H^T
    float v[STATE_DIM]; // v = D * f (becomes unnormalized Kalman gain after loop)

    get_observation_model(x, channel, &h_x, H);

    // Step 1: Compute f = U^T * H^T and v = D * f (exploiting upper-triangular U)
    for (int j = 0; j < STATE_DIM; j++) {
        float sum_f = H[j]; // Diagonal U[j][j] is always 1.0f
        for (int i = 0; i < j; i++) {
            sum_f += U[i][j] * H[i];
        }
        f[j] = sum_f;
        v[j] = D[j] * sum_f;
    }

    // Step 2: Compute scalar innovation covariance S = R + f^T * v
    float S = R_var;
    for (int j = 0; j < STATE_DIM; j++) {
        S += f[j] * v[j];
    }

    // Guard against non-positive innovation variance
    if (S <= 1e-9f || R_var <= 1e-9f) {
        return false;
    }

    // Compute innovation residual y = z - h(x) BEFORE touching x, U, or D
    float y_residual = z_meas - h_x;
    if (channel == CH_MAG_YAW) {
        y_residual = wrap_pi(y_residual);
    }

    // Compute and export NIS = y^2 / S BEFORE gating
    float nis = (y_residual * y_residual) / S;
    if (nis_out) *nis_out = nis;

    // Step 3: [PART 3B] Outlier Gating BEFORE Error Replacement
    if ((y_residual * y_residual) > (gate_threshold * S)) {
        return false;
    }

    // Step 4: Bierman Rank-1 UD Covariance Update (no explicit S^-1 matrix/scalar inversion)
    float alpha = R_var;
    for (int j = 0; j < STATE_DIM; j++) {
        float alpha_prev = alpha;
        float fj = f[j];
        float vj = v[j];

        alpha = alpha_prev + fj * vj;
        D[j]  = D[j] * (alpha_prev / alpha);

        float lambda = -fj / alpha_prev;
        for (int i = 0; i < j; i++) {
            float u_ij_old = U[i][j];
            U[i][j] = u_ij_old + v[i] * lambda;
            v[i]    = v[i] + u_ij_old * vj; // Accumulates unnormalized Kalman gain
        }
    }

    // Step 5: State Correction x = x + K * y, where K = v / alpha (note: final alpha == S)
    float scale = y_residual / alpha;
    for (int i = 0; i < STATE_DIM; i++) {
        x[i] += v[i] * scale;
    }

    return true;
}

// --PART 4 : Delayed-Aiding Ring Buffer (Rewind & Replay for 100-200 ms GNSS Latency)

void buffer_init(DelayBuffer_t *buf) {
    buf->head = 0;
    buf->count = 0;
}

// Save each 100Hz IMU prediction step into BRAM-friendly ring buffer
void buffer_push(
    DelayBuffer_t *buf,
    float timestamp_ms,
    const float x[STATE_DIM],
    const float U[STATE_DIM][STATE_DIM],
    const float D[STATE_DIM],
    float ax, float ay, float az, float wz, float dt
) {
    HistorySlot_t *slot = &buf->slots[buf->head];
    slot->timestamp_ms = timestamp_ms;
    memcpy(slot->x, x, sizeof(float) * STATE_DIM);
    memcpy(slot->U, U, sizeof(float) * STATE_DIM * STATE_DIM);
    memcpy(slot->D, D, sizeof(float) * STATE_DIM);
    slot->ax = ax;
    slot->ay = ay;
    slot->az = az;
    slot->wz = wz;
    slot->dt = dt;

    buf->head = (buf->head + 1) % BUFFER_CAPACITY;
    if (buf->count < BUFFER_CAPACITY) {
        buf->count++;
    }
}

// Lightweight kinematics propagation step used during replay
void propagate_imu_step(
    float x[STATE_DIM],
    float U[STATE_DIM][STATE_DIM],
    float D[STATE_DIM],
    float ax, float ay, float az, float wz, float dt
) {
    (void)U; // U remains unchanged under additive diagonal process noise approximation

    // Nominal state kinematic integration
    x[0] += x[3] * dt + 0.5f * ax * dt * dt;
    x[1] += x[4] * dt + 0.5f * ay * dt * dt;
    x[2] += x[5] * dt + 0.5f * az * dt * dt;
    x[3] += ax * dt;
    x[4] += ay * dt;
    x[5] += az * dt;
    x[6] = wrap_pi(x[6] + wz * dt);

    // Simplified diagonal process noise growth Q added directly to UD diagonal D
    const float q_pos = 0.001f * dt;
    const float q_vel = 0.01f * dt;
    const float q_yaw = 0.005f * dt;
    D[0] += q_pos; D[1] += q_pos; D[2] += q_pos;
    D[3] += q_vel; D[4] += q_vel; D[5] += q_vel;
    D[6] += q_yaw;
}

// Rewind to GNSS measurement timestamp, apply Bierman scalar updates, and replay IMU to present
bool apply_delayed_gnss_update(
    DelayBuffer_t *buf,
    float x_current[STATE_DIM],
    float U_current[STATE_DIM][STATE_DIM],
    float D_current[STATE_DIM],
    float meas_timestamp_ms,
    float gnss_x, float gnss_y, float gnss_z,
    float R_gnss_xy, float R_gnss_z,
    bool data_valid,
    float *nis_x_out
) {
    if (!data_valid || buf->count == 0) {
        return false;
    }

    // 1. Search ring buffer backwards to find slot closest to meas_timestamp_ms
    int best_idx = -1;
    int steps_back = 0;
    float min_time_diff = 1e9f;

    for (int k = 0; k < buf->count; k++) {
        int idx = (buf->head - 1 - k + BUFFER_CAPACITY) % BUFFER_CAPACITY;
        float diff = fabsf(buf->slots[idx].timestamp_ms - meas_timestamp_ms);
        if (diff < min_time_diff) {
            min_time_diff = diff;
            best_idx = idx;
            steps_back = k;
        }
    }

    // Reject if measurement is older than the entire buffer window (>320 ms)
    if (best_idx < 0 || min_time_diff > 20.0f) {
        return false;
    }

    // 2. REWIND: Load historical state & UD factors from the delayed timestamp
    float x_work[STATE_DIM];
    float U_work[STATE_DIM][STATE_DIM];
    float D_work[STATE_DIM];
    memcpy(x_work, buf->slots[best_idx].x, sizeof(float) * STATE_DIM);
    memcpy(U_work, buf->slots[best_idx].U, sizeof(float) * STATE_DIM * STATE_DIM);
    memcpy(D_work, buf->slots[best_idx].D, sizeof(float) * STATE_DIM);

    // 3. UPDATE: Apply sequential Bierman scalar updates for GNSS X, Y, Z at that past instant
    bool ux = update_scalar_bierman(x_work, U_work, D_work, gnss_x, R_gnss_xy, CH_GNSS_X, true, MAHALANOBIS_THRESH_1DOF, nis_x_out);
    bool uy = update_scalar_bierman(x_work, U_work, D_work, gnss_y, R_gnss_xy, CH_GNSS_Y, true, MAHALANOBIS_THRESH_1DOF, NULL);
    bool uz = update_scalar_bierman(x_work, U_work, D_work, gnss_z, R_gnss_z,  CH_GNSS_Z, true, MAHALANOBIS_THRESH_1DOF, NULL);

    if (!ux && !uy && !uz) {
        return false; // All channels rejected as outliers
    }

    // 4. REPLAY: Re-propagate stored IMU inputs forward from (best_idx + 1) up to present
    for (int k = steps_back; k >= 0; k--) {
        int idx = (buf->head - 1 - k + BUFFER_CAPACITY) % BUFFER_CAPACITY;
        HistorySlot_t *slot = &buf->slots[idx];

        // Overwrite historical snapshot with corrected trajectory
        memcpy(slot->x, x_work, sizeof(float) * STATE_DIM);
        memcpy(slot->U, U_work, sizeof(float) * STATE_DIM * STATE_DIM);
        memcpy(slot->D, D_work, sizeof(float) * STATE_DIM);

        // Propagate forward using the stored IMU sample
        propagate_imu_step(x_work, U_work, D_work, slot->ax, slot->ay, slot->az, slot->wz, slot->dt);
    }

    // Write final replayed state & UD factors back to live filter state
    memcpy(x_current, x_work, sizeof(float) * STATE_DIM);
    memcpy(U_current, U_work, sizeof(float) * STATE_DIM * STATE_DIM);
    memcpy(D_current, D_work, sizeof(float) * STATE_DIM);

    return true;
}

// --PART 5 : ICD 15-State ES-EKF Error Injection & Reset

void ekf_inject_and_reset(es_ekf_t *ekf) {
    ekf_scalar_t dq[4], q_new[4];
    int i;

    for (i = 0; i < 3; i++) {
        ekf->x_nom.p[i]  += ekf->dx[IDX_DP_X + i];
        ekf->x_nom.v[i]  += ekf->dx[IDX_DV_X + i];
        ekf->x_nom.ba[i] += ekf->dx[IDX_DBA_X + i];
        ekf->x_nom.bg[i] += ekf->dx[IDX_DBG_X + i];
    }

    dq[0] = (ekf_scalar_t)1.0f;
    dq[1] = (ekf_scalar_t)0.5f * ekf->dx[IDX_DTH_X];
    dq[2] = (ekf_scalar_t)0.5f * ekf->dx[IDX_DTH_Y];
    dq[3] = (ekf_scalar_t)0.5f * ekf->dx[IDX_DTH_Z];

    ekf_quat_mul(ekf->x_nom.q, dq, q_new);
    {
        float nrm = sqrtf(q_new[0] * q_new[0] + q_new[1] * q_new[1] +
                          q_new[2] * q_new[2] + q_new[3] * q_new[3]);
        if (nrm > 1e-12f) {
            float inv = 1.0f / nrm;
            for (i = 0; i < 4; i++) {
                ekf->x_nom.q[i] = (ekf_scalar_t)(q_new[i] * inv);
            }
        }
    }

    for (i = 0; i < ERR_DIM; i++) {
        ekf->dx[i] = (ekf_scalar_t)0.0f;
    }
}
