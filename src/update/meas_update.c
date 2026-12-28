#include "meas_update.h"
#include "ekf_predict.h"
#include <math.h>
#include <string.h>
#include "ekf_types.h"
#include "ekf_algebra_bridge.h"

// MILESTONE: OBSERVATION MODEL
// Mapping internal state vector x to what each sensor actually measures.
// 7-state UAV vector x = [p_x, p_y, p_z, v_x, v_y, v_z, psi]^T.

// void get_observation_model(
//     const float x[STATE_DIM],
//     SensorChannel_t channel,
//     float *h_x,
//     float H_row[STATE_DIM]
// ) {
//     for (int i = 0; i < STATE_DIM; i++) {
//         H_row[i] = 0.0f;
//     }

//     switch (channel) {
//         case CH_GNSS_X:
//             *h_x = x[0];
//             H_row[0] = 1.0f;
//             break;

//         case CH_GNSS_Y:
//             *h_x = x[1];
//             H_row[1] = 1.0f;
//             break;

//         case CH_GNSS_Z:
//         case CH_BARO_Z:
//             *h_x = x[2];
//             H_row[2] = 1.0f;
//             break;

//         case CH_MAG_YAW:
//             *h_x = x[6];
//             H_row[6] = 1.0f;
//             break;
//     }
// }

// // Helper: Wrap angle innovation to [-pi, pi] for Magnetometer Yaw
// float wrap_pi(float angle) {
//     const float PI = 3.14159265f;
//     const float TWO_PI = 6.28318530f;
//     const float INV_TWO_PI = 0.15915494f;
    
//     float q = floorf((angle+PI)*INV_TWO_PI);
//     float wrapped = angle - q * TWO_PI;

//     if (wrapped > PI) wrapped -= TWO_PI;
//     if (wrapped < -PI) wrapped += TWO_PI;
//     return wrapped; //[UPDATE] safely boundary checking after wrapping
// }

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

// bool update_scalar_bierman(
//     float x[STATE_DIM],
//     float U[STATE_DIM][STATE_DIM],
//     float D[STATE_DIM],
//     float z_meas,
//     float R_var,
//     SensorChannel_t channel,
//     bool data_valid,
//     float gate_threshold,
//     float *nis_out
// ) {
//     // [PART 3A] Asynchronous Gating: 0-cycle bypass if sensor packet is not ready
//     if (!data_valid) {
//         return false;
//     }

//     if (nis_out) *nis_out = -1.0f; // -1 indicates inactive/skipped step
//     if (!data_valid) {
//         return false;
//     }

//     float h_x = 0.0f;
//     float H[STATE_DIM];
//     float f[STATE_DIM]; // f = U^T * H^T
//     float v[STATE_DIM]; // v = D * f (becomes unnormalized Kalman gain after loop)

//     get_observation_model(x, channel, &h_x, H);

//     // Step 1: Compute f = U^T * H^T and v = D * f (exploiting upper-triangular U)
//     for (int j = 0; j < STATE_DIM; j++) {
//         float sum_f = H[j]; // Diagonal U[j][j] is always 1.0f
//         for (int i = 0; i < j; i++) {
//             sum_f += U[i][j] * H[i];
//         }
//         f[j] = sum_f;
//         v[j] = D[j] * sum_f;
//     }

//     // Step 2: Compute scalar innovation covariance S = R + f^T * v
//     float S = R_var;
//     for (int j = 0; j < STATE_DIM; j++) {
//         S += f[j] * v[j];
//     }

//     // Guard against non-positive innovation variance
//     if (S <= 1e-9f || R_var <= 1e-9f) {
//         return false;
//     }

//     // Compute innovation residual y = z - h(x) BEFORE touching x, U, or D
//     float y_residual = z_meas - h_x;
//     if (channel == CH_MAG_YAW) {
//         y_residual = wrap_pi(y_residual);
//     }

//     // Compute and export NIS = y^2 / S BEFORE gating
//     float nis = (y_residual * y_residual) / S;
//     if (nis_out) *nis_out = nis;

//     // Step 3: [PART 3B] Outlier Gating BEFORE Error Replacement
//     if ((y_residual * y_residual) > (gate_threshold * S)) {
//         return false;
//     }

//     // Step 4: Bierman Rank-1 UD Covariance Update (no explicit S^-1 matrix/scalar inversion)
//     float alpha = R_var;
//     for (int j = 0; j < STATE_DIM; j++) {
//         float alpha_prev = alpha;
//         float fj = f[j];
//         float vj = v[j];

//         alpha = alpha_prev + fj * vj;
//         D[j]  = D[j] * (alpha_prev / alpha);

//         float lambda = -fj / alpha_prev;
//         for (int i = 0; i < j; i++) {
//             float u_ij_old = U[i][j];
//             U[i][j] = u_ij_old + v[i] * lambda;
//             v[i]    = v[i] + u_ij_old * vj; // Accumulates unnormalized Kalman gain
//         }
//     }

//     // Step 5: State Correction x = x + K * y, where K = v / alpha (note: final alpha == S)
//     float scale = y_residual / alpha;
//     for (int i = 0; i < STATE_DIM; i++) {
//         x[i] += v[i] * scale;
//     }

//     return true;
// }

// --PART 4 : Delayed-Aiding Ring Buffer (Rewind & Replay for 100-200 ms GNSS Latency)

// void buffer_init(DelayBuffer_t *buf) {
//     buf->head = 0;
//     buf->count = 0;
// }

// // Save each 100Hz IMU prediction step into BRAM-friendly ring buffer
// void buffer_push(
//     DelayBuffer_t *buf,
//     float timestamp_ms,
//     const float x[STATE_DIM],
//     const float U[STATE_DIM][STATE_DIM],
//     const float D[STATE_DIM],
//     float ax, float ay, float az, float wz, float dt
// ) {
//     HistorySlot_t *slot = &buf->slots[buf->head];
//     slot->timestamp_ms = timestamp_ms;
//     memcpy(slot->x, x, sizeof(float) * STATE_DIM);
//     memcpy(slot->U, U, sizeof(float) * STATE_DIM * STATE_DIM);
//     memcpy(slot->D, D, sizeof(float) * STATE_DIM);
//     slot->ax = ax;
//     slot->ay = ay;
//     slot->az = az;
//     slot->wz = wz;
//     slot->dt = dt;

//     buf->head = (buf->head + 1) % BUFFER_CAPACITY;
//     if (buf->count < BUFFER_CAPACITY) {
//         buf->count++;
//     }
// }

// Lightweight kinematics propagation step used during replay
// void propagate_imu_step(
//     float x[STATE_DIM],
//     float U[STATE_DIM][STATE_DIM],
//     float D[STATE_DIM],
//     float ax, float ay, float az, float wz, float dt
// ) {
//     (void)U; // U remains unchanged under additive diagonal process noise approximation

//     // Nominal state kinematic integration
//     x[0] += x[3] * dt + 0.5f * ax * dt * dt;
//     x[1] += x[4] * dt + 0.5f * ay * dt * dt;
//     x[2] += x[5] * dt + 0.5f * az * dt * dt;
//     x[3] += ax * dt;
//     x[4] += ay * dt;
//     x[5] += az * dt;
//     x[6] = wrap_pi(x[6] + wz * dt);

//     // Simplified diagonal process noise growth Q added directly to UD diagonal D
//     const float q_pos = 0.001f * dt;
//     const float q_vel = 0.01f * dt;
//     const float q_yaw = 0.005f * dt;
//     D[0] += q_pos; D[1] += q_pos; D[2] += q_pos;
//     D[3] += q_vel; D[4] += q_vel; D[5] += q_vel;
//     D[6] += q_yaw;
// }

// Rewind to GNSS measurement timestamp, apply Bierman scalar updates, and replay IMU to present
// bool apply_delayed_gnss_update(
//     DelayBuffer_t *buf,
//     float x_current[STATE_DIM],
//     float U_current[STATE_DIM][STATE_DIM],
//     float D_current[STATE_DIM],
//     float meas_timestamp_ms,
//     float gnss_x, float gnss_y, float gnss_z,
//     float R_gnss_xy, float R_gnss_z,
//     bool data_valid,
//     float *nis_x_out
// ) {
//     if (!data_valid || buf->count == 0) {
//         return false;
//     }

//     // 1. Search ring buffer backwards to find slot closest to meas_timestamp_ms
//     int best_idx = -1;
//     int steps_back = 0;
//     float min_time_diff = 1e9f;

//     for (int k = 0; k < buf->count; k++) {
//         int idx = (buf->head - 1 - k + BUFFER_CAPACITY) % BUFFER_CAPACITY;
//         float diff = fabsf(buf->slots[idx].timestamp_ms - meas_timestamp_ms);
//         if (diff < min_time_diff) {
//             min_time_diff = diff;
//             best_idx = idx;
//             steps_back = k;
//         }
//     }

//     // Reject if measurement is older than the entire buffer window (>320 ms)
//     if (best_idx < 0 || min_time_diff > 20.0f) {
//         return false;
//     }

//     // 2. REWIND: Load historical state & UD factors from the delayed timestamp
//     float x_work[STATE_DIM];
//     float U_work[STATE_DIM][STATE_DIM];
//     float D_work[STATE_DIM];
//     memcpy(x_work, buf->slots[best_idx].x, sizeof(float) * STATE_DIM);
//     memcpy(U_work, buf->slots[best_idx].U, sizeof(float) * STATE_DIM * STATE_DIM);
//     memcpy(D_work, buf->slots[best_idx].D, sizeof(float) * STATE_DIM);

//     // 3. UPDATE: Apply sequential Bierman scalar updates for GNSS X, Y, Z at that past instant
//     bool ux = update_scalar_bierman(x_work, U_work, D_work, gnss_x, R_gnss_xy, CH_GNSS_X, true, MAHALANOBIS_THRESH_1DOF, nis_x_out);
//     bool uy = update_scalar_bierman(x_work, U_work, D_work, gnss_y, R_gnss_xy, CH_GNSS_Y, true, MAHALANOBIS_THRESH_1DOF, NULL);
//     bool uz = update_scalar_bierman(x_work, U_work, D_work, gnss_z, R_gnss_z,  CH_GNSS_Z, true, MAHALANOBIS_THRESH_1DOF, NULL);

//     if (!ux && !uy && !uz) {
//         return false; // All channels rejected as outliers
//     }

//     // 4. REPLAY: Re-propagate stored IMU inputs forward from (best_idx + 1) up to present
//     for (int k = steps_back; k >= 0; k--) {
//         int idx = (buf->head - 1 - k + BUFFER_CAPACITY) % BUFFER_CAPACITY;
//         ekf15_hist_slot_t *slot = &buf->slots[idx];

//         // Overwrite historical snapshot with corrected trajectory
//         memcpy(slot->x, x_work, sizeof(float) * STATE_DIM);
//         memcpy(slot->U, U_work, sizeof(float) * STATE_DIM * STATE_DIM);
//         memcpy(slot->D, D_work, sizeof(float) * STATE_DIM);

//         // Propagate forward using the stored IMU sample
//         propagate_imu_step(x_work, U_work, D_work, slot->ax, slot->ay, slot->az, slot->wz, slot->dt);
//     }

//     // Write final replayed state & UD factors back to live filter state
//     memcpy(x_current, x_work, sizeof(float) * STATE_DIM);
//     memcpy(U_current, U_work, sizeof(float) * STATE_DIM * STATE_DIM);
//     memcpy(D_current, D_work, sizeof(float) * STATE_DIM);

//     return true;
// }

// --PART 5 : ICD 15-State ES-EKF Error Injection & Reset

void ekf_inject_and_reset(es_ekf_t *ekf) { //[UPDATE] initialize stack memory
    const ekf_scalar_t *q = ekf->x_nom.q;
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
    
    //Hamilton quaternion product;
    q_new[0] = q[0]*dq[0] - q[1]*dq[1] - q[2]*dq[2] - q[3]*dq[3];
    q_new[1] = q[0]*dq[1] + q[1]*dq[0] + q[2]*dq[3] - q[3]*dq[2];
    q_new[2] = q[0]*dq[2] - q[1]*dq[3] + q[2]*dq[0] + q[3]*dq[1];
    q_new[3] = q[0]*dq[3] + q[1]*dq[2] - q[2]*dq[1] + q[3]*dq[0];

    //[UPDATE] square root float diganti dengan Raphson-Newton squared norm
    ekf_scalar_t norm2 = q_new[0] * q_new[0] + q_new[1] * q_new[1] +
                        q_new[2] * q_new[2] + q_new[3] * q_new[3];
    if (norm2 > (ekf_scalar_t)1e-12f) {
        ekf_scalar_t inv = (ekf_scalar_t) 1.0f;
        inv = inv * ((ekf_scalar_t)1.5f - (ekf_scalar_t)0.5f * norm2 * inv *inv);
        inv = inv * ((ekf_scalar_t)1.5f - (ekf_scalar_t)0.5f * norm2 * inv *inv);
        
        for (int i = 0; i < 4; i++)
        {
            ekf->x_nom.q[i] = q_new[i] * inv;
        }
    }

    for (i = 0; i < ERR_DIM; i++) {
        ekf->dx[i] = (ekf_scalar_t)0.0f;
    }
}

static void ekf15_buf_init(ekf15_delay_buf_t *buf) {
    buf->head = 0;
    buf->count = 0;
}

static void ekf15_buf_push(
    ekf15_delay_buf_t *buf,
    float timestamp_ms,
    const es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    int baro_valid, float baro_z,
    int mag_valid, float mag_yaw
) {
    ekf15_hist_slot_t *slot = &buf->slots[buf->head];
    slot->timestamp_ms = timestamp_ms;
    slot->ekf = *ekf;
    slot->ax_enu = ax_enu;
    slot->ay_enu = ay_enu;
    slot->az_enu = az_enu;
    slot->wz = wz;
    slot->dt = dt;
    slot->baro_valid = baro_valid;
    slot->baro_z = baro_z;
    slot->mag_valid = mag_valid;
    slot->mag_yaw = mag_yaw;

    buf->head = (buf->head + 1) % EKF15_BUF_CAP;
    if (buf->count < EKF15_BUF_CAP) {
        buf->count++;
    }
}

/* Extract yaw [rad] from Hamilton scalar-first quaternion [qw, qx, qy, qz]. */
static float quat_to_yaw(const ekf_scalar_t q[4]) {
    float w = q[0], x = q[1], y = q[2], z = q[3];
    return atan2f(2.0f * (w * z + x * y), 1.0f - 2.0f * (y * y + z * z));
}


/* Rewind to GNSS timestamp, apply sequential sparse Bierman updates (X, Y, Z),
 * inject error state & reset, and replay stored IMU + Baro + Mag frames to present. */
static bool apply_delayed_gnss_15dof(
    ekf15_delay_buf_t *buf,
    es_ekf_t *ekf_live,
    const ekf_noise_t *noise,
    float meas_ts_ms,
    float gnss_x, float gnss_y, float gnss_z_enu,
    float R_gnss_xy, float R_gnss_z,
    float R_baro, float R_mag,
    float gate_thresh,
    float *nis_x_out
) {
    int best_idx = -1;
    int steps_back = 0;
    float min_diff = 1e9f;
    int k;

    if (nis_x_out) *nis_x_out = -1.0f;
    if (buf->count == 0) {
        return false;
    }

    for (k = 0; k < buf->count; ++k) {
        int idx = (buf->head - 1 - k + EKF15_BUF_CAP) % EKF15_BUF_CAP;
        float diff = fabsf(buf->slots[idx].timestamp_ms - meas_ts_ms);
        if (diff < min_diff) {
            min_diff = diff;
            best_idx = idx;
            steps_back = k;
        }
    }

    if (best_idx < 0 || min_diff > 20.0f) {
        return false;
    }

    es_ekf_t work = buf->slots[best_idx].ekf;

    /* Sequential sparse Bierman updates in NED (pz_ned = -pz_enu) */
    float y_x = gnss_x - work.x_nom.p[0];
    float y_y = gnss_y - work.x_nom.p[1];
    float y_z = (-gnss_z_enu) - work.x_nom.p[2];

    bool ux = ekf_bridge_bierman_scalar_update_sparse(
        &work, IDX_DP_X, y_x, R_gnss_xy, gate_thresh, nis_x_out
    );
    bool uy = ekf_bridge_bierman_scalar_update_sparse(
        &work, IDX_DP_Y, y_y, R_gnss_xy, gate_thresh, NULL
    );
    bool uz = ekf_bridge_bierman_scalar_update_sparse(
        &work, IDX_DP_Z, y_z, R_gnss_z, gate_thresh, NULL
    );

    if (!ux && !uy && !uz) {
        return false;
    }

    ekf_inject_and_reset(&work);

    /* Replay stored IMU + fast sensors (Baro, Mag) from best_idx forward to present */
    for (k = steps_back; k >= 0; --k) {
        int idx = (buf->head - 1 - k + EKF15_BUF_CAP) % EKF15_BUF_CAP;
        ekf15_hist_slot_t *slot = &buf->slots[idx];

        slot->ekf = work;
        step_predict_and_thornton(
            &work, slot->ax_enu, slot->ay_enu, slot->az_enu, slot->wz, slot->dt, noise
        );
        if (slot->baro_valid == 1) {
            float y_baro = (-slot->baro_z) - work.x_nom.p[2];
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &work, IDX_DP_Z, y_baro, R_baro, gate_thresh, NULL)) {
                ekf_inject_and_reset(&work);
            }
        }
        if (slot->mag_valid == 1) {
            float y_yaw = wrap_pi(slot->mag_yaw - quat_to_yaw(work.x_nom.q));
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &work, IDX_DTH_Z, y_yaw, R_mag, gate_thresh, NULL)) {
                ekf_inject_and_reset(&work);
            }
        }
    }

    *ekf_live = work;
    return true;
}


/* One full time-update cycle: Role 1 (ekf_predict) + Role 3 (Thornton MWGS). */
void step_predict_and_thornton(
    es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    const ekf_noise_t *noise
) {
    ekf_scalar_t acc_body[3], gyr_body[3];
    ekf_scalar_t R_q[9], a_unb[3], w_unb[3];
    ekf_phi_t phi;
    ekf_scalar_t qd[ERR_DIM];
    int i;

    csv_imu_to_body_ned(ekf->x_nom.q, ax_enu, ay_enu, az_enu, wz, acc_body, gyr_body);

    /* Capture pre-integration dynamics for Role 3 Thornton MWGS */
    ekf_quat_to_rot(ekf->x_nom.q, R_q);
    for (i = 0; i < 3; ++i) {
        a_unb[i] = acc_body[i] - ekf->x_nom.ba[i];
        w_unb[i] = gyr_body[i] - ekf->x_nom.bg[i];
    }

    /* Role 1: Nominal state integration, Phi_k, Qd */
    ekf_predict(ekf, acc_body, gyr_body, (ekf_scalar_t)dt, noise, &phi, qd);

    /* Role 3: Thornton MWGS covariance time update via ICD bridge */
    ekf_bridge_thornton_time_update(ekf, R_q, a_unb, w_unb, (ekf_scalar_t)dt, qd);
}