#include "meas_update.h"
#include "ekf_predict.h"
#include <math.h>
#include <string.h>
#include "ekf_types.h"
#include "ekf_algebra_bridge.h"

/* [UPDATE 2026-12-28 20:03 WIB]
 * Legacy 7-state Direct EKF prototype (STATE_DIM=7, 2D U[7][7], DelayBuffer_t)
 * removed; module now implements ICD 15-state ES-EKF (Role 2) using es_ekf_t. */

/* Helper: Wrap angle innovation to [-pi, pi] in O(1) deterministic ops */
float wrap_pi(float angle) {
    const float PI = 3.14159265f;
    const float TWO_PI = 6.28318530f;
    const float INV_TWO_PI = 0.15915494f;
    
    float q = floorf((angle+PI)*INV_TWO_PI);
    float wrapped = angle - q * TWO_PI;

    if (wrapped > PI) wrapped -= TWO_PI;
    if (wrapped < -PI) wrapped += TWO_PI;
    return wrapped; /* [UPDATE] safe boundary checking after wrapping */
}

/* -- PART 1 : ICD 15-State ES-EKF Error Injection & Reset ------------------ */

/* [UPDATE 2026-12-28 20:03 WIB]
 * Fixed compile bug in ekf_inject_and_reset(): fallback branch wrote to
 * read-only pointer `const ekf_scalar_t *q`; now writes to `ekf->x_nom.q`.
 * Also uses ekf_quat_mul() for Hamilton right perturbation and 2-iter
 * Newton-Raphson inverse-sqrt (no sqrtf in update loop per ICD I.4 #3). */
void ekf_inject_and_reset(es_ekf_t *ekf) {
    ekf_scalar_t dq[4], q_new[4];
    ekf_scalar_t norm2;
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

    /* Local / right perturbation Hamilton product: q_new = q_nom (x) dq */
    ekf_quat_mul(ekf->x_nom.q, dq, q_new);

    norm2 = q_new[0] * q_new[0] + q_new[1] * q_new[1] +
            q_new[2] * q_new[2] + q_new[3] * q_new[3];
    if (norm2 > (ekf_scalar_t)1e-12f) {
        ekf_scalar_t inv = (ekf_scalar_t)1.0f;
        inv = inv * ((ekf_scalar_t)1.5f - (ekf_scalar_t)0.5f * norm2 * inv * inv);
        inv = inv * ((ekf_scalar_t)1.5f - (ekf_scalar_t)0.5f * norm2 * inv * inv);

        for (i = 0; i < 4; i++) {
            ekf->x_nom.q[i] = q_new[i] * inv;
        }
    } else {
        ekf->x_nom.q[0] = (ekf_scalar_t)1.0f;
        ekf->x_nom.q[1] = (ekf_scalar_t)0.0f;
        ekf->x_nom.q[2] = (ekf_scalar_t)0.0f;
        ekf->x_nom.q[3] = (ekf_scalar_t)0.0f;
    }

    for (i = 0; i < ERR_DIM; i++) {
        ekf->dx[i] = (ekf_scalar_t)0.0f;
    }
}

void ekf15_buf_init(ekf15_delay_buf_t *buf) {
    buf->head = 0;
    buf->count = 0;
}

void ekf15_buf_push(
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
float quat_to_yaw(const ekf_scalar_t q[4]) {
    float w = q[0], x = q[1], y = q[2], z = q[3];
    return atan2f(2.0f * (w * z + x * y), 1.0f - 2.0f * (y * y + z * z));
}


/* Rewind to GNSS timestamp, apply sequential sparse Bierman updates (X, Y, Z),
 * inject error state & reset, and replay stored IMU + Baro + Mag frames to present. */
bool apply_delayed_gnss_15dof(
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


/* [UPDATE 2026-12-28 20:03 WIB]
 * Avoid duplicate ekf_quat_to_rot() call by computing R_q once and passing it
 * into csv_imu_to_body_ned_rot() and ekf_bridge_thornton_time_update(). */
static void csv_imu_to_body_ned_rot(
    const ekf_scalar_t R_b2n[9],
    float ax_enu, float ay_enu, float az_enu,
    float wz,
    ekf_scalar_t acc_body[3],
    ekf_scalar_t gyr_body[3]
) {
    ekf_scalar_t f_ned[3];

    f_ned[0] = (ekf_scalar_t)ax_enu;
    f_ned[1] = (ekf_scalar_t)ay_enu;
    f_ned[2] = (ekf_scalar_t)(-az_enu - EKF_GRAVITY);

    acc_body[0] = R_b2n[0] * f_ned[0] + R_b2n[3] * f_ned[1] + R_b2n[6] * f_ned[2];
    acc_body[1] = R_b2n[1] * f_ned[0] + R_b2n[4] * f_ned[1] + R_b2n[7] * f_ned[2];
    acc_body[2] = R_b2n[2] * f_ned[0] + R_b2n[5] * f_ned[1] + R_b2n[8] * f_ned[2];

    gyr_body[0] = (ekf_scalar_t)0.0f;
    gyr_body[1] = (ekf_scalar_t)0.0f;
    gyr_body[2] = (ekf_scalar_t)wz;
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

    /* Capture pre-integration rotation once for CSV adapter + Role 3 Thornton */
    ekf_quat_to_rot(ekf->x_nom.q, R_q);
    csv_imu_to_body_ned_rot(R_q, ax_enu, ay_enu, az_enu, wz, acc_body, gyr_body);

    for (i = 0; i < 3; ++i) {
        a_unb[i] = acc_body[i] - ekf->x_nom.ba[i];
        w_unb[i] = gyr_body[i] - ekf->x_nom.bg[i];
    }

    /* Role 1: Nominal state integration, Phi_k, Qd */
    ekf_predict(ekf, acc_body, gyr_body, (ekf_scalar_t)dt, noise, &phi, qd);

    /* Role 3: Thornton MWGS covariance time update via ICD bridge */
    ekf_bridge_thornton_time_update(ekf, R_q, a_unb, w_unb, (ekf_scalar_t)dt, qd);
}

/* [UPDATE 2026-12-28 20:03 WIB] Helper: check if 3D lever-arm vector is non-zero. */
static bool is_lever_arm_nonzero(const ekf_scalar_t lever_arm_b[3]) {
    if (!lever_arm_b) {
        return false;
    }
    return (lever_arm_b[0] != (ekf_scalar_t)0.0f ||
            lever_arm_b[1] != (ekf_scalar_t)0.0f ||
            lever_arm_b[2] != (ekf_scalar_t)0.0f);
}

/* [UPDATE 2026-12-28 20:03 WIB]
 * 3-Axis Magnetometer update (ICD Role 2 item 2D).
 * Timestamp note: call at magnetometer epoch using synchronized x_nom.q. */
bool ekf_update_mag_3axis(
    es_ekf_t *ekf,
    const ekf_scalar_t z_mag_b[3],
    const ekf_scalar_t m_ref_ned[3],
    const ekf_scalar_t R_mag[3],
    ekf_scalar_t gate_thresh,
    float nis_out[3]
) {
    ekf_scalar_t R_b2n[9], m_b[3], S_m[9];
    bool any_accepted = false;
    int r, c;

    if (nis_out) {
        nis_out[0] = -1.0f;
        nis_out[1] = -1.0f;
        nis_out[2] = -1.0f;
    }
    if (!ekf || !z_mag_b || !m_ref_ned || !R_mag) {
        return false;
    }

    ekf_quat_to_rot(ekf->x_nom.q, R_b2n);

    /* Predicted magnetic field in Body FRD: m_b = R(q)^T * m_ref_ned */
    m_b[0] = R_b2n[0] * m_ref_ned[0] + R_b2n[3] * m_ref_ned[1] + R_b2n[6] * m_ref_ned[2];
    m_b[1] = R_b2n[1] * m_ref_ned[0] + R_b2n[4] * m_ref_ned[1] + R_b2n[7] * m_ref_ned[2];
    m_b[2] = R_b2n[2] * m_ref_ned[0] + R_b2n[5] * m_ref_ned[1] + R_b2n[8] * m_ref_ned[2];

    /* Local perturbation Jacobian: H_mag = [0_3, 0_3, [m_b]_x, 0_3, 0_3] */
    ekf_skew(m_b, S_m);

    for (r = 0; r < 3; ++r) {
        ekf_scalar_t h_row[ERR_DIM] = {0};
        ekf_scalar_t y_tilde = z_mag_b[r] - m_b[r];
        float *nis_ptr = nis_out ? &nis_out[r] : NULL;

        for (c = 0; c < 3; ++c) {
            h_row[IDX_DTH_X + c] = S_m[3 * r + c];
        }
        if (ekf_bridge_bierman_scalar_update(
                ekf, h_row, y_tilde, R_mag[r], gate_thresh, nis_ptr)) {
            any_accepted = true;
        }
    }

    if (any_accepted) {
        ekf_inject_and_reset(ekf);
    }
    return any_accepted;
}

/* [UPDATE 2026-12-28 20:03 WIB]
 * GNSS Position update with lever-arm correction.
 * Timestamp note: evaluate on ekf state aligned to GNSS measurement timestamp
 * (after ring-buffer rewind if GNSS has 100-200 ms latency). */
bool ekf_update_gnss_pos_lever(
    es_ekf_t *ekf,
    const ekf_scalar_t z_pos_ned[3],
    const ekf_scalar_t lever_arm_b[3],
    const ekf_scalar_t R_pos[3],
    ekf_scalar_t gate_thresh,
    bool do_inject_reset,
    float nis_out[3]
) {
    bool any_accepted = false;
    int r, c, k;

    if (nis_out) {
        nis_out[0] = -1.0f;
        nis_out[1] = -1.0f;
        nis_out[2] = -1.0f;
    }
    if (!ekf || !z_pos_ned || !R_pos) {
        return false;
    }

    if (!is_lever_arm_nonzero(lever_arm_b)) {
        /* Fast sparse path when lever arm is zero: H_pos = [I_3, 0] */
        for (r = 0; r < 3; ++r) {
            ekf_scalar_t y_tilde = z_pos_ned[r] - ekf->x_nom.p[r];
            float *nis_ptr = nis_out ? &nis_out[r] : NULL;
            if (ekf_bridge_bierman_scalar_update_sparse(
                    ekf, (uint8_t)(IDX_DP_X + r), y_tilde, R_pos[r], gate_thresh, nis_ptr)) {
                any_accepted = true;
            }
        }
    } else {
        /* Full lever-arm path:
         *   h_pos(x) = p + R(q) * l^b
         *   H_pos    = [ I_3, 0_3, -R(q) * [l^b]_x, 0_3, 0_3 ] */
        ekf_scalar_t R_b2n[9], S_l[9], offset_n[3], H_dth[9];

        ekf_quat_to_rot(ekf->x_nom.q, R_b2n);
        ekf_skew(lever_arm_b, S_l);

        for (r = 0; r < 3; ++r) {
            offset_n[r] = R_b2n[3 * r + 0] * lever_arm_b[0] +
                          R_b2n[3 * r + 1] * lever_arm_b[1] +
                          R_b2n[3 * r + 2] * lever_arm_b[2];
            for (c = 0; c < 3; ++c) {
                ekf_scalar_t acc = (ekf_scalar_t)0.0f;
                for (k = 0; k < 3; ++k) {
                    acc += R_b2n[3 * r + k] * S_l[3 * k + c];
                }
                H_dth[3 * r + c] = -acc;
            }
        }

        for (r = 0; r < 3; ++r) {
            ekf_scalar_t h_row[ERR_DIM] = {0};
            ekf_scalar_t y_tilde = z_pos_ned[r] - (ekf->x_nom.p[r] + offset_n[r]);
            float *nis_ptr = nis_out ? &nis_out[r] : NULL;

            h_row[IDX_DP_X + r] = (ekf_scalar_t)1.0f;
            for (c = 0; c < 3; ++c) {
                h_row[IDX_DTH_X + c] = H_dth[3 * r + c];
            }
            if (ekf_bridge_bierman_scalar_update(
                    ekf, h_row, y_tilde, R_pos[r], gate_thresh, nis_ptr)) {
                any_accepted = true;
            }
        }
    }

    if (any_accepted && do_inject_reset) {
        ekf_inject_and_reset(ekf);
    }
    return any_accepted;
}

/* [UPDATE 2026-12-28 20:03 WIB]
 * GNSS Velocity update with lever-arm correction.
 * Timestamp note: evaluate on ekf state aligned to GNSS measurement timestamp
 * using gyr_body(t_meas) recorded at that same epoch. */
bool ekf_update_gnss_vel_lever(
    es_ekf_t *ekf,
    const ekf_scalar_t z_vel_ned[3],
    const ekf_scalar_t gyr_body[3],
    const ekf_scalar_t lever_arm_b[3],
    const ekf_scalar_t R_vel[3],
    ekf_scalar_t gate_thresh,
    bool do_inject_reset,
    float nis_out[3]
) {
    bool any_accepted = false;
    int r, c, k;

    if (nis_out) {
        nis_out[0] = -1.0f;
        nis_out[1] = -1.0f;
        nis_out[2] = -1.0f;
    }
    if (!ekf || !z_vel_ned || !R_vel) {
        return false;
    }

    if (!is_lever_arm_nonzero(lever_arm_b)) {
        /* Fast sparse path when lever arm is zero: H_vel = [0_3, I_3, 0] */
        for (r = 0; r < 3; ++r) {
            ekf_scalar_t y_tilde = z_vel_ned[r] - ekf->x_nom.v[r];
            float *nis_ptr = nis_out ? &nis_out[r] : NULL;
            if (ekf_bridge_bierman_scalar_update_sparse(
                    ekf, (uint8_t)(IDX_DV_X + r), y_tilde, R_vel[r], gate_thresh, nis_ptr)) {
                any_accepted = true;
            }
        }
    } else {
        /* Full lever-arm velocity path:
         *   w_unb    = gyr_body - bg
         *   h_vel(x) = v + R(q) * (w_unb x l^b)
         *   H_vel    = [ 0_3, I_3, -R(q)*[w_unb x l^b]_x, 0_3, +R(q)*[l^b]_x ] */
        ekf_scalar_t R_b2n[9], S_wl[9], S_l[9];
        ekf_scalar_t w_unb[3], w_cross_l[3], vel_off_n[3];
        ekf_scalar_t H_dth[9], H_dbg[9];

        ekf_quat_to_rot(ekf->x_nom.q, R_b2n);

        for (r = 0; r < 3; ++r) {
            ekf_scalar_t w_raw = gyr_body ? gyr_body[r] : (ekf_scalar_t)0.0f;
            w_unb[r] = w_raw - ekf->x_nom.bg[r];
        }

        w_cross_l[0] = w_unb[1] * lever_arm_b[2] - w_unb[2] * lever_arm_b[1];
        w_cross_l[1] = w_unb[2] * lever_arm_b[0] - w_unb[0] * lever_arm_b[2];
        w_cross_l[2] = w_unb[0] * lever_arm_b[1] - w_unb[1] * lever_arm_b[0];

        ekf_skew(w_cross_l, S_wl);
        ekf_skew(lever_arm_b, S_l);

        for (r = 0; r < 3; ++r) {
            vel_off_n[r] = R_b2n[3 * r + 0] * w_cross_l[0] +
                           R_b2n[3 * r + 1] * w_cross_l[1] +
                           R_b2n[3 * r + 2] * w_cross_l[2];
            for (c = 0; c < 3; ++c) {
                ekf_scalar_t acc_dth = (ekf_scalar_t)0.0f;
                ekf_scalar_t acc_dbg = (ekf_scalar_t)0.0f;
                for (k = 0; k < 3; ++k) {
                    acc_dth += R_b2n[3 * r + k] * S_wl[3 * k + c];
                    acc_dbg += R_b2n[3 * r + k] * S_l[3 * k + c];
                }
                H_dth[3 * r + c] = -acc_dth;
                H_dbg[3 * r + c] =  acc_dbg;
            }
        }

        for (r = 0; r < 3; ++r) {
            ekf_scalar_t h_row[ERR_DIM] = {0};
            ekf_scalar_t y_tilde = z_vel_ned[r] - (ekf->x_nom.v[r] + vel_off_n[r]);
            float *nis_ptr = nis_out ? &nis_out[r] : NULL;

            h_row[IDX_DV_X + r] = (ekf_scalar_t)1.0f;
            for (c = 0; c < 3; ++c) {
                h_row[IDX_DTH_X + c] = H_dth[3 * r + c];
                h_row[IDX_DBG_X + c] = H_dbg[3 * r + c];
            }
            if (ekf_bridge_bierman_scalar_update(
                    ekf, h_row, y_tilde, R_vel[r], gate_thresh, nis_ptr)) {
                any_accepted = true;
            }
        }
    }

    if (any_accepted && do_inject_reset) {
        ekf_inject_and_reset(ekf);
    }
    return any_accepted;
}
