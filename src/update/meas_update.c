#include "meas_update.h"
#include "ekf_predict.h"
#include "ekf_frame.h"
#include "ekf_types.h"
#include "ekf_algebra_bridge.h"
#include <math.h>
#include <string.h>

/* ============================================================================
 * Role 2: 15-State ES-EKF Scalar Measurement Update & Delayed-Aiding Module
 * Merged with Role 1 right-handed ENU->NED frame conversions (ekf_frame.h),
 * Role 1 -> Role 3 (phi, qd[12]) handoff, and Role 5 full soft-reset path.
 * ============================================================================ */

/* Helper: Wrap angle innovation to [-pi, pi] in O(1) deterministic ops.
 * Guards against NaN/Inf so hardware FSM never propagates invalid angles. */
float wrap_pi(float angle) {
    const float PI = 3.14159265f;
    const float TWO_PI = 6.28318530f;
    const float INV_TWO_PI = 0.15915494f;
    float q, wrapped;

    if (!isfinite((double)angle)) {
        return 0.0f;
    }

    q = floorf((angle + PI) * INV_TWO_PI);
    wrapped = angle - q * TWO_PI;

    if (wrapped > PI)  wrapped -= TWO_PI;
    if (wrapped < -PI) wrapped += TWO_PI;
    return wrapped;
}

/* ---- Full Soft-Reset / Init Path (Role 5 BRAM + AXI4-Lite) --------------- */

void ekf_system_reset_init(
    es_ekf_t *ekf,
    ekf15_delay_buf_t *buf,
    const ekf_scalar_t p0_ned[3],
    const ekf_scalar_t v0_ned[3],
    ekf_scalar_t yaw0_ned,
    const ekf_scalar_t d_init[ERR_DIM]
) {
    ekf_scalar_t d_default[ERR_DIM];
    const ekf_scalar_t *d_use = d_init;
    int k;

    if (ekf) {
        memset(ekf, 0, sizeof(*ekf));

        if (p0_ned) {
            ekf->x_nom.p[0] = p0_ned[0];
            ekf->x_nom.p[1] = p0_ned[1];
            ekf->x_nom.p[2] = p0_ned[2];
        }
        if (v0_ned) {
            ekf->x_nom.v[0] = v0_ned[0];
            ekf->x_nom.v[1] = v0_ned[1];
            ekf->x_nom.v[2] = v0_ned[2];
        }

        if (isfinite((double)yaw0_ned)) {
            ekf->x_nom.q[0] = cosf(0.5f * yaw0_ned);
            ekf->x_nom.q[1] = (ekf_scalar_t)0.0f;
            ekf->x_nom.q[2] = (ekf_scalar_t)0.0f;
            ekf->x_nom.q[3] = sinf(0.5f * yaw0_ned);
        } else {
            ekf->x_nom.q[0] = (ekf_scalar_t)1.0f;
            ekf->x_nom.q[1] = (ekf_scalar_t)0.0f;
            ekf->x_nom.q[2] = (ekf_scalar_t)0.0f;
            ekf->x_nom.q[3] = (ekf_scalar_t)0.0f;
        }

        if (!d_use) {
            for (k = 0; k < 3; ++k) {
                d_default[IDX_DP_X  + k] = EKF_P0_POS;
                d_default[IDX_DV_X  + k] = EKF_P0_VEL;
                d_default[IDX_DTH_X + k] = EKF_P0_ATT;
                d_default[IDX_DBA_X + k] = EKF_P0_BACC;
                d_default[IDX_DBG_X + k] = EKF_P0_BGYR;
            }
            d_use = d_default;
        }

        /* Delegate covariance & status reset into Role 3 IP Core */
        ekf_bridge_init_cov(ekf, d_use);
    }

    if (buf) {
        memset(buf, 0, sizeof(*buf));
        ekf15_buf_init(buf);
    }
}

/* -- PART 1 : ICD 15-State ES-EKF Error Injection & Reset ------------------ */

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
    if (isfinite((double)norm2) && norm2 > (ekf_scalar_t)1e-12f) {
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

/* Convert world-frame gravity-removed ENU accelerations & yaw rate from flight_input.csv into
 * body-frame (FRD) specific force & angular rate (right-handed, det = +1):
 *   a_ned    = ENU->NED(a_enu) = [ay_enu, ax_enu, -az_enu]
 *   f_ned    = a_ned - [0, 0, g]
 *   acc_body = R_n^b * f_ned = (R_b^n)^T * f_ned
 *   wz (about +z up, body FLU) -> FRD: sign flip */
static void csv_imu_to_body_ned(
    const ekf_scalar_t q[4],
    float ax_enu, float ay_enu, float az_enu,
    float wz,
    ekf_scalar_t acc_body[3],
    ekf_scalar_t gyr_body[3]
) {
    ekf_scalar_t R_b2n[9];
    ekf_scalar_t f_ned[3];
    const ekf_scalar_t a_enu[3] = { ax_enu, ay_enu, az_enu };
    const ekf_scalar_t w_flu[3] = { 0.0f, 0.0f, wz };

    ekf_quat_to_rot(q, R_b2n);

    ekf_enu_to_ned(a_enu, f_ned);
    f_ned[2] -= EKF_GRAVITY;

    acc_body[0] = R_b2n[0] * f_ned[0] + R_b2n[3] * f_ned[1] + R_b2n[6] * f_ned[2];
    acc_body[1] = R_b2n[1] * f_ned[0] + R_b2n[4] * f_ned[1] + R_b2n[7] * f_ned[2];
    acc_body[2] = R_b2n[2] * f_ned[0] + R_b2n[5] * f_ned[1] + R_b2n[8] * f_ned[2];

    ekf_flu_to_frd(w_flu, gyr_body);
}

/* One full time-update cycle: Role 1 (ekf_predict) + Role 3 (Thornton MWGS).
 * Returns false if ekf_predict rejected the sample (state unchanged, Thornton skipped). */
bool step_predict_and_thornton(
    es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    const ekf_noise_t *noise
) {
    ekf_scalar_t acc_body[3], gyr_body[3];
    ekf_phi_t phi;
    ekf_scalar_t qd[NOISE_DIM];

    csv_imu_to_body_ned(ekf->x_nom.q, ax_enu, ay_enu, az_enu, wz, acc_body, gyr_body);

    /* Role 1: dt check, nominal state integration, Phi_k and qd[12] (pre-integration state) */
    if (ekf_predict(ekf, acc_body, gyr_body, (ekf_scalar_t)dt, noise, &phi, qd) != EKF_PREDICT_OK) {
        return false;
    }

    /* Role 3: Thornton MWGS covariance time update with the same Phi_k and qd[12] */
    ekf_bridge_thornton_time_update(ekf, &phi, qd);
    return true;
}

/* Rewind to GNSS timestamp, apply sequential sparse Bierman updates (E, N, D),
 * inject error state & reset, and replay stored IMU + Baro + Mag frames to present. */
bool apply_delayed_gnss_15dof_ex(
    ekf15_delay_buf_t *buf,
    es_ekf_t *ekf_live,
    const ekf_noise_t *noise,
    float meas_ts_ms,
    float gnss_x, float gnss_y, float gnss_z_enu,
    float R_gnss_xy, float R_gnss_z,
    float R_baro, float R_mag,
    float gate_thresh,
    float *nis_x_out,
    int *replay_steps_out
) {
    int best_idx = -1;
    int steps_back = 0;
    float min_diff = 1e9f;
    int k;

    if (nis_x_out) *nis_x_out = -1.0f;
    if (replay_steps_out) *replay_steps_out = 0;
    if (!buf || !ekf_live || !noise || buf->count == 0) {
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

    /* Sequential sparse Bierman updates in NED: GNSS x is East (NED y), y is North (NED x) */
    {
        const ekf_scalar_t gnss_enu[3] = { gnss_x, gnss_y, gnss_z_enu };
        ekf_scalar_t gnss_ned[3];
        ekf_enu_to_ned(gnss_enu, gnss_ned);

        float y_e = gnss_ned[1] - work.x_nom.p[1];
        float y_n = gnss_ned[0] - work.x_nom.p[0];
        float y_d = gnss_ned[2] - work.x_nom.p[2];

        bool ux = ekf_bridge_bierman_scalar_update_sparse(
            &work, IDX_DP_Y, y_e, R_gnss_xy, gate_thresh, nis_x_out
        );
        bool uy = ekf_bridge_bierman_scalar_update_sparse(
            &work, IDX_DP_X, y_n, R_gnss_xy, gate_thresh, NULL
        );
        bool uz = ekf_bridge_bierman_scalar_update_sparse(
            &work, IDX_DP_Z, y_d, R_gnss_z, gate_thresh, NULL
        );

        if (!ux && !uy && !uz) {
            return false;
        }
    }

    ekf_inject_and_reset(&work);

    /* Replay stored IMU + fast sensors (Baro, Mag) from best_idx forward to present */
    for (k = steps_back; k >= 0; --k) {
        int idx = (buf->head - 1 - k + EKF15_BUF_CAP) % EKF15_BUF_CAP;
        ekf15_hist_slot_t *slot = &buf->slots[idx];

        slot->ekf = work;
        (void)step_predict_and_thornton(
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
            float y_yaw = wrap_pi(ekf_yaw_enu_to_ned(slot->mag_yaw) - quat_to_yaw(work.x_nom.q));
            if (ekf_bridge_bierman_scalar_update_sparse(
                    &work, IDX_DTH_Z, y_yaw, R_mag, gate_thresh, NULL)) {
                ekf_inject_and_reset(&work);
            }
        }
    }

    if (replay_steps_out) {
        *replay_steps_out = steps_back + 1;
    }
    *ekf_live = work;
    return true;
}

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
    return apply_delayed_gnss_15dof_ex(
        buf, ekf_live, noise,
        meas_ts_ms, gnss_x, gnss_y, gnss_z_enu,
        R_gnss_xy, R_gnss_z, R_baro, R_mag,
        gate_thresh, nis_x_out, NULL
    );
}

/* Helper: check if 3D lever-arm vector is non-zero. */
static bool is_lever_arm_nonzero(const ekf_scalar_t lever_arm_b[3]) {
    if (!lever_arm_b) {
        return false;
    }
    return (lever_arm_b[0] != (ekf_scalar_t)0.0f ||
            lever_arm_b[1] != (ekf_scalar_t)0.0f ||
            lever_arm_b[2] != (ekf_scalar_t)0.0f);
}

/* 3-Axis Magnetometer update (ICD Role 2 item 2D).
 * Includes near-zero norm and finiteness guards on z_mag_b and m_ref_ned. */
bool ekf_update_mag_3axis(
    es_ekf_t *ekf,
    const ekf_scalar_t z_mag_b[3],
    const ekf_scalar_t m_ref_ned[3],
    const ekf_scalar_t R_mag[3],
    ekf_scalar_t gate_thresh,
    float nis_out[3]
) {
    ekf_scalar_t R_b2n[9], m_b[3], S_m[9];
    ekf_scalar_t z_norm2, m_norm2;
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

    /* Guard against zero / degenerate / non-finite magnetic field vectors */
    z_norm2 = z_mag_b[0] * z_mag_b[0] + z_mag_b[1] * z_mag_b[1] + z_mag_b[2] * z_mag_b[2];
    m_norm2 = m_ref_ned[0] * m_ref_ned[0] + m_ref_ned[1] * m_ref_ned[1] + m_ref_ned[2] * m_ref_ned[2];
    if (!isfinite((double)z_norm2) || z_norm2 <= (ekf_scalar_t)1e-12f ||
        !isfinite((double)m_norm2) || m_norm2 <= (ekf_scalar_t)1e-12f) {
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

/* GNSS Position update with lever-arm correction. */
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

/* GNSS Velocity update with lever-arm correction. */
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
