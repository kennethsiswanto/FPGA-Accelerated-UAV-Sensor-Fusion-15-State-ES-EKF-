#ifndef MEAS_UPDATE_H
#define MEAS_UPDATE_H

#include <stdbool.h>
#include "ekf_types.h"
#include "ekf_predict.h"

/* [UPDATE 2026-12-28 20:03 WIB]
 * Role 2: 15-State ES-EKF Scalar Measurement Update & Delayed-Aiding Module
 * - ICD-aligned 15-state error injection & reset (Hamilton product + Newton-Raphson)
 * - 15-DOF delayed GNSS circular rewind/replay buffer
 * - 3-axis Magnetometer Jacobian update, GNSS Position & Velocity with lever-arm
 * ============================================================================ */

#define MAHALANOBIS_THRESH_1DOF 9.0f  /* 3-sigma gate (3^2 = 9.0) for 1D scalar measurement */
#define EKF15_BUF_CAP 32              /* Circular buffer depth for 100Hz IMU (up to 320 ms) */

typedef struct {
    float timestamp_ms;
    es_ekf_t ekf;
    float ax_enu, ay_enu, az_enu;
    float wz;
    float dt;
    int baro_valid;
    float baro_z;
    int mag_valid;
    float mag_yaw;
} ekf15_hist_slot_t;

typedef struct {
    ekf15_hist_slot_t slots[EKF15_BUF_CAP];
    int head;
    int count;
} ekf15_delay_buf_t;

/* ---- Angle & Quaternion Helpers ------------------------------------------ */

float wrap_pi(float angle);

/* Extract yaw [rad] from Hamilton scalar-first quaternion [qw, qx, qy, qz]. */
float quat_to_yaw(const ekf_scalar_t q[4]);

/* ---- ICD 15-State ES-EKF Error Injection & Reset (Role 2, ICD item 3) ---- */

/* [UPDATE 2026-12-28 20:03 WIB]
 * Injects error state dx[15] into nominal state x_nom[16]:
 *   p  += dp,  v += dv,  ba += dba,  bg += dbg
 *   q   = normalize(q (x) [1, 0.5*dth]) via 2-iter Newton-Raphson (no sqrtf)
 * Falls back to identity quaternion [1,0,0,0] on degenerate norm, then resets
 * dx[0..14] = 0. */
void ekf_inject_and_reset(es_ekf_t *ekf);

/* ---- ICD 15-State Sensor Observation Updates (Role 2 -> Role 3 Bridge) --- */

/* [UPDATE 2026-12-28 20:03 WIB] 3-Axis Magnetometer update (ICD Role 2 item 2D).
 * Timestamp note: evaluated at current IMU/mag epoch using x_nom.q(t_mag).
 * Model (Body FRD): h_mag(x) = R(q)^T * m_ref_ned
 * Jacobian (3x15):  H_mag    = [ 0_3, 0_3, [R(q)^T * m_ref_ned]_x, 0_3, 0_3 ]
 * z_mag_b & m_ref_ned must share consistent units (e.g. unit vectors or uT).
 * Calls ekf_inject_and_reset() once if any axis passes Mahalanobis gating. */
bool ekf_update_mag_3axis(
    es_ekf_t *ekf,
    const ekf_scalar_t z_mag_b[3],
    const ekf_scalar_t m_ref_ned[3],
    const ekf_scalar_t R_mag[3],
    ekf_scalar_t gate_thresh,
    float nis_out[3]
);

/* [UPDATE 2026-12-28 20:03 WIB] GNSS Position update with lever-arm correction.
 * Timestamp note: must be evaluated at the GNSS measurement timestamp (t_meas);
 * for delayed GNSS (100-200 ms), rewind ekf state to t_meas first so x_nom.p
 * and x_nom.q correspond to t_meas before replaying IMU forward to present.
 * Model (NED):     h_pos(x) = p + R(q) * lever_arm_b
 * Jacobian (3x15): H_pos    = [ I_3, 0_3, -R(q) * [lever_arm_b]_x, 0_3, 0_3 ]
 * If lever_arm_b == NULL or [0,0,0], uses fast sparse Bierman update.
 * Set do_inject_reset = false when chaining Pos + Vel in one GNSS epoch. */
bool ekf_update_gnss_pos_lever(
    es_ekf_t *ekf,
    const ekf_scalar_t z_pos_ned[3],
    const ekf_scalar_t lever_arm_b[3],
    const ekf_scalar_t R_pos[3],
    ekf_scalar_t gate_thresh,
    bool do_inject_reset,
    float nis_out[3]
);

/* [UPDATE 2026-12-28 20:03 WIB] GNSS Velocity update with lever-arm correction.
 * Timestamp note: must be evaluated at the GNSS measurement timestamp (t_meas)
 * using gyr_body(t_meas) from that same epoch (w_unb = gyr_body - x_nom.bg).
 * Model (NED):     h_vel(x) = v + R(q) * (w_unb x lever_arm_b)
 * Jacobian (3x15): H_vel    = [ 0_3, I_3, -R(q)*[w_unb x l^b]_x, 0_3, +R(q)*[l^b]_x ]
 * If lever_arm_b == NULL or [0,0,0], uses fast sparse Bierman update.
 * Set do_inject_reset = true when standalone or as final channel of Pos+Vel. */
bool ekf_update_gnss_vel_lever(
    es_ekf_t *ekf,
    const ekf_scalar_t z_vel_ned[3],
    const ekf_scalar_t gyr_body[3],
    const ekf_scalar_t lever_arm_b[3],
    const ekf_scalar_t R_vel[3],
    ekf_scalar_t gate_thresh,
    bool do_inject_reset,
    float nis_out[3]
);

/* ---- 15-DOF Delayed-Aiding Ring Buffer & Pipeline Step ------------------- */

void ekf15_buf_init(ekf15_delay_buf_t *buf);

void ekf15_buf_push(
    ekf15_delay_buf_t *buf,
    float timestamp_ms,
    const es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    int baro_valid, float baro_z,
    int mag_valid, float mag_yaw
);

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
);

void step_predict_and_thornton(
    es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    const ekf_noise_t *noise
);

#endif /* MEAS_UPDATE_H */
