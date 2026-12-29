#ifndef MEAS_UPDATE_H
#define MEAS_UPDATE_H

#include <stdbool.h>
#include "ekf_types.h"
#include "ekf_predict.h"

/* ============================================================================
 * Role 2: 15-State ES-EKF Scalar Measurement Update & Delayed-Aiding Module
 * - ICD-aligned 15-state error injection & reset (Hamilton product + Newton-Raphson)
 * - 15-DOF delayed GNSS circular rewind/replay buffer (right-handed ENU -> NED)
 * - 3-axis Magnetometer Jacobian update, GNSS Position & Velocity with lever-arm
 * - Full soft-reset / reset_init path (Role 5 BRAM & AXI4-Lite readiness)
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

/* Wrap angle to [-pi, pi] in O(1) deterministic ops; returns 0.0f on NaN/Inf. */
float wrap_pi(float angle);

/* Extract yaw [rad] from Hamilton scalar-first quaternion [qw, qx, qy, qz]. */
float quat_to_yaw(const ekf_scalar_t q[4]);

/* ---- Full Soft-Reset / Init Path (Role 5 BRAM + AXI4-Lite) --------------- */

/* Resets entire filter state (x_nom, dx, U=I, D=d_init), circular buffer
 * (head=0, count=0, zeroed slots), and Role 3 clamp status registers.
 * If d_init == NULL, uses baseline EKF_P0_* values from ekf_predict.h. */
void ekf_system_reset_init(
    es_ekf_t *ekf,
    ekf15_delay_buf_t *buf,
    const ekf_scalar_t p0_ned[3],
    const ekf_scalar_t v0_ned[3],
    ekf_scalar_t yaw0_ned,
    const ekf_scalar_t d_init[ERR_DIM]
);

/* ---- ICD 15-State ES-EKF Error Injection & Reset (Role 2, ICD item 3) ---- */

/* Injects error state dx[15] into nominal state x_nom[16]:
 *   p  += dp,  v += dv,  ba += dba,  bg += dbg
 *   q   = normalize(q (x) [1, 0.5*dth]) via 2-iter Newton-Raphson (no sqrtf)
 * Falls back to identity quaternion [1,0,0,0] on degenerate norm, then resets
 * dx[0..14] = 0. */
void ekf_inject_and_reset(es_ekf_t *ekf);

/* ---- ICD 15-State Sensor Observation Updates (Role 2 -> Role 3 Bridge) --- */

/* 3-Axis Magnetometer update (ICD Role 2 item 2D).
 * Model (Body FRD): h_mag(x) = R(q)^T * m_ref_ned
 * Jacobian (3x15):  H_mag    = [ 0_3, 0_3, [R(q)^T * m_ref_ned]_x, 0_3, 0_3 ]
 * Rejects degenerate/near-zero/non-finite z_mag_b or m_ref_ned vectors.
 * Calls ekf_inject_and_reset() once if any axis passes Mahalanobis gating. */
bool ekf_update_mag_3axis(
    es_ekf_t *ekf,
    const ekf_scalar_t z_mag_b[3],
    const ekf_scalar_t m_ref_ned[3],
    const ekf_scalar_t R_mag[3],
    ekf_scalar_t gate_thresh,
    float nis_out[3]
);

/* GNSS Position update with lever-arm correction.
 * Model (NED):     h_pos(x) = p + R(q) * lever_arm_b
 * Jacobian (3x15): H_pos    = [ I_3, 0_3, -R(q) * [lever_arm_b]_x, 0_3, 0_3 ]
 * If lever_arm_b == NULL or [0,0,0], uses fast sparse Bierman update. */
bool ekf_update_gnss_pos_lever(
    es_ekf_t *ekf,
    const ekf_scalar_t z_pos_ned[3],
    const ekf_scalar_t lever_arm_b[3],
    const ekf_scalar_t R_pos[3],
    ekf_scalar_t gate_thresh,
    bool do_inject_reset,
    float nis_out[3]
);

/* GNSS Velocity update with lever-arm correction.
 * Model (NED):     h_vel(x) = v + R(q) * (w_unb x lever_arm_b)
 * Jacobian (3x15): H_vel    = [ 0_3, I_3, -R(q)*[w_unb x l^b]_x, 0_3, +R(q)*[l^b]_x ]
 * If lever_arm_b == NULL or [0,0,0], uses fast sparse Bierman update. */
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

/* Delayed GNSS rewind/replay update with optional replay step counter output
 * (used by Role 5 worst-case latency evaluation). */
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

/* One full time-update cycle: Role 1 (ekf_predict) + Role 3 (Thornton MWGS).
 * Uses right-handed ENU->NED & FLU->FRD conversion (ekf_frame.h).
 * Returns false if ekf_predict rejected the sample (state unchanged, Thornton skipped). */
bool step_predict_and_thornton(
    es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    const ekf_noise_t *noise
);

#endif /* MEAS_UPDATE_H */
