#ifndef MEAS_UPDATE_H
#define MEAS_UPDATE_H

#include <stdbool.h>
#include "ekf_types.h"

/* ============================================================================
 * Role 2: Scalar Measurement Update & Delayed-Aiding Module
 * - Preserves the original 7-state Direct EKF Bierman & Ring-Buffer API
 * - Provides ICD-aligned 15-state ES-EKF error injection & reset helper
 * ============================================================================ */


//temporarily kept for 7-state direct EKF
#define STATE_DIM 7
#define MAHALANOBIS_THRESH_1DOF 9.0f  /* 3-sigma gate (3^2 = 9.0) for 1D scalar measurement */
#define BUFFER_CAPACITY 32            /* Circular buffer depth for 100Hz IMU (up to 320 ms) */
#define EKF15_BUF_CAP 32

typedef enum {
    CH_GNSS_X = 0,
    CH_GNSS_Y,
    CH_GNSS_Z,
    CH_BARO_Z,
    CH_MAG_YAW
} SensorChannel_t;

// typedef struct {
//     float timestamp_ms;            /* Epoch timestamp of IMU propagation step */
//     float x[STATE_DIM];             /* Saved state snapshot */
//     float U[STATE_DIM][STATE_DIM]; /* Saved UD upper-triangular factor */
//     float D[STATE_DIM];            /* Saved UD diagonal factor */
//     float ax, ay, az;              /* Saved IMU acceleration input (for replay) */
//     float wz;                      /* Saved IMU yaw rate input (for replay) */
//     float dt;                      /* Time step delta_t (e.g., 0.01s for 100Hz) */
// } HistorySlot_t;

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


// typedef struct {
//     HistorySlot_t slots[BUFFER_CAPACITY];
//     int head;                      /* Next write index */
//     int count;                     /* Active stored history slots */
// } DelayBuffer_t;

/* ---- Original 7-state Direct EKF measurement update functions ------------ */

// void get_observation_model(
//     const float x[STATE_DIM],
//     SensorChannel_t channel,
//     float *h_x,
//     float H_row[STATE_DIM]
// );

float wrap_pi(float angle);

// void cov_to_ud(
//     const float P_in[STATE_DIM][STATE_DIM],
//     float U[STATE_DIM][STATE_DIM],
//     float D[STATE_DIM]
// );

// void ud_to_cov(
//     const float U[STATE_DIM][STATE_DIM],
//     const float D[STATE_DIM],
//     float P_out[STATE_DIM][STATE_DIM]
// );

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
// );

// void buffer_init(DelayBuffer_t *buf);

// void buffer_push(
//     DelayBuffer_t *buf,
//     float timestamp_ms,
//     const float x[STATE_DIM],
//     const float U[STATE_DIM][STATE_DIM],
//     const float D[STATE_DIM],
//     float ax, float ay, float az, float wz, float dt
// );

// void propagate_imu_step(
//     float x[STATE_DIM],
//     float U[STATE_DIM][STATE_DIM],
//     float D[STATE_DIM],
//     float ax, float ay, float az, float wz, float dt
// );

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
// );

/* ---- ICD 15-state ES-EKF Error Injection & Reset (Role 2, ICD item 3) ---- */

/* Injects error state dx[15] into nominal state x_nom[16]:
 *   p  += dp
 *   v  += dv
 *   q  = normalize(q (x) [1, 0.5*dth])
 *   ba += dba
 *   bg += dbg
 * and resets dx[0..14] = 0. */
void ekf_inject_and_reset(es_ekf_t *ekf);

static void ekf15_buf_init(ekf15_delay_buf_t *buf);

static void ekf15_buf_push(
    ekf15_delay_buf_t *buf,
    float timestamp_ms,
    const es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    int baro_valid, float baro_z,
    int mag_valid, float mag_yaw
);

/* Extract yaw [rad] from Hamilton scalar-first quaternion [qw, qx, qy, qz]. */
static float quat_to_yaw(const ekf_scalar_t q[4]);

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
// );

void step_predict_and_thornton(
    es_ekf_t *ekf,
    float ax_enu, float ay_enu, float az_enu,
    float wz, float dt,
    const ekf_noise_t *noise
);

#endif /* MEAS_UPDATE_H */
