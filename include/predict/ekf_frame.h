/* ekf_frame.h - Frame conversions from dataset (ENU / FLU) to the filter's NED / FRD.
 *
 * Every map here is a proper rotation (determinant +1): it swaps and/or flips axes in pairs, so the
 * frame stays right-handed. Flipping ONE axis only (e.g. z -> -z) has determinant -1: the frame
 * becomes left-handed and the sign of every rotation (roll, pitch, yaw, wz) is wrong.
 *
 * Choose the function that matches the axes of the CSV columns:
 *   world / navigation vectors (position, velocity, ground truth), or IMU data given in
 *   E-N-U axes                      -> ekf_enu_to_ned()
 *   IMU data in a body frame
 *   x forward, y left, z up (FLU)   -> ekf_flu_to_frd()
 * Angular rates are converted with the same function as the accelerations: because the map is a
 * rotation, a pseudo-vector transforms like a vector (so wz changes sign together with z).
 *
 * No loops, no math.h: only moves and sign flips (free in hardware). */
#ifndef EKF_FRAME_H
#define EKF_FRAME_H

#include "ekf_types.h"

#define EKF_PI      ((ekf_scalar_t)3.14159265358979f)
#define EKF_HALF_PI ((ekf_scalar_t)1.57079632679490f)
#define EKF_TWO_PI  ((ekf_scalar_t)6.28318530717959f)

/* ENU (x East, y North, z Up) -> NED (x North, y East, z Down): swap x and y, flip z. */
static inline void ekf_enu_to_ned(const ekf_scalar_t enu[3], ekf_scalar_t ned[3])
{
    const ekf_scalar_t e = enu[0], n = enu[1], u = enu[2];   /* safe for in-place use */
    ned[0] = n;
    ned[1] = e;
    ned[2] = -u;
}

/* Body FLU (x forward, y left, z up) -> FRD (x forward, y right, z down): flip y and z. */
static inline void ekf_flu_to_frd(const ekf_scalar_t flu[3], ekf_scalar_t frd[3])
{
    const ekf_scalar_t f = flu[0], l = flu[1], u = flu[2];
    frd[0] = f;
    frd[1] = -l;
    frd[2] = -u;
}

/* Heading: yaw_enu is counter-clockwise from East, yaw_ned is clockwise from North:
 * yaw_ned = pi/2 - yaw_enu. Input in [-pi, pi]; the result is in [-pi, pi] after one wrap (no loop). */
static inline ekf_scalar_t ekf_yaw_enu_to_ned(ekf_scalar_t yaw_enu)
{
    ekf_scalar_t y = EKF_HALF_PI - yaw_enu;   /* in [-pi/2, 3pi/2] */
    if (y > EKF_PI) {
        y -= EKF_TWO_PI;
    }
    return y;
}

/* NED -> ENU. Both maps above are their own inverse; separate names keep the call sites readable. */
static inline void ekf_ned_to_enu(const ekf_scalar_t ned[3], ekf_scalar_t enu[3])
{
    ekf_enu_to_ned(ned, enu);
}

static inline ekf_scalar_t ekf_yaw_ned_to_enu(ekf_scalar_t yaw_ned)
{
    return ekf_yaw_enu_to_ned(yaw_ned);
}

#endif /* EKF_FRAME_H */
