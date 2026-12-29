"""
es_ekf_frame.py - Frame conversions from dataset (ENU / FLU) to the filter's NED / FRD.
Same functions as ../c/ekf_frame.h.

Every map is a proper rotation (determinant +1): it swaps and/or flips axes in pairs, so the frame
stays right-handed. Flipping ONE axis only (e.g. z -> -z) has determinant -1: the frame becomes
left-handed and the sign of every rotation (roll, pitch, yaw, wz) is wrong.

    world / navigation vectors (position, velocity, ground truth), or IMU data given in E-N-U axes
        -> enu_to_ned()
    IMU data in a body frame x forward, y left, z up (FLU)
        -> flu_to_frd()

Angular rates use the same function as accelerations: because the map is a rotation, a
pseudo-vector transforms like a vector (so wz changes sign together with z).
"""
import math

PI = math.pi

# Matrices (row-major), for documentation and tests
C_ENU_TO_NED = [0.0, 1.0, 0.0,
                1.0, 0.0, 0.0,
                0.0, 0.0, -1.0]
C_FLU_TO_FRD = [1.0, 0.0, 0.0,
                0.0, -1.0, 0.0,
                0.0, 0.0, -1.0]


def enu_to_ned(v):
    """ENU (x East, y North, z Up) -> NED (x North, y East, z Down): swap x and y, flip z."""
    return [v[1], v[0], -v[2]]


def flu_to_frd(v):
    """Body FLU (x forward, y left, z up) -> FRD (x forward, y right, z down): flip y and z."""
    return [v[0], -v[1], -v[2]]


def yaw_enu_to_ned(yaw_enu):
    """yaw_enu is counter-clockwise from East, yaw_ned is clockwise from North:
    yaw_ned = pi/2 - yaw_enu. Input in [-pi, pi]; the result is in [-pi, pi] after one wrap."""
    y = 0.5 * PI - yaw_enu
    if y > PI:
        y -= 2.0 * PI
    return y
