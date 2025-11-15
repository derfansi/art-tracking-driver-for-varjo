#pragma once
#include <array>
#include <algorithm>
#include <cmath>
#include "PoseType.h"

namespace posemath {

    constexpr double kPI = 3.14159265358979323846;

    inline std::array<double, 4> slerpQ(const std::array<double, 4>& a, const std::array<double, 4>& b, double t) {
        double aw = a[0], ax = a[1], ay = a[2], az = a[3];
        double bw = b[0], bx = b[1], by = b[2], bz = b[3];
        double cosom = aw * bw + ax * bx + ay * by + az * bz;
        std::array<double, 4> bb = (cosom < 0) ? std::array<double, 4>{-bw, -bx, -by, -bz} : b;
        if (cosom < 0) cosom = -cosom;
        double scale0, scale1;
        if ((1.0 - cosom) > 1e-6) {
            double omega = std::acos(cosom);
            double sinom = std::sin(omega);
            scale0 = std::sin((1.0 - t) * omega) / sinom;
            scale1 = std::sin(t * omega) / sinom;
        }
        else { 
            scale0 = 1.0 - t; 
            scale1 = t; 
        }
        return q_normalize({ scale0 * aw + scale1 * bb[0],
                             scale0 * ax + scale1 * bb[1],
                             scale0 * ay + scale1 * bb[2],
                             scale0 * az + scale1 * bb[3] });
    }

    inline std::array<double, 3> lerpP(const std::array<double, 3>& a, const std::array<double, 3>& b, double t) {
        return { a[0] + (b[0] - a[0]) * t,
                 a[1] + (b[1] - a[1]) * t,
                 a[2] + (b[2] - a[2]) * t };
    }

    inline std::array<double, 4> qMul(const std::array<double, 4>& A, const std::array<double, 4>& B) {
        return {
            A[0] * B[0] - A[1] * B[1] - A[2] * B[2] - A[3] * B[3],
            A[0] * B[1] + A[1] * B[0] + A[2] * B[3] - A[3] * B[2],
            A[0] * B[2] - A[1] * B[3] + A[2] * B[0] + A[3] * B[1],
            A[0] * B[3] + A[1] * B[2] - A[2] * B[1] + A[3] * B[0]
        };
    }

    inline std::array<double, 4> qConj(const std::array<double, 4>& q) {
        return { q[0], -q[1], -q[2], -q[3] };
    }

    inline std::array<double, 3> qLog(const std::array<double, 4>& q) {
        const double w = q[0], x = q[1], y = q[2], z = q[3];
        const double vnorm = std::sqrt(x * x + y * y + z * z);
        if (vnorm < 1e-12) return { 0,0,0 };
        const double theta = std::atan2(vnorm, w);
        const double s = theta / vnorm;
        return { x * s, y * s, z * s };
    }

    inline std::array<double, 4> qExp(const std::array<double, 3>& v) {
        const double a = std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
        if (a < 1e-12) return { 1,0,0,0 };
        const double sa = std::sin(a) / a;
        return { std::cos(a), v[0] * sa, v[1] * sa, v[2] * sa };
    }

    inline std::array<double, 3> angVelBetween(const std::array<double, 4>& q0, const std::array<double, 4>& q1, double dt) {
        if (dt <= 1e-6) return { 0,0,0 };
        auto qi = qConj(q0);
        auto dq = qMul(qi, q1);
        const double dw = std::clamp(dq[0], -1.0, 1.0);
        double angle = 2.0 * std::acos(dw);
        if (angle > kPI) angle -= 2.0 * kPI;
        const double s = std::sqrt(std::max(1e-12, 1.0 - dw * dw));
        double ax = (s > 0) ? dq[1] / s : 0;
        double ay = (s > 0) ? dq[2] / s : 0;
        double az = (s > 0) ? dq[3] / s : 0;
        return { ax * (angle / dt), ay * (angle / dt), az * (angle / dt) };
    }

    inline double vecLen3(const std::array<double, 3>& v) {
        return std::sqrt(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    }
    inline std::array<double, 3> clampMagnitude(const std::array<double, 3>& v, double maxLen) {
        if (maxLen <= 0.0) return v;
        const double len = vecLen3(v);
        if (len <= maxLen || len <= 1e-12) return v;
        const double s = maxLen / len;
        return { v[0] * s, v[1] * s, v[2] * s };
    }
}