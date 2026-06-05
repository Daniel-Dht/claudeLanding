#pragma once

#include <algorithm>
#include <cmath>

#include "landing/Types.hpp"

namespace landing {

// Skew-symmetric matrix [w]x such that [w]x * v == w.cross(v).
inline Mat3 skew(const Vec3& w) {
  Mat3 S;
  S << 0.0, -w.z(), w.y(),
       w.z(), 0.0, -w.x(),
      -w.y(), w.x(), 0.0;
  return S;
}

// Exponential map so(3) -> SO(3) (Rodrigues' formula). Numerically stable for
// small angles via series fallback.
inline Mat3 so3Exp(const Vec3& w) {
  const double theta = w.norm();
  if (theta < 1e-12) {
    // First-order: I + [w]x (series remainder is O(theta^2)).
    return Mat3::Identity() + skew(w);
  }
  const Vec3 axis = w / theta;
  const Mat3 K = skew(axis);
  return Mat3::Identity() + std::sin(theta) * K +
         (1.0 - std::cos(theta)) * (K * K);
}

// Logarithm map SO(3) -> so(3). Returns the rotation vector.
inline Vec3 so3Log(const Mat3& R) {
  const double c = std::clamp((R.trace() - 1.0) * 0.5, -1.0, 1.0);
  const double theta = std::acos(c);
  if (theta < 1e-12) {
    return Vec3(R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1)) * 0.5;
  }
  const double s = std::sin(theta);
  Vec3 w(R(2, 1) - R(1, 2), R(0, 2) - R(2, 0), R(1, 0) - R(0, 1));
  return w * (theta / (2.0 * s));
}

// Kinematic state of the shape: a rotation R about the gravity point G, and a
// scalar slide t of G along the (fixed, unit) landing direction D from G0.
//
//   G(t)    = G0 + t * D
//   p_world = G(t) + R * v_local
// where v_local is a point expressed relative to G in the shape's local frame.
struct Pose {
  Mat3 R = Mat3::Identity();
  double t = 0.0;
  Vec3 D = Vec3(0.0, 0.0, -1.0);  // unit landing direction
  Vec3 G0 = Vec3::Zero();         // initial gravity point

  Vec3 G() const { return G0 + t * D; }

  // Map a local offset (relative to G) to world coordinates.
  Vec3 toWorld(const Vec3& vLocal) const { return G() + R * vLocal; }

  // Apply an incremental rotation (about G) and slide.
  void apply(const Vec3& dTheta, double dt) {
    R = so3Exp(dTheta) * R;
    t += dt;
  }
};

}  // namespace landing
