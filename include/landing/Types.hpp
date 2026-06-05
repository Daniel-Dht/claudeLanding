#pragma once

#include <Eigen/Dense>

namespace landing {

using Vec2 = Eigen::Vector2d;
using Vec3 = Eigen::Vector3d;
using Vec4 = Eigen::Vector4d;
using Mat2 = Eigen::Matrix2d;
using Mat3 = Eigen::Matrix3d;
using VecX = Eigen::VectorXd;
using MatX = Eigen::MatrixXd;

// Global tolerances (see plan: precision target 1e-7).
struct Tol {
  // Equidistance / "contact" gap tolerance.
  static constexpr double kContact = 1e-7;
  // Newton residual target for geometric queries and final polishing.
  static constexpr double kNewton = 1e-12;
  // Step size below which an iterative scheme is considered converged.
  static constexpr double kStep = 1e-9;
};

}  // namespace landing
