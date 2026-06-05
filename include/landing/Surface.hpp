#pragma once

#include "landing/Types.hpp"

namespace landing {

// A surface given as an analytic height field z = f(x, y).
//
//   X(u) = (u_x, u_y, f(u)),   u = (x, y)
//   X_x  = (1, 0, f_x),   X_y = (0, 1, f_y)
//   n    = normalize(X_x x X_y) = normalize(-f_x, -f_y, 1)   (outward, +z up)
//
// First and second derivatives are exact/analytic so that the closest-point
// and ray-drop Newton iterations reach the 1e-7 precision target without any
// tessellation noise.
class Surface {
 public:
  virtual ~Surface() = default;

  virtual double height(double x, double y) const = 0;     // f(x,y)
  virtual Vec2 gradient(double x, double y) const = 0;     // (f_x, f_y)
  virtual Mat2 hessian(double x, double y) const = 0;      // [[f_xx,f_xy],[f_xy,f_yy]]

  // Convenience: surface point and outward unit normal at parameter u.
  Vec3 point(const Vec2& u) const {
    return Vec3(u.x(), u.y(), height(u.x(), u.y()));
  }
  Vec3 normal(const Vec2& u) const {
    const Vec2 g = gradient(u.x(), u.y());
    return Vec3(-g.x(), -g.y(), 1.0).normalized();
  }
};

}  // namespace landing
