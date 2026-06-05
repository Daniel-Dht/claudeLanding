#pragma once

#include "landing/Surface.hpp"
#include "landing/Types.hpp"

namespace landing {

// f(x,y) = a*x + b*y + c  (exact flat reference case).
class TiltedPlane : public Surface {
 public:
  TiltedPlane(double a, double b, double c) : a_(a), b_(b), c_(c) {}

  double height(double x, double y) const override { return a_ * x + b_ * y + c_; }
  Vec2 gradient(double, double) const override { return Vec2(a_, b_); }
  Mat2 hessian(double, double) const override { return Mat2::Zero(); }

 private:
  double a_, b_, c_;
};

// f(x,y) = z0 + k*(x^2 + y^2),  k > 0  => concave-up bowl.
// A box dropped along -z into the bowl rests symmetrically on its 4 bottom
// corners (equal gaps, G centred over the bowl axis): the well-posed curved
// test case for a corner-based contact model.
class Bowl : public Surface {
 public:
  Bowl(double k, double z0 = 0.0) : k_(k), z0_(z0) {}

  double height(double x, double y) const override {
    return z0_ + k_ * (x * x + y * y);
  }
  Vec2 gradient(double x, double y) const override {
    return Vec2(2.0 * k_ * x, 2.0 * k_ * y);
  }
  Mat2 hessian(double, double) const override {
    Mat2 H;
    H << 2.0 * k_, 0.0, 0.0, 2.0 * k_;
    return H;
  }

 private:
  double k_, z0_;
};

// f(x,y) = z0 - k*(x^2 + y^2),  k > 0  => concave-down dome.
// (Kept for experiments; a flat box face rests tangent at the apex, which is a
// face-interior contact rather than a corner contact.)
class Dome : public Surface {
 public:
  Dome(double k, double z0 = 0.0) : k_(k), z0_(z0) {}

  double height(double x, double y) const override {
    return z0_ - k_ * (x * x + y * y);
  }
  Vec2 gradient(double x, double y) const override {
    return Vec2(-2.0 * k_ * x, -2.0 * k_ * y);
  }
  Mat2 hessian(double, double) const override {
    Mat2 H;
    H << -2.0 * k_, 0.0, 0.0, -2.0 * k_;
    return H;
  }

 private:
  double k_, z0_;
};

// f(x,y) = k*(x^2 - y^2)  => saddle (non-convex patch, stress test for CPP).
class Saddle : public Surface {
 public:
  explicit Saddle(double k) : k_(k) {}

  double height(double x, double y) const override {
    return k_ * (x * x - y * y);
  }
  Vec2 gradient(double x, double y) const override {
    return Vec2(2.0 * k_ * x, -2.0 * k_ * y);
  }
  Mat2 hessian(double, double) const override {
    Mat2 H;
    H << 2.0 * k_, 0.0, 0.0, -2.0 * k_;
    return H;
  }

 private:
  double k_;
};

}  // namespace landing
