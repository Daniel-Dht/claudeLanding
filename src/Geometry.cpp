#include "landing/Geometry.hpp"

#include <cmath>

namespace landing {

double rayDrop(const Vec3& p, const Vec3& D, const Surface& surf, bool* ok,
               int maxIter) {
  double s = 0.0;
  bool converged = false;
  for (int it = 0; it < maxIter; ++it) {
    const double x = p.x() + s * D.x();
    const double y = p.y() + s * D.y();
    const double h = (p.z() + s * D.z()) - surf.height(x, y);
    const Vec2 g = surf.gradient(x, y);
    const double dh = D.z() - (g.x() * D.x() + g.y() * D.y());
    if (std::abs(h) <= Tol::kNewton) {
      converged = true;
      break;
    }
    if (std::abs(dh) < 1e-30) break;  // direction tangent to surface
    s -= h / dh;
  }
  if (ok) *ok = converged;
  return s;
}

Contact closestPoint(const Vec3& p, const Surface& surf, int feature,
                     int maxIter) {
  Vec2 u(p.x(), p.y());  // good initial guess for a mild height field
  for (int it = 0; it < maxIter; ++it) {
    const double fx_ = u.x(), fy_ = u.y();
    const Vec2 grad = surf.gradient(fx_, fy_);
    const Mat2 H = surf.hessian(fx_, fy_);

    const Vec3 X(u.x(), u.y(), surf.height(fx_, fy_));
    const Vec3 Xx(1.0, 0.0, grad.x());
    const Vec3 Xy(0.0, 1.0, grad.y());
    const Vec3 r = p - X;

    // g(u) = (Xx . r, Xy . r) = 0.
    Vec2 g(Xx.dot(r), Xy.dot(r));
    if (g.norm() <= Tol::kNewton) break;

    // Second derivatives of X live only in the z component.
    const Vec3 Xxx(0.0, 0.0, H(0, 0));
    const Vec3 Xxy(0.0, 0.0, H(0, 1));
    const Vec3 Xyy(0.0, 0.0, H(1, 1));

    Mat2 J;
    J(0, 0) = Xxx.dot(r) - Xx.dot(Xx);
    J(0, 1) = Xxy.dot(r) - Xx.dot(Xy);
    J(1, 0) = Xxy.dot(r) - Xy.dot(Xx);
    J(1, 1) = Xyy.dot(r) - Xy.dot(Xy);

    const Vec2 du = J.fullPivLu().solve(-g);
    u += du;
    if (du.norm() <= Tol::kNewton) break;
  }

  Contact c;
  c.feature = feature;
  c.point = p;
  c.param = u;
  c.foot = surf.point(u);
  c.normal = surf.normal(u);
  const Vec3 d = p - c.foot;
  const double sign = (d.dot(c.normal) >= 0.0) ? 1.0 : -1.0;
  c.gap = sign * d.norm();
  return c;
}

BaryHit projectLineInTriangle(const Vec3& G, const Vec3& D, const Vec3& a,
                              const Vec3& b, const Vec3& c, double eps) {
  BaryHit out;
  const Vec3 e1 = b - a;
  const Vec3 e2 = c - a;
  const Vec3 nTri = e1.cross(e2);
  const double denom = D.dot(nTri);
  if (std::abs(denom) < 1e-30) return out;  // line parallel to plane
  out.valid = true;

  const double s = (a - G).dot(nTri) / denom;
  const Vec3 hit = G + s * D;

  // Barycentric coordinates of `hit` in triangle (a,b,c).
  const Vec3 v = hit - a;
  const double d00 = e1.dot(e1);
  const double d01 = e1.dot(e2);
  const double d11 = e2.dot(e2);
  const double d20 = v.dot(e1);
  const double d21 = v.dot(e2);
  const double det = d00 * d11 - d01 * d01;
  if (std::abs(det) < 1e-30) return out;
  const double beta = (d11 * d20 - d01 * d21) / det;
  const double gamma = (d00 * d21 - d01 * d20) / det;
  const double alpha = 1.0 - beta - gamma;

  out.bary = Vec3(alpha, beta, gamma);
  out.inside = (alpha >= -eps) && (beta >= -eps) && (gamma >= -eps);
  return out;
}

}  // namespace landing
