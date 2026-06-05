#pragma once

#include "landing/Contact.hpp"
#include "landing/Surface.hpp"
#include "landing/Types.hpp"

namespace landing {

// Distance to travel from p along unit direction D until hitting the surface.
//
// Solves the scalar root h(s) = (p + s*D).z - f((p+s*D).xy) = 0 by Newton.
// Returns the signed s (positive when the surface is "ahead" along D). The
// boolean out-param reports convergence.
double rayDrop(const Vec3& p, const Vec3& D, const Surface& surf,
               bool* ok = nullptr, int maxIter = 100);

// Closest-point projection of p onto the surface.
//
// Minimises phi(u) = 0.5 * ||p - X(u)||^2 via Newton on the orthogonality
// condition (p - X(u)) . X_u = 0, using the exact Hessian of the surface.
// Returns a fully populated Contact (foot, normal, signed gap, parameter).
Contact closestPoint(const Vec3& p, const Surface& surf, int feature = -1,
                     int maxIter = 100);

// Intersection of the line (origin G, direction D) with the plane of triangle
// (a, b, c); returns the barycentric coordinates (alpha, beta, gamma) of the
// intersection and whether it lies inside the triangle (within `eps`).
struct BaryHit {
  Vec3 bary = Vec3::Zero();
  bool inside = false;
  bool valid = false;  // false if the line is parallel to the triangle plane
};
BaryHit projectLineInTriangle(const Vec3& G, const Vec3& D, const Vec3& a,
                              const Vec3& b, const Vec3& c, double eps = 1e-9);

}  // namespace landing
