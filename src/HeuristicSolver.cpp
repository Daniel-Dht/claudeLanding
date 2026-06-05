#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>

#include "landing/Geometry.hpp"
#include "landing/LandingSolver.hpp"
#include "landing/SolverDetail.hpp"

namespace landing {

// Phase A: the user's original fixed-point idea.
//   1. drop the box along D until the lowest corner touches;
//   2. take the 3 lowest-gap corners, build their support triangle;
//   3. rotate the box about G to align that triangle's normal with -D;
//   4. iterate until the 3 gaps are equal and the rotation step vanishes.
//
// Known to plateau above 1e-7 on curved surfaces (the 3-point plane is only a
// P1 approximation of a curved contact) -- this is the measured baseline.
LandingResult solveHeuristic(const Box& box, const Surface& surf,
                             const Pose& init, const LandingOptions& opt) {
  Pose pose = init;
  const Vec3 D = pose.D.normalized();
  pose.D = D;

  bool converged = false;
  int iter = 0;
  for (; iter < opt.maxIters; ++iter) {
    // ---- 1. drop so the lowest corner just touches ----
    const auto corners = box.worldCorners(pose);
    double minDrop = std::numeric_limits<double>::infinity();
    for (const Vec3& c : corners) {
      bool ok = false;
      const double d = rayDrop(c, D, surf, &ok);
      if (ok) minDrop = std::min(minDrop, d);
    }
    if (std::isfinite(minDrop)) pose.t += minDrop;

    // ---- 2. select the support set (corners near the lowest gap) ----
    // Using the whole support set (not exactly 3) keeps symmetric parts -- a box
    // resting on 4 equidistant corners -- from being tilted by an arbitrary
    // 3-of-4 choice.
    std::vector<Contact> contacts = computeContacts(box, surf, pose);
    double gLo = std::numeric_limits<double>::infinity();
    double gHi = -std::numeric_limits<double>::infinity();
    for (const Contact& c : contacts) {
      gLo = std::min(gLo, c.gap);
      gHi = std::max(gHi, c.gap);
    }
    const double band = std::max(1e-9, 0.25 * (gHi - gLo));

    // ---- 3. local surface normal under the support (oriented upward) ----
    // Average of the true surface normals over the support; this carries the
    // surface tilt (a flat box face has a horizontal corner triangle whatever
    // the slope, so corner positions alone would not).
    Vec3 nSurf = Vec3::Zero();
    double gSupLo = std::numeric_limits<double>::infinity();
    double gSupHi = -std::numeric_limits<double>::infinity();
    int nSup = 0;
    for (const Contact& c : contacts) {
      if (c.gap <= gLo + band) {
        nSurf += c.normal;
        gSupLo = std::min(gSupLo, c.gap);
        gSupHi = std::max(gSupHi, c.gap);
        ++nSup;
      }
    }
    if (nSup < 3 || nSurf.norm() < 1e-14) break;
    nSurf.normalize();
    if (nSurf.dot(-D) < 0.0) nSurf = -nSurf;

    // Box "up" face normal: the face normal most opposed to D (its opposite is
    // the contact face). We tilt the box so this matches the surface normal.
    Vec3 fUp = Vec3::Zero();
    double best = -2.0;
    for (int k = 0; k < 3; ++k)
      for (int s = -1; s <= 1; s += 2) {
        const Vec3 fn = pose.R * (s * Vec3::Unit(k));
        const double d = fn.dot(-D);
        if (d > best) { best = d; fUp = fn; }
      }

    // ---- 4. rotation about G aligning the contact face with the surface ----
    const Vec3 axis = fUp.cross(nSurf);
    const double sinA = axis.norm();
    const double cosA = std::clamp(fUp.dot(nSurf), -1.0, 1.0);
    const double angle = std::atan2(sinA, cosA);

    Vec3 w = Vec3::Zero();
    if (sinA > 1e-14) w = (axis / sinA) * angle;
    if (w.norm() > opt.trustRotation)  // trust-region clamp
      w *= opt.trustRotation / w.norm();
    pose.apply(w, 0.0);

    // ---- stop test: support gaps equidistant AND rotation vanished ----
    const double spread = gSupHi - gSupLo;
    if (spread < Tol::kContact && w.norm() < 1e-7) {
      converged = true;
      break;
    }
  }

  const std::vector<Contact> finalContacts = computeContacts(box, surf, pose);
  return detail::makeResult(finalContacts, pose, opt.contactBand, iter, converged);
}

}  // namespace landing
