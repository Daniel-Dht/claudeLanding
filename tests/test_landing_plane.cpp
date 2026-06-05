#include <cmath>

#include "landing/Heightfield.hpp"
#include "landing/LandingSolver.hpp"
#include "test_util.hpp"

using namespace landing;

// Box on a tilted plane: the rest pose is the bottom face flush on the plane,
// i.e. 4 coplanar corner contacts at gap 0 and the box z-axis aligned with the
// plane normal. Closed-form check of the orientation.
int main() {
  const double a = 0.1, b = 0.05, c = 0.0;
  TiltedPlane plane(a, b, c);
  Box box(0.5, 0.5, 0.5);

  Pose init;
  init.D = Vec3(0, 0, -1);
  init.G0 = Vec3(0, 0, 3);
  init.R = Mat3::Identity();

  const Vec3 nPlane = Vec3(-a, -b, 1.0).normalized();  // outward (up)

  // ---- Phase B (robust): high precision ----
  {
    LandingResult r = solveRobust(box, plane, init);
    CHECK(r.converged);
    CHECK(static_cast<int>(r.contacts.size()) == 4);
    CHECK(r.maxGap < 1e-9);
    CHECK(r.gapSpread < 1e-9);
    CHECK(r.stable);
    // Box local +z aligned with the plane normal (face flush).
    const Vec3 ez = r.pose.R * Vec3(0, 0, 1);
    CHECK(ez.dot(nPlane) > 1.0 - 1e-7);
    // Descended from the start.
    CHECK(r.pose.G().z() < init.G0.z());
  }

  // ---- Phase A (heuristic): baseline; flat surface so it also does well ----
  {
    LandingResult r = solveHeuristic(box, plane, init);
    CHECK(static_cast<int>(r.contacts.size()) >= 3);
    CHECK(r.maxGap < 1e-6);
    CHECK(r.stable);
    const Vec3 ez = r.pose.R * Vec3(0, 0, 1);
    CHECK(ez.dot(nPlane) > 1.0 - 1e-4);
  }

  return test::summary("test_landing_plane");
}
