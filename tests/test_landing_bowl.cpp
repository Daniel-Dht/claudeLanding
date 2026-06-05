#include <cmath>

#include "landing/Heightfield.hpp"
#include "landing/LandingSolver.hpp"
#include "test_util.hpp"

using namespace landing;

// Box dropped along -z into a concave-up bowl. By symmetry it rests axis-aligned
// on its 4 bottom corners with equal gaps, G on the bowl axis. Closed-form:
//   corner.z = bowl(corner.xy)  =>  Gz - hz = k*(hx^2 + hy^2)
int main() {
  const double k = 0.3;
  Bowl bowl(k, 0.0);
  const double h = 0.5;
  Box box(h, h, h);

  Pose init;
  init.D = Vec3(0, 0, -1);
  init.G0 = Vec3(0, 0, 3);
  init.R = Mat3::Identity();

  const double expectedGz = h + k * (h * h + h * h);  // 0.5 + 0.3*0.5 = 0.65

  // ---- Phase B (robust): high precision, the precision-proving case ----
  {
    LandingResult r = solveRobust(box, bowl, init);
    CHECK(r.converged);
    CHECK(static_cast<int>(r.contacts.size()) == 4);
    CHECK(r.maxGap < 1e-9);
    CHECK(r.gapSpread < 1e-9);
    CHECK(r.stable);
    CHECK_NEAR(r.pose.G().z(), expectedGz, 1e-7);
    // Stays axis-aligned (z-axis vertical) up to the rotation-about-D gauge.
    const Vec3 ez = r.pose.R * Vec3(0, 0, 1);
    CHECK(ez.dot(Vec3(0, 0, 1)) > 1.0 - 1e-9);
  }

  // ---- Phase A (heuristic): converges by symmetry, lower precision bar ----
  {
    LandingResult r = solveHeuristic(box, bowl, init);
    CHECK(static_cast<int>(r.contacts.size()) >= 3);
    CHECK(r.maxGap < 1e-6);
    CHECK(r.stable);
  }

  return test::summary("test_landing_bowl");
}
