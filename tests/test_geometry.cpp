#include <cmath>

#include "landing/Geometry.hpp"
#include "landing/Heightfield.hpp"
#include "test_util.hpp"

using namespace landing;

int main() {
  // ---- Tilted plane: closed-form closest point and ray drop ----
  {
    const double a = 0.1, b = -0.2, c = 0.3;
    TiltedPlane plane(a, b, c);
    const Vec3 p(0.5, 0.7, 2.0);
    const double planeZ = a * p.x() + b * p.y() + c;

    const double expectedGap =
        (p.z() - planeZ) / std::sqrt(1.0 + a * a + b * b);
    Contact ct = closestPoint(p, plane);
    CHECK_NEAR(ct.gap, expectedGap, 1e-12);
    CHECK(ct.gap > 0.0);  // p is above the plane
    // Foot point lies exactly on the surface.
    CHECK_NEAR(ct.foot.z(), plane.height(ct.foot.x(), ct.foot.y()), 1e-12);
    // Orthogonality residual.
    const Vec3 Xx(1, 0, a), Xy(0, 1, b);
    CHECK_NEAR((p - ct.foot).dot(Xx), 0.0, 1e-10);
    CHECK_NEAR((p - ct.foot).dot(Xy), 0.0, 1e-10);

    const Vec3 D(0, 0, -1);
    bool ok = false;
    const double s = rayDrop(p, D, plane, &ok);
    CHECK(ok);
    CHECK_NEAR(s, p.z() - planeZ, 1e-12);
  }

  // ---- Bowl: on-axis exact, off-axis orthogonality (Newton on curved patch) --
  {
    Bowl bowl(0.5, 0.0);
    Contact axis = closestPoint(Vec3(0, 0, 2.0), bowl);
    CHECK_NEAR(axis.foot.x(), 0.0, 1e-12);
    CHECK_NEAR(axis.foot.y(), 0.0, 1e-12);
    CHECK_NEAR(axis.gap, 2.0, 1e-12);

    const Vec3 p(0.3, 0.0, 2.0);
    Contact ct = closestPoint(p, bowl);
    CHECK_NEAR(ct.foot.z(), bowl.height(ct.foot.x(), ct.foot.y()), 1e-12);
    const Vec2 g = bowl.gradient(ct.foot.x(), ct.foot.y());
    const Vec3 Xx(1, 0, g.x()), Xy(0, 1, g.y());
    CHECK_NEAR((p - ct.foot).dot(Xx), 0.0, 1e-9);
    CHECK_NEAR((p - ct.foot).dot(Xy), 0.0, 1e-9);
    CHECK(ct.gap > 0.0);

    bool ok = false;
    const double s = rayDrop(p, Vec3(0, 0, -1), bowl, &ok);
    CHECK(ok);
    CHECK_NEAR(s, p.z() - bowl.height(p.x(), p.y()), 1e-12);
  }

  // ---- Line / triangle barycentric projection ----
  {
    const Vec3 A(0, 0, 0), B(1, 0, 0), C(0, 1, 0), D(0, 0, -1);
    BaryHit in = projectLineInTriangle(Vec3(0.2, 0.2, 1.0), D, A, B, C);
    CHECK(in.valid && in.inside);
    CHECK_NEAR(in.bary.x(), 0.6, 1e-12);
    CHECK_NEAR(in.bary.y(), 0.2, 1e-12);
    CHECK_NEAR(in.bary.z(), 0.2, 1e-12);

    BaryHit out = projectLineInTriangle(Vec3(0.8, 0.8, 1.0), D, A, B, C);
    CHECK(out.valid && !out.inside);
  }

  return test::summary("test_geometry");
}
