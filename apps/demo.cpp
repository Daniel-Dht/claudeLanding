#include <array>
#include <cstdio>
#include <fstream>

#include "landing/Heightfield.hpp"
#include "landing/LandingSolver.hpp"

using namespace landing;

namespace {

void writeObj(const std::string& path, const Box& box, const Surface& surf,
              const Pose& pose) {
  std::ofstream o(path);
  o << "# landing demo: surface grid + landed box\n";

  // Surface grid.
  const int N = 40;
  const double lo = -2.0, hi = 2.0;
  for (int i = 0; i <= N; ++i)
    for (int j = 0; j <= N; ++j) {
      const double x = lo + (hi - lo) * i / N;
      const double y = lo + (hi - lo) * j / N;
      o << "v " << x << " " << y << " " << surf.height(x, y) << "\n";
    }
  auto vid = [&](int i, int j) { return 1 + i * (N + 1) + j; };
  for (int i = 0; i < N; ++i)
    for (int j = 0; j < N; ++j)
      o << "f " << vid(i, j) << " " << vid(i + 1, j) << " " << vid(i + 1, j + 1)
        << " " << vid(i, j + 1) << "\n";

  // Box corners (offset indices after the grid vertices).
  const int base = (N + 1) * (N + 1);
  const auto corners = box.worldCorners(pose);
  for (const Vec3& c : corners)
    o << "v " << c.x() << " " << c.y() << " " << c.z() << "\n";
  // Corner ordering from Box::buildCorners is (sx,sy,sz) with sz fastest.
  // Faces of the cube by corner index:
  const std::array<std::array<int, 4>, 6> faces = {{
      {0, 1, 3, 2}, {4, 6, 7, 5}, {0, 4, 5, 1},
      {2, 3, 7, 6}, {0, 2, 6, 4}, {1, 5, 7, 3},
  }};
  for (const auto& f : faces)
    o << "f " << base + f[0] + 1 << " " << base + f[1] + 1 << " "
      << base + f[2] + 1 << " " << base + f[3] + 1 << "\n";
}

void run(const char* name, const Box& box, const Surface& surf,
         const std::string& objPath) {
  Pose init;
  init.D = Vec3(0, 0, -1);
  init.G0 = Vec3(0, 0, 3);
  init.R = Mat3::Identity();

  LandingResult r = solveRobust(box, surf, init);
  std::printf("=== %s ===\n", name);
  std::printf("  converged   : %s\n", r.converged ? "yes" : "no");
  std::printf("  iterations  : %d\n", r.iterations);
  std::printf("  active cts  : %zu\n", r.contacts.size());
  std::printf("  max |gap|   : %.3e\n", r.maxGap);
  std::printf("  gap spread  : %.3e\n", r.gapSpread);
  std::printf("  stable      : %s\n", r.stable ? "yes" : "no");
  std::printf("  G height    : %.9f\n", r.pose.G().z());

  writeObj(objPath, box, surf, r.pose);
  std::printf("  wrote       : %s\n", objPath.c_str());
}

}  // namespace

int main() {
  Box box(0.5, 0.5, 0.5);

  TiltedPlane plane(0.1, 0.05, 0.0);
  run("box on tilted plane", box, plane, "landing_plane.obj");

  Bowl bowl(0.3, 0.0);
  run("box in bowl", box, bowl, "landing_bowl.obj");
  return 0;
}
