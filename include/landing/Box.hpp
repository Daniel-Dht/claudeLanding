#pragma once

#include <array>

#include "landing/Pose.hpp"
#include "landing/Types.hpp"

namespace landing {

// Axis-aligned box in its own local frame, centred on the gravity point G
// (uniform density => centroid == geometric centre == local origin).
//
// The 8 corners are the candidate contact features for the "box" shape. The
// architecture is intentionally corner-based but ready to be extended to
// edge/face contacts later (see plan, "Hors scope v1").
class Box {
 public:
  Box(double hx, double hy, double hz) : half_(hx, hy, hz) { buildCorners(); }
  explicit Box(const Vec3& halfExtents) : half_(halfExtents) { buildCorners(); }

  const Vec3& halfExtents() const { return half_; }

  // Local corner offsets relative to G (constant; do not depend on the pose).
  const std::array<Vec3, 8>& corners() const { return corners_; }

  // Corner positions in world coordinates for a given pose.
  std::array<Vec3, 8> worldCorners(const Pose& pose) const {
    std::array<Vec3, 8> out;
    for (int i = 0; i < 8; ++i) out[i] = pose.toWorld(corners_[i]);
    return out;
  }

 private:
  void buildCorners() {
    int k = 0;
    for (int sx = -1; sx <= 1; sx += 2)
      for (int sy = -1; sy <= 1; sy += 2)
        for (int sz = -1; sz <= 1; sz += 2)
          corners_[k++] =
              Vec3(sx * half_.x(), sy * half_.y(), sz * half_.z());
  }

  Vec3 half_;
  std::array<Vec3, 8> corners_;
};

}  // namespace landing
