#pragma once

#include "landing/Types.hpp"

namespace landing {

// One candidate contact between a shape feature (here: a box corner) and the
// surface, resolved by closest-point projection (CPP).
struct Contact {
  int feature = -1;     // index of the shape feature (corner index for a box)
  Vec3 point = Vec3::Zero();   // world position of the shape feature p_i
  Vec3 foot = Vec3::Zero();    // closest point q_i on the surface
  Vec3 normal = Vec3::Zero();  // outward unit surface normal n_i at q_i
  Vec2 param = Vec2::Zero();   // surface parameter u_i of the foot point
  double gap = 0.0;            // signed gap g_i (>0 separated, <0 penetrating)
};

}  // namespace landing
