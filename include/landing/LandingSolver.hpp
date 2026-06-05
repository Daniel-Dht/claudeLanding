#pragma once

#include <vector>

#include "landing/Box.hpp"
#include "landing/Contact.hpp"
#include "landing/Pose.hpp"
#include "landing/Surface.hpp"
#include "landing/Types.hpp"

namespace landing {

enum class Method { kHeuristic, kRobust };

struct LandingOptions {
  int maxIters = 200;
  double trustRotation = 0.2;     // Delta: max |dTheta| per LP step (rad)
  double trustTranslation = 1.0;  // max |dt| per LP step (length units)
  double contactBand = 1e-6;      // |gap| <= band  => contact is "active"
  int newtonIters = 50;           // Phase-B polishing iterations
};

struct LandingResult {
  Pose pose;
  std::vector<Contact> contacts;  // active contacts at the solution
  double maxGap = 0.0;            // max |gap| over active contacts (residual)
  double gapSpread = 0.0;         // max-min gap over active set (equidistance)
  int iterations = 0;
  bool converged = false;
  bool stable = false;            // stability certificate satisfied
};

// Resolve all 8 box corners against the surface for the given pose.
std::vector<Contact> computeContacts(const Box& box, const Surface& surf,
                                     const Pose& pose);

// Stability certificate: does there exist lambda_i >= 0 over the active
// contacts with sum lambda_i (n_i . D) = -1 and sum lambda_i ((p_i-G) x n_i)=0?
// (Equivalently: the projection of G along D lies in the support polygon, with
// the true surface normals.)
bool isStable(const std::vector<Contact>& active, const Vec3& G, const Vec3& D);

// Phase A: ray-drop / triangle-normal fixed-point iteration (baseline).
LandingResult solveHeuristic(const Box& box, const Surface& surf,
                             const Pose& init, const LandingOptions& opt = {});

// Phase B: per-iteration LP descent + final Newton polishing (precise).
LandingResult solveRobust(const Box& box, const Surface& surf, const Pose& init,
                          const LandingOptions& opt = {});

// Dispatch helper.
LandingResult landBox(const Box& box, const Surface& surf, const Pose& init,
                      Method method, const LandingOptions& opt = {});

}  // namespace landing
