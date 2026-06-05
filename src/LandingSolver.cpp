#include "landing/LandingSolver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

#include "landing/Geometry.hpp"
#include "landing/Lp.hpp"
#include "landing/SolverDetail.hpp"

namespace landing {

std::vector<Contact> computeContacts(const Box& box, const Surface& surf,
                                     const Pose& pose) {
  std::vector<Contact> out;
  out.reserve(8);
  const auto corners = box.worldCorners(pose);
  for (int i = 0; i < 8; ++i) out.push_back(closestPoint(corners[i], surf, i));
  return out;
}

bool isStable(const std::vector<Contact>& active, const Vec3& G,
              const Vec3& D) {
  const int k = static_cast<int>(active.size());
  if (k < 3) return false;

  // Build M (4 x k): row 0 = n_i . D, rows 1..3 = (p_i - G) x n_i.
  // Seek lambda >= 0 with M lambda = (-1, 0, 0, 0).
  MatX M(4, k);
  for (int j = 0; j < k; ++j) {
    const Vec3 m = (active[j].point - G).cross(active[j].normal);
    M(0, j) = active[j].normal.dot(D);
    M(1, j) = m.x();
    M(2, j) = m.y();
    M(3, j) = m.z();
  }
  Vec4 rhs(-1.0, 0.0, 0.0, 0.0);

  // Encode the equality M lambda = rhs as M lambda <= rhs and -M lambda <= -rhs;
  // feasibility of the zero-objective LP is the certificate.
  MatX A(8, k);
  A.topRows(4) = M;
  A.bottomRows(4) = -M;
  VecX b(8);
  b.head(4) = rhs;
  b.tail(4) = -rhs;
  const VecX c = VecX::Zero(k);

  const LpResult lp = solveMaxLP(A, b, c);
  return lp.status == LpResult::kOptimal;
}

namespace detail {

LandingResult makeResult(const std::vector<Contact>& contacts, const Pose& pose,
                         double band, int iters, bool converged) {
  LandingResult res;
  res.pose = pose;
  res.iterations = iters;
  res.converged = converged;

  double gmin = std::numeric_limits<double>::infinity();
  double gmax = -std::numeric_limits<double>::infinity();
  for (const Contact& c : contacts) {
    if (std::abs(c.gap) <= band) {
      res.contacts.push_back(c);
      gmin = std::min(gmin, c.gap);
      gmax = std::max(gmax, c.gap);
      res.maxGap = std::max(res.maxGap, std::abs(c.gap));
    }
  }
  res.gapSpread = res.contacts.empty() ? 0.0 : (gmax - gmin);
  res.stable = isStable(res.contacts, pose.G(), pose.D);
  return res;
}

}  // namespace detail

LandingResult landBox(const Box& box, const Surface& surf, const Pose& init,
                      Method method, const LandingOptions& opt) {
  return method == Method::kHeuristic ? solveHeuristic(box, surf, init, opt)
                                      : solveRobust(box, surf, init, opt);
}

}  // namespace landing
