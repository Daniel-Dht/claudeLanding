#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include "landing/Geometry.hpp"
#include "landing/LandingSolver.hpp"
#include "landing/Lp.hpp"
#include "landing/SolverDetail.hpp"

namespace landing {
namespace {

// Build and solve the per-iteration descent LP:
//   maximise dt   s.t.  g_i + (n_i.D) dt + ((p_i-G) x n_i).dTheta >= 0  (all i)
//                       -Tr <= dTheta_k <= Tr,  -Tt <= dt <= Tt
// Variables are shifted to be non-negative (y = var + trust) so the generic
// max-form simplex applies. Returns (dt, dTheta); `ok` reports LP success.
bool descentStep(const std::vector<Contact>& contacts, const Vec3& G,
                 const Vec3& D, double Tr, double Tt, double* dt, Vec3* dTheta) {
  const int nc = static_cast<int>(contacts.size());
  MatX A(nc + 4, 4);
  VecX b(nc + 4);

  for (int i = 0; i < nc; ++i) {
    const Vec3 a = (contacts[i].point - G).cross(contacts[i].normal);
    const double nd = contacts[i].normal.dot(D);
    A.row(i) << -nd, -a.x(), -a.y(), -a.z();
    b[i] = contacts[i].gap - nd * Tt - Tr * (a.x() + a.y() + a.z());
  }
  // Upper-bound rows for the shifted variables: y_k <= 2*trust.
  A.row(nc + 0) << 1, 0, 0, 0;  b[nc + 0] = 2.0 * Tt;
  A.row(nc + 1) << 0, 1, 0, 0;  b[nc + 1] = 2.0 * Tr;
  A.row(nc + 2) << 0, 0, 1, 0;  b[nc + 2] = 2.0 * Tr;
  A.row(nc + 3) << 0, 0, 0, 1;  b[nc + 3] = 2.0 * Tr;

  VecX c(4);
  c << 1, 0, 0, 0;  // maximise shifted dt

  const LpResult lp = solveMaxLP(A, b, c);
  if (lp.status != LpResult::kOptimal) return false;

  *dt = lp.x[0] - Tt;
  *dTheta = Vec3(lp.x[1] - Tr, lp.x[2] - Tr, lp.x[3] - Tr);
  return true;
}

// Newton polishing on a frozen active set: drive the active gaps to zero with
// exact jacobians (delta-gap = (n.D) dt + ((p-G) x n).dTheta). Quadratic
// convergence to the precision target. Uses a rank-revealing solve so the
// rotation-about-D gauge freedom is handled (min-norm step).
void newtonPolish(const Box& box, const Surface& surf, Pose& pose,
                  const std::vector<int>& active, int maxIter) {
  for (int it = 0; it < maxIter; ++it) {
    const auto corners = box.worldCorners(pose);
    const Vec3 G = pose.G();
    const int k = static_cast<int>(active.size());

    MatX J(k, 4);
    VecX g(k);
    double maxAbs = 0.0;
    for (int r = 0; r < k; ++r) {
      const Contact c = closestPoint(corners[active[r]], surf, active[r]);
      const Vec3 a = (c.point - G).cross(c.normal);
      J.row(r) << c.normal.dot(pose.D), a.x(), a.y(), a.z();
      g[r] = c.gap;
      maxAbs = std::max(maxAbs, std::abs(c.gap));
    }
    if (maxAbs <= Tol::kNewton) break;

    const Vec4 delta = J.completeOrthogonalDecomposition().solve(-g);
    pose.apply(Vec3(delta[1], delta[2], delta[3]), delta[0]);
    if (delta.norm() <= Tol::kNewton) break;
  }
}

}  // namespace

LandingResult solveRobust(const Box& box, const Surface& surf, const Pose& init,
                          const LandingOptions& opt) {
  Pose pose = init;
  pose.D = pose.D.normalized();
  const Vec3 D = pose.D;

  // Coarse initial drop so the LP starts near contact (monotone descent).
  {
    double minDrop = std::numeric_limits<double>::infinity();
    for (const Vec3& c : box.worldCorners(pose)) {
      bool ok = false;
      const double d = rayDrop(c, D, surf, &ok);
      if (ok) minDrop = std::min(minDrop, d);
    }
    if (std::isfinite(minDrop)) pose.t += minDrop;
  }

  // ---- LP descent loop (chooses the combinatorial active set) ----
  //
  // Convergence is judged on the achievable descent |dt| only: when no slide
  // lowers G any further the pose is optimal. The accompanying dTheta is NOT a
  // convergence signal -- a rotation about the contact normal leaves every gap
  // unchanged (gauge freedom), so the LP would otherwise spin it forever at the
  // trust-region bound. We shrink the trust region near the solution to damp
  // that gauge spin and hand a clean pose to the Newton polish.
  double Tr = opt.trustRotation;
  double Tt = opt.trustTranslation;
  bool converged = false;
  int iter = 0;
  for (; iter < opt.maxIters; ++iter) {
    const std::vector<Contact> contacts = computeContacts(box, surf, pose);
    double dt = 0.0;
    Vec3 dTheta = Vec3::Zero();
    if (!descentStep(contacts, pose.G(), D, Tr, Tt, &dt, &dTheta)) {
      break;  // LP failure: stop and polish whatever we have
    }
    if (std::abs(dt) < Tol::kStep) {
      converged = true;
      ++iter;
      break;
    }
    pose.apply(dTheta, dt);
    if (std::abs(dt) < 1e-4) {  // near contact: tighten to kill the gauge spin
      Tr *= 0.5;
      Tt *= 0.5;
    }
  }

  // ---- freeze active set & Newton-polish to the precision target ----
  {
    const std::vector<Contact> contacts = computeContacts(box, surf, pose);
    double minGap = std::numeric_limits<double>::infinity();
    for (const Contact& c : contacts) minGap = std::min(minGap, c.gap);
    std::vector<int> active;
    for (const Contact& c : contacts)
      if (c.gap <= minGap + 1e-4) active.push_back(c.feature);
    if (active.size() >= 3)
      newtonPolish(box, surf, pose, active, opt.newtonIters);
  }

  const std::vector<Contact> finalContacts = computeContacts(box, surf, pose);
  return detail::makeResult(finalContacts, pose, opt.contactBand, iter,
                            converged);
}

}  // namespace landing
