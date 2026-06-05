#pragma once

// Internal helpers shared between the heuristic and robust solvers.

#include <vector>

#include "landing/Contact.hpp"
#include "landing/LandingSolver.hpp"
#include "landing/Pose.hpp"
#include "landing/Types.hpp"

namespace landing::detail {

// Assemble a LandingResult from the full set of corner contacts: pick the
// active set (|gap| <= band), measure residual / equidistance, and evaluate the
// stability certificate.
LandingResult makeResult(const std::vector<Contact>& contacts, const Pose& pose,
                         double band, int iters, bool converged);

}  // namespace landing::detail
