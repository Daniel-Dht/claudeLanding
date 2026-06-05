#pragma once

#include "landing/Types.hpp"

namespace landing {

// Result of a small dense linear program.
struct LpResult {
  enum Status { kOptimal, kInfeasible, kUnbounded } status = kInfeasible;
  VecX x;        // primal optimum (size n)
  VecX slack;    // b - A*x (size m); entries ~0 mark binding constraints
  double value;  // c . x at the optimum
};

// Solve   maximize c . x   subject to   A x <= b,   x >= 0.
//
// Two-phase primal simplex with Bland's rule (anti-cycling). Intended for the
// tiny per-iteration sub-problems of the landing solver (a handful of
// variables and constraints), but written for general dense input so it can be
// unit-tested in isolation.
LpResult solveMaxLP(const MatX& A, const VecX& b, const VecX& c);

}  // namespace landing
