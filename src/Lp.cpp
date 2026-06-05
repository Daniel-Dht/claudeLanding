#include "landing/Lp.hpp"

#include <cmath>
#include <limits>
#include <vector>

namespace landing {
namespace {

constexpr double kEps = 1e-9;
constexpr double kBig = 1e+12;

// Dense simplex tableau in canonical form: basic columns are unit vectors.
struct Tableau {
  MatX T;                 // m x N constraint coefficients
  VecX rhs;               // m
  std::vector<int> basis;  // size m: basic variable index per row
  int m = 0, N = 0;

  // Run primal simplex (minimisation) for the given cost vector until optimal
  // or unbounded. Returns false if unbounded.
  bool optimize(const VecX& cost) {
    // Reduced costs: r_j = cost_j - sum_i cost[basis_i] * T(i,j).
    VecX r = cost;
    for (int i = 0; i < m; ++i) {
      const double cb = cost[basis[i]];
      if (cb != 0.0) r -= cb * T.row(i).transpose();
    }

    while (true) {
      // Entering variable: smallest index with negative reduced cost (Bland).
      int enter = -1;
      for (int j = 0; j < N; ++j) {
        if (r[j] < -kEps) {
          enter = j;
          break;
        }
      }
      if (enter < 0) return true;  // optimal

      // Ratio test with Bland tie-break (smallest basis index).
      int leave = -1;
      double best = std::numeric_limits<double>::infinity();
      for (int i = 0; i < m; ++i) {
        const double a = T(i, enter);
        if (a > kEps) {
          const double ratio = rhs[i] / a;
          if (ratio < best - kEps ||
              (std::abs(ratio - best) <= kEps &&
               (leave < 0 || basis[i] < basis[leave]))) {
            best = ratio;
            leave = i;
          }
        }
      }
      if (leave < 0) return false;  // unbounded

      // Pivot on (leave, enter).
      const double piv = T(leave, enter);
      T.row(leave) /= piv;
      rhs[leave] /= piv;
      for (int i = 0; i < m; ++i) {
        if (i == leave) continue;
        const double f = T(i, enter);
        if (f != 0.0) {
          T.row(i) -= f * T.row(leave);
          rhs[i] -= f * rhs[leave];
        }
      }
      const double f = r[enter];
      if (f != 0.0) r -= f * T.row(leave).transpose();
      basis[leave] = enter;
    }
  }
};

}  // namespace

LpResult solveMaxLP(const MatX& A, const VecX& b, const VecX& c) {
  const int m = static_cast<int>(A.rows());
  const int n = static_cast<int>(A.cols());

  LpResult res;

  // Count artificials (rows with negative RHS need one).
  int nArt = 0;
  for (int i = 0; i < m; ++i)
    if (b[i] < 0.0) ++nArt;

  const int N = n + m + nArt;  // [structural | slack | artificial]
  Tableau tab;
  tab.m = m;
  tab.N = N;
  tab.T = MatX::Zero(m, N);
  tab.rhs = VecX::Zero(m);
  tab.basis.assign(m, -1);

  int art = 0;
  for (int i = 0; i < m; ++i) {
    const double sign = (b[i] >= 0.0) ? 1.0 : -1.0;
    tab.T.block(i, 0, 1, n) = sign * A.row(i);
    tab.T(i, n + i) = sign;  // slack column (+1 if b>=0, -1 otherwise)
    tab.rhs[i] = sign * b[i];
    if (b[i] >= 0.0) {
      tab.basis[i] = n + i;  // slack is the initial basic variable
    } else {
      const int col = n + m + art++;
      tab.T(i, col) = 1.0;  // artificial, unit & isolated
      tab.basis[i] = col;
    }
  }

  // ---- Phase 1: minimise the sum of artificials ----
  if (nArt > 0) {
    VecX cost1 = VecX::Zero(N);
    for (int k = 0; k < nArt; ++k) cost1[n + m + k] = 1.0;
    tab.optimize(cost1);

    double infeas = 0.0;
    for (int i = 0; i < m; ++i)
      if (tab.basis[i] >= n + m) infeas += tab.rhs[i];
    if (infeas > 1e-7) {
      res.status = LpResult::kInfeasible;
      return res;
    }
  }

  // ---- Phase 2: minimise -c (i.e. maximise c) ----
  VecX cost2 = VecX::Zero(N);
  for (int j = 0; j < n; ++j) cost2[j] = -c[j];
  for (int k = 0; k < nArt; ++k) cost2[n + m + k] = kBig;  // keep artificials out

  if (!tab.optimize(cost2)) {
    res.status = LpResult::kUnbounded;
    return res;
  }

  // Extract the primal solution.
  res.x = VecX::Zero(n);
  for (int i = 0; i < m; ++i) {
    const int v = tab.basis[i];
    if (v >= 0 && v < n) res.x[v] = tab.rhs[i];
  }
  res.slack = b - A * res.x;
  res.value = c.dot(res.x);
  res.status = LpResult::kOptimal;
  return res;
}

}  // namespace landing
