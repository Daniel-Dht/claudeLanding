#include "landing/Lp.hpp"
#include "test_util.hpp"

using namespace landing;

int main() {
  // max x + y  s.t. x<=3, y<=2  -> (3,2), value 5.
  {
    MatX A(2, 2);
    A << 1, 0, 0, 1;
    VecX b(2); b << 3, 2;
    VecX c(2); c << 1, 1;
    LpResult r = solveMaxLP(A, b, c);
    CHECK(r.status == LpResult::kOptimal);
    CHECK_NEAR(r.x[0], 3.0, 1e-9);
    CHECK_NEAR(r.x[1], 2.0, 1e-9);
    CHECK_NEAR(r.value, 5.0, 1e-9);
    CHECK_NEAR(r.slack[0], 0.0, 1e-9);  // both constraints binding
    CHECK_NEAR(r.slack[1], 0.0, 1e-9);
  }

  // max 3x + 2y  s.t. x+y<=4, x+3y<=6  -> (4,0), value 12.
  {
    MatX A(2, 2);
    A << 1, 1, 1, 3;
    VecX b(2); b << 4, 6;
    VecX c(2); c << 3, 2;
    LpResult r = solveMaxLP(A, b, c);
    CHECK(r.status == LpResult::kOptimal);
    CHECK_NEAR(r.x[0], 4.0, 1e-9);
    CHECK_NEAR(r.x[1], 0.0, 1e-9);
    CHECK_NEAR(r.value, 12.0, 1e-9);
  }

  // Negative RHS (two-phase): max x s.t. -x<=-1 (x>=1), x<=5 -> x=5.
  {
    MatX A(2, 1);
    A << -1, 1;
    VecX b(2); b << -1, 5;
    VecX c(1); c << 1;
    LpResult r = solveMaxLP(A, b, c);
    CHECK(r.status == LpResult::kOptimal);
    CHECK_NEAR(r.x[0], 5.0, 1e-9);
  }

  // Lower bound active: max -x s.t. x>=1, x<=5 -> x=1, value -1.
  {
    MatX A(2, 1);
    A << -1, 1;
    VecX b(2); b << -1, 5;
    VecX c(1); c << -1;
    LpResult r = solveMaxLP(A, b, c);
    CHECK(r.status == LpResult::kOptimal);
    CHECK_NEAR(r.x[0], 1.0, 1e-9);
    CHECK_NEAR(r.value, -1.0, 1e-9);
  }

  // Unbounded: max x s.t. x>=0 only.
  {
    MatX A(1, 1);
    A << -1;
    VecX b(1); b << 0;
    VecX c(1); c << 1;
    LpResult r = solveMaxLP(A, b, c);
    CHECK(r.status == LpResult::kUnbounded);
  }

  // Infeasible: x<=1 and x>=2.
  {
    MatX A(2, 1);
    A << 1, -1;
    VecX b(2); b << 1, -2;
    VecX c(1); c << 1;
    LpResult r = solveMaxLP(A, b, c);
    CHECK(r.status == LpResult::kInfeasible);
  }

  return test::summary("test_lp");
}
