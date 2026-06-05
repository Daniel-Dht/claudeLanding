#pragma once

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <string>

// Tiny assert-based test harness (no external dependency).
namespace test {

inline int& failures() {
  static int n = 0;
  return n;
}

inline void report(bool ok, const std::string& expr, const char* file,
                   int line) {
  if (!ok) {
    std::printf("  FAIL [%s:%d]: %s\n", file, line, expr.c_str());
    ++failures();
  }
}

inline void reportNear(double a, double b, double tol, const std::string& expr,
                       const char* file, int line) {
  if (!(std::abs(a - b) <= tol)) {
    std::printf("  FAIL [%s:%d]: %s  (|%.17g - %.17g| = %.3g > %.3g)\n", file,
                line, expr.c_str(), a, b, std::abs(a - b), tol);
    ++failures();
  }
}

inline int summary(const char* name) {
  if (failures() == 0) {
    std::printf("[PASS] %s\n", name);
    return 0;
  }
  std::printf("[FAIL] %s (%d failures)\n", name, failures());
  return 1;
}

}  // namespace test

#define CHECK(cond) ::test::report((cond), #cond, __FILE__, __LINE__)
#define CHECK_NEAR(a, b, tol) \
  ::test::reportNear((a), (b), (tol), #a " ~= " #b, __FILE__, __LINE__)
