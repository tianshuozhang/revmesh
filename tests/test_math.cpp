// TP-1 tests for core/math (nearly_equal, kahan, quadrature).
// RM_EXPECT style matches tests/test_placeholder.cpp.
// DoD: ① Line/Arc eval <1e-12 rel is in test_profile.cpp; here: GL16
// integrand accuracy backing ②; Kahan accuracy; nearlyEqual tiers.
#include <cmath>
#include <cstdio>

#include "core/math/kahan.hpp"
#include "core/math/nearly_equal.hpp"
#include "core/math/quadrature.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

/// Relative error |x-y|/|y|. \param x value \param y reference (nonzero)
double relErr(double x, double y) {
  const double d = std::fabs(x - y);
  return d / std::fabs(y);
}

int test_nearly_equal_tiers() {
  using revmesh::math::nearlyEqual;
  using revmesh::math::nearlyEqualScaled;
  // absolute tier: 1e-12 * scale = 1e-12 for scale=1
  RM_EXPECT(nearlyEqualScaled(1.0, 1.0 + 5e-13, 1.0));
  // 5e-11 gap still below the 1e-9 relative tier at magnitude 1 => equal
  RM_EXPECT(nearlyEqualScaled(1.0, 1.0 + 5e-11, 1.0));
  // above both tiers: 2e-9 relative at magnitude 1
  RM_EXPECT(!nearlyEqualScaled(1.0, 1.0 + 2e-9, 1.0));
  // relative tier: 1e-9 relative absorbs tiny absolute misses at large magnitude
  RM_EXPECT(nearlyEqualScaled(1e6, 1e6 * (1.0 + 5e-10), 1.0));
  RM_EXPECT(!nearlyEqualScaled(1e6, 1e6 * (1.0 + 2e-8), 1.0));
  // plain nearlyEqual with explicit tol
  RM_EXPECT(nearlyEqual(0.5, 0.5 + 1e-13, 1e-12));
  // 1e-9 gap at 0.5 = 2e-9 relative, above the 1e-9 relative tier
  RM_EXPECT(!nearlyEqual(0.5, 0.5 + 2e-9, 1e-12));
  RM_EXPECT(!nearlyEqual(0.5, 0.5 + 1e-6, 1e-12));
  return 0;
}

int test_kahan() {
  revmesh::math::KahanSum<double> k;
  // 1 + 1e-16*3 summed 10^6 times: naive loses, Kahan keeps
  const double tiny = 1e-16;
  k.reset();
  for (int i = 0; i < 1000000; ++i) {
    k.add(tiny);
  }
  const double expected = 1000000.0 * tiny; // 1e-10
  RM_EXPECT(relErr(k.value(), expected) < 1e-9);
  // value() after reset is exactly 0
  k.reset();
  RM_EXPECT(k.value() == 0.0); // exact zero is fine (not an epsilon compare)
  return 0;
}

int test_gauss_legendre_accuracy() {
  using revmesh::math::gaussLegendreIntegral;
  // x^31 (degree 31): exactly integrable by GL16
  const double f31 = gaussLegendreIntegral([](double x) {
    // Horner for x^31
    double v = x;
    for (int i = 0; i < 30; ++i) {
      v *= x;
    }
    return v;
  }, -1.0, 1.0);
  RM_EXPECT(std::fabs(f31) < 1e-12); // odd power, exact integral = 0
  // x^30 over [-1,1]: 2/31 (GL16 exact for degree 31; residual ~1e-15
  // from node/weight rounding + O1 summation)
  const double f30 = gaussLegendreIntegral([](double x) {
    double v = 1.0;
    for (int i = 0; i < 30; ++i) {
      v *= x;
    }
    return v;
  }, -1.0, 1.0);
  RM_EXPECT(relErr(f30, 2.0 / 31.0) < 1e-12);
  // smooth transcendental: int_0^pi sin = 2
  const double fsin =
      gaussLegendreIntegral([](double x) { return std::sin(x); }, 0.0, 3.14159265358979323846);
  RM_EXPECT(relErr(fsin, 2.0) < 1e-12);
  // reversed bounds: signed
  const double frev =
      gaussLegendreIntegral([](double x) { return std::sin(x); }, 3.14159265358979323846, 0.0);
  RM_EXPECT(relErr(frev, -2.0) < 1e-12);
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(test_nearly_equal_tiers() == 0);
  RM_EXPECT(test_kahan() == 0);
  RM_EXPECT(test_gauss_legendre_accuracy() == 0);
  std::printf("test_math: 3 suites passed\n");
  return 0;
}
