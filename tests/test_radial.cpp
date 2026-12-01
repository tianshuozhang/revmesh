// TP-7 tests for core/math radial distribution (SPEC_ALGORITHMS.md S2.2,
// geometric stretching, closed-form Newton solve for g).
// DoD coverage (TP-7):
//   ① three (h1, H, N_j) groups: first-layer = h1 ±1e-6, last = H ±1e-9,
//      monotonicity, Newton <= 3 steps;
//   ② degenerate branch h1*N_j >= H -> uniform, explicit, no crash.
// Style: RM_EXPECT macro matching tests/test_placeholder.cpp.
#include <cmath>
#include <cstdio>

#include "core/math/radial.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

using revmesh::math::geometricGrowthRate;
using revmesh::math::radialDistribution;

/// |x| helper (std::fabs is fine in tests; §4.6.3 governs library code).
double ab(double x) { return x < 0.0 ? -x : x; }

/// Shared DoD checks for a non-degenerate radial distribution.
/// \param h1 first-layer thickness [m]
/// \param H total thickness [m]
/// \param n radial interval count
/// \param label test label for diagnostics
int checkRadial(double h1, double H, std::size_t n, const char* label) {
  const auto rl = radialDistribution(h1, H, n);
  RM_EXPECT(!rl.uniform); // non-degenerate inputs must take the geometric branch
  RM_EXPECT(rl.d.size() == n + 1);
  RM_EXPECT(rl.d[0] == 0.0);               // [m] exact origin
  RM_EXPECT(ab(rl.d[1] - h1) <= 1e-6);      // [m] DoD ① first layer ±1e-6
  RM_EXPECT(ab(rl.d[n] - H) <= 1e-9);       // [m] DoD ① last value ±1e-9
  for (std::size_t j = 0; j < n; ++j) {     // monotonicity (strict)
    RM_EXPECT(rl.d[j + 1] > rl.d[j]);      // [m]
  }
  RM_EXPECT(rl.newtonSteps >= 0);
  RM_EXPECT(rl.newtonSteps <= 3);           // SPEC S2.2: Newton in <= 3 steps
  RM_EXPECT(rl.growthRate > 1.0);           // stretched, not uniform
  // Residual of the S2.2 sum equation at the solved g (analytic check,
  // §4.6.9: assert against the closed form, not against another numeric).
  const double g = rl.growthRate;            // dimensionless
  const double nd = static_cast<double>(n); // dimensionless
  const double sum = h1 * (std::pow(g, nd) - 1.0) / (g - 1.0); // [m]
  RM_EXPECT(ab(sum - H) / H < 1e-9);        // relative residual, rel_tol tier
  std::printf("  %s: g = %.12f, newtonSteps = %d, |sum/H - 1| = %.3e\n",
              label, g, rl.newtonSteps, ab(sum - H) / H);
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ① group 1: strong stretch, u = 1000, N_j = 32 (S7-ish magnitudes)
// h1 = 0.019 [m] total H = 19 [m] (rMax 1, R_far 20 scale).
// ---------------------------------------------------------------------------

int test_radial_strong_stretch() {
  return checkRadial(0.019, 19.0, 32, "strong-stretch(h1=0.019,H=19,N=32)");
}

// ---------------------------------------------------------------------------
// DoD ① group 2: near-uniform stretch, u barely above N_j (hardest case for
// any solver: g barely above 1). h1 = 0.6, H = 20, N_j = 32 -> u = 33.33,
// n = 32 (u/n = 1.0417).
// ---------------------------------------------------------------------------

int test_radial_near_uniform() {
  return checkRadial(0.6, 20.0, 32, "near-uniform(h1=0.6,H=20,N=32)");
}

// ---------------------------------------------------------------------------
// DoD ① group 3: moderate case with small N_j (few layers, larger g).
// h1 = 0.5, H = 8, N_j = 8 -> u = 16.
// ---------------------------------------------------------------------------

int test_radial_moderate_small_N() {
  return checkRadial(0.5, 8.0, 8, "moderate(h1=0.5,H=8,N=8)");
}

// ---------------------------------------------------------------------------
// DoD ② degenerate branch: h1*N_j >= H -> uniform distribution, explicit
// flag, no crash, first value no longer h1 (documented behavior).
// ---------------------------------------------------------------------------

int test_radial_degenerate_uniform() {
  const auto rl = radialDistribution(1.0, 4.0, 4); // 1*4 >= 4 -> uniform
  RM_EXPECT(rl.uniform);                 // explicit branch flag (DoD ②)
  RM_EXPECT(rl.growthRate == 1.0);       // dimensionless
  RM_EXPECT(rl.newtonSteps == 0);
  RM_EXPECT(rl.d.size() == 5);
  RM_EXPECT(rl.d[0] == 0.0);             // [m]
  RM_EXPECT(rl.d[4] == 4.0);             // [m] exact endpoint
  for (std::size_t j = 0; j < 4; ++j) {  // uniform spacing 1.0 [m]
    RM_EXPECT(rl.d[j + 1] - rl.d[j] > 0.0); // [m] monotone
    RM_EXPECT(ab((rl.d[j + 1] - rl.d[j]) - 1.0) < 1e-12); // [m]
  }
  return 0;
}

// ---------------------------------------------------------------------------
// Degenerate boundary exactly at h1*N_j == H (>= edge): uniform, no crash.
// ---------------------------------------------------------------------------

int test_radial_degenerate_exact_boundary() {
  const auto rl = radialDistribution(1.0, 4.0, 4); // h1*N == H exactly
  RM_EXPECT(rl.uniform);
  RM_EXPECT(rl.d.size() == 5);
  RM_EXPECT(rl.d[4] == 4.0); // [m]
  for (std::size_t j = 0; j < 4; ++j) {
    RM_EXPECT(ab(rl.d[j + 1] - rl.d[j] - 1.0) < 1e-12); // [m]
  }
  return 0;
}

// ---------------------------------------------------------------------------
// Out-of-domain inputs: observable empty result (no crash, no exception).
// ---------------------------------------------------------------------------

int test_radial_invalid_inputs() {
  RM_EXPECT(radialDistribution(0.0, 5.0, 4).d.empty());  // h1 <= 0
  RM_EXPECT(radialDistribution(1.0, 0.0, 4).d.empty());  // H <= 0
  RM_EXPECT(radialDistribution(1.0, 5.0, 0).d.empty());  // n == 0
  RM_EXPECT(geometricGrowthRate(-1.0, 5.0, 4) == 1.0);  // sentinel
  return 0;
}

// ---------------------------------------------------------------------------
// Exact closed-form branch N_j == 2: h1*(1 + g) = H -> g = H/h1 - 1 exactly.
// ---------------------------------------------------------------------------

int test_radial_two_layers_closed_form() {
  const double g = geometricGrowthRate(0.5, 3.0, 2); // g = 3/0.5 - 1 = 5
  RM_EXPECT(ab(g - 5.0) < 1e-12); // dimensionless
  const auto rl = radialDistribution(0.5, 3.0, 2);
  RM_EXPECT(rl.d.size() == 3);
  RM_EXPECT(rl.d[1] == 0.5); // [m] exact h1
  RM_EXPECT(rl.d[2] == 3.0); // [m] exact H
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(test_radial_strong_stretch() == 0);
  RM_EXPECT(test_radial_near_uniform() == 0);
  RM_EXPECT(test_radial_moderate_small_N() == 0);
  RM_EXPECT(test_radial_degenerate_uniform() == 0);
  RM_EXPECT(test_radial_degenerate_exact_boundary() == 0);
  RM_EXPECT(test_radial_invalid_inputs() == 0);
  RM_EXPECT(test_radial_two_layers_closed_form() == 0);
  std::printf("test_radial: all assertion groups passed\n");
  return 0;
}
