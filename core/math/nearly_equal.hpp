// RevMesh L0 math: floating-point comparison utilities with the
// project's three-tier tolerance scheme (DEVELOPMENT.md §4.6.3.1).
// The static two tiers live here; the third (convergence) tier comes
// from Config at runtime and is therefore NOT defined in this header.
#pragma once

#include <cmath>

namespace revmesh::math {

/// Absolute tolerance for geometric construction checks. 1e-12 times the
/// domain characteristic scale. This constant is the per-unit-scale value;
/// callers multiply by their domain scale. [dimensionless per unit scale]
constexpr double kAbsTolPerScale = 1e-12;

/// Relative tolerance for quality-metric comparisons. [dimensionless]
constexpr double kRelTol = 1e-9;

// NOTE (S7 tolerance tiers, SPEC_ALGORITHMS.md S7 / DEVELOPMENT.md §4.6.3.1):
//   - abs_tol  (geometric construction): kAbsTolPerScale * domain_scale
//   - rel_tol  (quality metrics):        kRelTol
//   - converge_tol (smoothing convergence): NOT defined here — it must
//     come from Config (DEVELOPMENT.md §4.4, "numerical knobs must be
//     configured, never hard-coded"). L0 must not depend on Config.
//
// Domain characteristic scale is not known at L0 (it is a property of the
// input geometry), so a default of 1.0 [dimensionless] is provided; the
// Profile layer passes its own scale explicitly.

/// Compare two scalars with a mixed absolute/relative tolerance.
///
/// \param a First scalar [same unit as b]
/// \param b Second scalar [same unit as a]
/// \param tol Mixed tolerance: |a-b| <= tol + rel_factor*max(|a|,|b|) is NOT
///        used; the test is |a-b| <= tol (absolute tier) OR
///        |a-b| <= kRelTol*max(|a|,|b|) (relative tier), so one call covers
///        both tiers [same unit as a for the absolute part; dimensionless
///        for the relative part]
/// \returns true if a and b are equal within tolerance
/// \pre tol >= 0
/// \post No side effects; constexpr-evaluable for constant arguments
/// \note Replaces all hand-written fabs(a-b) < eps comparisons
///       (DEVELOPMENT.md §4.6.3.1 forbids ad-hoc comparisons and raw ==).
constexpr bool nearlyEqual(double a, double b, double tol) {
  const double diff = a - b;
  const double absDiff = (diff < 0.0) ? -diff : diff;
  if (absDiff <= tol) {
    return true;
  }
  const double maxAbs = (a > 0.0 ? a : -a) > (b > 0.0 ? b : -b) ? (a > 0.0 ? a : -a)
                                                                : (b > 0.0 ? b : -b);
  return absDiff <= kRelTol * maxAbs;
}

/// Scale-aware geometric comparison: |a-b| <= kAbsTolPerScale * scale
/// OR |a-b| <= kRelTol * max(|a|,|b|).
///
/// \param a First scalar [same unit as b]
/// \param b Second scalar [same unit as a]
/// \param scale Domain characteristic length (e.g. max profile radius) [m]
/// \returns true if a and b are geometrically coincident at the given scale
/// \pre scale > 0
/// \post No side effects
/// \note Default scale = 1.0 covers dimensionless comparisons.
constexpr bool nearlyEqualScaled(double a, double b, double scale) {
  const double diff = a - b;
  const double absDiff = (diff < 0.0) ? -diff : diff;
  const double absTol = kAbsTolPerScale * scale;
  if (absDiff <= absTol) {
    return true;
  }
  const double absA = (a > 0.0) ? a : -a;
  const double absB = (b > 0.0) ? b : -b;
  const double maxAbs = (absA > absB) ? absA : absB;
  return absDiff <= kRelTol * maxAbs;
}

} // namespace revmesh::math
