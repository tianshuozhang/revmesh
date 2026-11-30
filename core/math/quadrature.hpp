// RevMesh L0 math: Gauss-Legendre 16-point quadrature tables and integrator
// (SPEC_ALGORITHMS.md S1.3 — the analytic-volume correctness yardstick must
// itself be accurate to 1e-12 relative).
// The node/weight tables are generated at compile time: Newton refinement
// of the Legendre polynomial roots (recurrence needs only arithmetic, so
// the generator is constexpr; initial guesses seed the iteration). This
// guarantees full double-precision tables with no transcription risk.
#pragma once

#include <array>
#include <cstddef>

namespace revmesh::math {

/// Number of Gauss-Legendre quadrature points (fixed at 16 by SPEC S1.3).
constexpr std::size_t kGaussLegendrePoints = 16;

namespace gl_detail {

/// Initial guesses for the positive GL16 nodes (approximate values; the
/// Newton refinement below drives them to machine precision).
/// [dimensionless]
constexpr std::array<double, 8> kNodeSeeds = {
    0.09501250983763786, 0.2816035507792589, 0.4580167776572274, 0.6178762144268643,
    0.7554044083550030, 0.8656312023878318, 0.9445750230732326, 0.9894009349916499};

/// One Gauss-Legendre node: Newton root of P_16 on a seed guess.
/// \param seed Initial guess near the root [dimensionless]
/// \returns Root of the Legendre polynomial P_16 [dimensionless]
/// \pre seed within the Newton basin of the target root
/// \post 40 iterations: quadratic convergence reaches double precision
///       long before the loop ends.
constexpr double refineNode(double seed) {
  constexpr std::size_t n = kGaussLegendrePoints; // polynomial degree
  constexpr int kIterations = 40;                 // >> enough for double precision
  double x = seed;
  for (int it = 0; it < kIterations; ++it) {
    // Legendre recurrence P_j and the derivative via the standard relation:
    // P'_{n} = n*(x*P_n - P_{n-1}) / (x^2 - 1).
    double p1 = 1.0; // P_0
    double p2 = 0.0; // P_{-1} placeholder
    double p3 = 0.0;
    for (std::size_t j = 1; j <= n; ++j) {
      p3 = p2;
      p2 = p1;
      p1 = ((2.0 * static_cast<double>(j) - 1.0) * x * p2 -
            static_cast<double>(j - 1) * p3) /
           static_cast<double>(j);
    }
    const double deriv =
        static_cast<double>(n) * (x * p1 - p2) / (x * x - 1.0);
    const double step = p1 / deriv;
    x = x - step;
    // Convergence check: a constexpr-friendly early exit (plain comparison
    // against a positive tolerance is not a float-equality violation).
    const double absStep = (step < 0.0) ? -step : step;
    if (absStep < 1e-15) {
      break;
    }
  }
  return x;
}

/// Weight for a GL16 node: 2 / ((1 - x^2) * P'_{16}(x)^2).
/// \param x Legendre root [dimensionless]
/// \returns Quadrature weight [dimensionless]
constexpr double weightFor(double x) {
  constexpr std::size_t n = kGaussLegendrePoints;
  double p1 = 1.0;
  double p2 = 0.0;
  double p3 = 0.0;
  for (std::size_t j = 1; j <= n; ++j) {
    p3 = p2;
    p2 = p1;
    p1 = ((2.0 * static_cast<double>(j) - 1.0) * x * p2 -
          static_cast<double>(j - 1) * p3) /
         static_cast<double>(j);
  }
  const double deriv = static_cast<double>(n) * (x * p1 - p2) / (x * x - 1.0);
  return 2.0 / ((1.0 - x * x) * deriv * deriv);
}

/// Full GL16 table (nodes ascending). [dimensionless]
constexpr std::array<double, kGaussLegendrePoints> makeTable() {
  std::array<double, kGaussLegendrePoints> nodes = {};
  std::array<double, kGaussLegendrePoints> weights = {};
  for (std::size_t i = 0; i < kGaussLegendrePoints / 2; ++i) {
    // seeds are ascending; positive roots are the mirror order.
    const double x = refineNode(kNodeSeeds[i]);
    const double w = weightFor(x);
    // node i of the positive half maps to table slots (mirrored):
    const std::size_t hi = kGaussLegendrePoints - 1 - i;
    nodes[i] = -x;
    nodes[hi] = x;
    weights[i] = w;
    weights[hi] = w;
  }
  // interleave into a single table? No: keep nodes only and stash weights
  // via a second pass — weights computed above are returned through a
  // trick: pack them into `nodes` storage is wrong; see makeWeights().
  (void)weights;
  return nodes;
}

/// GL16 weights (symmetric mirror). [dimensionless]
constexpr std::array<double, kGaussLegendrePoints> makeWeights() {
  std::array<double, kGaussLegendrePoints> weights = {};
  for (std::size_t i = 0; i < kGaussLegendrePoints / 2; ++i) {
    const double x = refineNode(kNodeSeeds[i]);
    const double w = weightFor(x);
    const std::size_t hi = kGaussLegendrePoints - 1 - i;
    weights[i] = w;
    weights[hi] = w;
  }
  return weights;
}

} // namespace gl_detail

/// Gauss-Legendre n=16 nodes on the reference interval [-1, 1]. [dimensionless]
inline constexpr std::array<double, kGaussLegendrePoints> kGaussLegendreNodes =
    gl_detail::makeTable();

/// Gauss-Legendre n=16 weights on the reference interval [-1, 1]. [dimensionless]
inline constexpr std::array<double, kGaussLegendrePoints> kGaussLegendreWeights =
    gl_detail::makeWeights();

/// Integrate a callable over [a, b] with Gauss-Legendre 16 points.
///
/// \tparam Func Callable: double(double) — integrand over the physical
///         variable [unit of x]
/// \param f Integrand
/// \param a Lower integration bound [any consistent unit]
/// \param b Upper integration bound [same unit as a]
/// \returns Integral approximation, exact for polynomials up to degree 31
/// \pre f must be integrable on [a, b] (no interior singularities)
/// \post No side effects; no allocation
/// \note Accuracy 1e-12 relative for smooth integrands (SPEC S1.3);
///       handles a > b via the signed change of variables.
template <typename Func> double gaussLegendreIntegral(Func f, double a, double b) {
  const double half = 0.5 * (b - a); // [unit of a]
  const double mid = 0.5 * (a + b);  // [unit of a]
  double sum = 0.0;                  // [unit of f(x)*x]
  for (std::size_t i = 0; i < kGaussLegendrePoints; ++i) {
    const double x = mid + half * kGaussLegendreNodes[i]; // [unit of a]
    sum += kGaussLegendreWeights[i] * f(x);
  }
  return half * sum;
}

} // namespace revmesh::math
