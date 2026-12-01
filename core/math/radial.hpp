// RevMesh L0 math: radial distribution via geometric stretching
// (SPEC_ALGORITHMS.md S2.2). Given first-layer thickness h1, total thickness
// H and layer count N_j, solve the growth rate
//     h1 * (g^N_j - 1) / (g - 1) = H
// (closed-form Newton iteration, S2.2 "牛顿 3 步内收敛") and generate the
// cumulative distance sequence d_j in [0, H], j = 0..N_j, with the first
// interval exactly h1.
//
// Solver design (S2.2 closed-form requirement):
//   Phase 1 (seed):    fixed-point contraction g <- (u*(g-1)+1)^(1/n),
//                      u = H/h1 — the +1 keeps the fixed point equal to the
//                      true root even at moderate u (asymptotic seeds without
//                      the +1 drift for u ~ n).
//   Phase 2 (Newton):  x = ln g, residual F(x) = ln(expm1(n x)/expm1(x)) - ln u
//                      (log form: unit-scaled residual, well-conditioned for
//                      both near-uniform and strongly stretched cases);
//                      converges quadratically in <= 3 steps from the seed.
// Degenerate case h1*N_j >= H takes an EXPLICIT uniform branch (no silent
// fall-through, DEVELOPMENT.md §4.4).
#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

namespace revmesh::math {

/// Nominal growth rate (S7 "g 增长率 1.2"). The solver derives the actual g
/// from h1/H/N_j (S2.2); this constant documents the S7 default scale.
/// [dimensionless]
constexpr double kDefaultGrowthRate = 1.2;

/// Newton convergence criterion: |ln(S/H)| must fall below this value
/// (relative residual of the sum equation; explicit per DEVELOPMENT
/// §4.6.3 "convergence criteria must be explicit"). [dimensionless relative]
constexpr double kGrowthResidualTol = 1e-12;

/// Hard cap on Newton updates (robustness guard; the seed + Newton design
/// needs <= 3, the cap only catches pathological inputs).
/// [dimensionless]
constexpr int kGrowthMaxNewtonSteps = 50;

/// Hard cap on fixed-point seed iterations (near-uniform cases approach a
/// contraction rate of 1; the cap hands the residual to Newton).
/// [dimensionless]
constexpr int kGrowthMaxSeedIters = 60;

/// Result of the radial distribution generator (S2.2).
struct RadialLayout {
  /// Cumulative radial distances d_j. [m] d[0] = 0, d[1] = h1 (geometric
  /// branch) or H/n (uniform branch), d[n] = H; strictly increasing.
  std::vector<double> d;
  /// Solved growth rate g. [dimensionless] 1.0 on the uniform branch.
  double growthRate = 1.0;
  /// Explicit degenerate flag: true iff h1*n >= H forced the uniform branch
  /// (never a silent substitution, DEVELOPMENT §4.4).
  bool uniform = false;
  /// Newton updates used in the solve (0 on the uniform branch and on the
  /// n == 2 closed form). [dimensionless]
  int newtonSteps = 0;
};

/// Solve the geometric-stretching growth rate (S2.2).
/// \param h1 First-layer thickness [m], > 0
/// \param H Total radial thickness [m], > 0
/// \param n Number of radial intervals N_j, >= 2
/// \param newtonSteps Optional sink receiving the Newton update count
///        (SPEC S2.2 asserts <= 3 for the non-degenerate branch)
/// \returns g > 1 solving h1*(g^n - 1)/(g - 1) = H; 1.0 if the input is
///          degenerate or out of domain (observable, no exceptions in L0)
/// \pre h1 > 0, H > 0, n >= 2, h1*n < H (the uniform branch is the caller's
///      job — radialDistribution dispatches it)
/// \post Residual |S(g)/H - 1| <= ~kGrowthResidualTol on the solved branch
inline double geometricGrowthRate(double h1, double H, std::size_t n,
                                   int* newtonSteps = nullptr) {
  if (newtonSteps != nullptr) {
    *newtonSteps = 0;
  }
  if (!(h1 > 0.0) || !(H > 0.0) || n < 2) {
    return 1.0; // out of domain: observable sentinel
  }
  const double nD = static_cast<double>(n); // dimensionless
  const double u = H / h1;                  // dimensionless total/first ratio
  if (n == 2) {
    return u - 1.0; // exact closed form: h1*(1 + g) = H
  }
  if (!(u > nD)) {
    return 1.0; // degenerate territory (uniform branch owns it)
  }

  const double A = u / nD; // dimensionless mean/first ratio, > 1
  // --- Phase 1: seed -----------------------------------------------------
  double g0 = 1.0;
  const double b = (nD - 1.0) / 2.0;               // dimensionless
  const double a = (nD - 1.0) * (nD - 2.0) / 6.0;  // dimensionless
  const double c = A - 1.0;                         // dimensionless
  // Quadratic-series seed (excellent near uniform): n*(1 + b*eps + a*eps^2)
  // = u. Valid while eps is small; switch to the fixed-point seed above
  // epsSwitch. [dimensionless]
  constexpr double kEpsSwitch = 0.1;
  double epsQ = 0.0;
  if (a > 0.0) {
    double disc = b * b + 4.0 * a * c;
    if (disc < 0.0) {
      disc = 0.0;
    }
    epsQ = (-b + std::sqrt(disc)) / (2.0 * a);
  } else {
    epsQ = (b > 0.0) ? (c / b) : 0.0;
  }
  if (epsQ > 0.0 && epsQ <= kEpsSwitch) {
    g0 = 1.0 + epsQ;
  } else {
    // Fixed-point contraction on g^n = u*(g-1) + 1 (the exact sum equation
    // with the +1 retained), started from the large-g asymptote u^(1/(n-1)).
    g0 = std::pow(u, 1.0 / (nD - 1.0));
    for (int k = 0; k < kGrowthMaxSeedIters; ++k) {
      const double gn = std::pow(u * (g0 - 1.0) + 1.0, 1.0 / nD);
      if (!(gn > 1.0) || !std::isfinite(gn)) {
        break; // contraction left the domain; Newton gets a rougher start
      }
      const double delta = std::fabs(gn - g0) / gn; // dimensionless
      g0 = gn;
      if (delta <= 1e-12) {
        break;
      }
    }
  }
  if (!(g0 > 1.0) || !std::isfinite(g0)) {
    g0 = 1.0 + 1e-6; // last-resort guard (keeps x > 0)
  }

  // --- Phase 2: Newton in x = ln g on the log residual -------------------
  double x = std::log(g0); // dimensionless
  // Overflow guard: expm1(n*x) must stay finite for sane doubles.
  constexpr double kMaxSafeArg = 690.0; // dimensionless (ln of ~1e300)
  if (nD * x > kMaxSafeArg) {
    x = kMaxSafeArg / nD;
  }
  int steps = 0;
  for (int it = 0; it < kGrowthMaxNewtonSteps; ++it) {
    const double emNx = std::expm1(nD * x); // e^{n x} - 1, > 0
    const double emX = std::expm1(x);      // e^x - 1, > 0
    if (!(emNx > 0.0) || !(emX > 0.0)) {
      break; // x collapsed to 0: degenerate input territory
    }
    const double f = std::log(emNx) - std::log(emX) - std::log(u); // dimensionless
    if (std::fabs(f) <= kGrowthResidualTol) {
      break; // explicit convergence criterion (§4.6.3)
    }
    const double fp = nD / (1.0 - std::exp(-nD * x)) - 1.0 / (1.0 - std::exp(-x));
    if (!(fp > 1e-12)) {
      break; // flat residual: uniform limit, Newton stalls
    }
    x -= f / fp;
    if (x <= 0.0) {
      x = 1e-9; // keep g > 1
    }
    if (nD * x > kMaxSafeArg) {
      x = kMaxSafeArg / nD;
    }
    ++steps;
  }
  if (newtonSteps != nullptr) {
    *newtonSteps = steps;
  }
  return std::exp(x);
}

/// Generate the radial distribution (S2.2): cumulative distances d_j.
/// \param h1 First-layer thickness [m], > 0
/// \param H Total radial thickness [m], > 0
/// \param n Number of radial intervals N_j, >= 1
/// \returns RadialLayout with d of size n+1 (h1 out of domain -> empty d,
///          observable); geometric branch: d[1] = h1, d[n] = H exactly;
///          uniform branch (h1*n >= H): d[j] = j*H/n, uniform = true
/// \post d strictly increasing on every populated branch
inline RadialLayout radialDistribution(double h1, double H, std::size_t n) {
  RadialLayout out;
  if (!(h1 > 0.0) || !(H > 0.0) || n == 0) {
    return out; // empty d: observable failure (no exceptions in L0)
  }
  const double nD = static_cast<double>(n); // dimensionless
  out.d.reserve(n + 1);
  if (n == 1) {
    // Single interval: no distribution to shape. Explicit branch (d[1]
    // would otherwise have to be both h1 and H); endpoint normalization wins.
    out.uniform = true;
    out.growthRate = 1.0;
    out.newtonSteps = 0;
    out.d.push_back(0.0); // [m]
    out.d.push_back(H);   // [m]
    return out;
  }
  if (h1 * nD >= H) {
    // EXPLICIT degenerate branch (S2.2/DEVELOPMENT §4.4): the requested
    // first layer cannot fit into n uniform layers — fall back to uniform
    // with the flag raised, never silently.
    out.uniform = true;
    out.growthRate = 1.0;
    out.newtonSteps = 0;
    for (std::size_t j = 0; j <= n; ++j) {
      const double jD = static_cast<double>(j); // dimensionless
      out.d.push_back(H * jD / nD);            // [m] d[0]=0, d[n]=H exact
    }
    return out;
  }
  out.growthRate = geometricGrowthRate(h1, H, n, &out.newtonSteps);
  const double g = out.growthRate;
  const double gm1 = g - 1.0; // dimensionless, > 0 on this branch
  // Raw cumulative distances: d_j = h1*(g^j - 1)/(g - 1); j=1 gives h1
  // exactly ((g-1)/(g-1) = 1 in floating point).
  std::vector<double> raw;
  raw.reserve(n + 1);
  for (std::size_t j = 0; j <= n; ++j) {
    const double jD = static_cast<double>(j); // dimensionless
    raw.push_back(h1 * (std::pow(g, jD) - 1.0) / gm1); // [m]
  }
  // Rescale so the last entry is exactly H (Newton residual ~1e-12 relative
  // means the scale factor is 1 +/- ~1e-12; d[1] stays h1 to double
  // precision, well inside the DoD +/-1e-6 window).
  const double dN = raw[n];         // [m], ~H
  const double scale = H / dN;      // dimensionless, ~1
  for (std::size_t j = 0; j <= n; ++j) {
    out.d.push_back(raw[j] * scale); // [m]
  }
  out.d[n] = H; // exact endpoint (DoD: last value = H +/- 1e-9)
  return out;
}

} // namespace revmesh::math
