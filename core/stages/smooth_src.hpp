// RevMesh L1 stage — smooth_src: TTM elliptic smoother WITH the Poisson
// source term (SPEC_ALGORITHMS.md S3.1 "含控制函数 P_d（Poisson 源项，
// 选配）" — the M6 optional source version, HexOpt 前置). Serial multicolor
// Gauss-Seidel; the discretization, coloring and boundary machinery are
// IDENTICAL to smooth.cpp (the frozen no-source golden reference) — this
// component only adds the radial (eta/J-direction) control function.
//
// ── Why a source term (TP-10 evidence) ────────────────────────────────────
// The no-source TTM converges to the DISCRETE HARMONIC map, which on a
// polar O-grid re-distributes the radial clustering toward a near-uniform
// annulus: TP-10 measured J 0.558 -> 0.540 and skew 0.083 -> 0.357 on the
// F1 mesh — the boundary-layer stretching laid down by block2d (S2.2
// geometric distribution s_j) is ERODED by smoothing. The S3.1 control
// function P_d exists precisely to counter this: the source pins the
// 1D radial distribution to the block2d target.
//
// ── Source-term derivation (Thompson 1D attraction form) ──────────────────
// S3.1 states the physical-space system ∇·(α∇x_m) = 0 generalizes to
// ∇²ξ_d = P_d (Poisson control functions, Handbook of Grid Generation
// Ch.4). In 1D (physical coordinate x, computational ξ) the chain rule
// gives d²ξ/dx² = P, i.e. x_ξξ = -P x_ξ³ — nonlinear. The standard
// Thompson practice replaces the physical-space form by the
// computational-space LINEAR attraction form
//     x_ξξ + P(ξ) · x_ξ = 0
// whose central-difference discretization (uniform computational step 1)
//     (x_{j+1} - 2x_j + x_{j-1}) + P_j (x_{j+1} - x_{j-1})/2 = 0
// is EXACTLY satisfied by any prescribed target distribution x_j = s_j
// iff
//     P_j = -2 (s_{j+1} - 2 s_j + s_{j-1}) / (s_{j+1} - s_{j-1}).
// (Direct substitution: the identity reduces to Δ²s + P Δs/2 = 0.)
// The form is affine-invariant (P is a ratio of differences of s), so it
// works unchanged for r_j = R_in + (R_out - R_in)·s_j and, per θ-line,
// for the Cartesian components x = r cosθ, y = r sinθ of the swept block.
// In code the source enters the Gauss-Seidel numerator as modified eta
// neighbor coefficients a_η(1 ± P_j/2); at P_j == 0 these must equal a_η
// EXACTLY (a_η*(1.0 ± 0.0) can round differently than a_η), so the
// implementation branches on P_j == 0 — that is what makes the
// strength-0 degeneration bit-identical to smoothBlock (DoD ①).
//
// ── 3D embedding (this implementation) ────────────────────────────────────
// The no-source 3D cofactor system of smooth.hpp is
//     a_ξ x_ξξ + a_η x_ηη + a_ζ x_ζζ + 2(b_ξη x_ξη + ...) = 0.
// The source enters ONLY the radial (eta) second-difference term:
//     a_η (x_ηη + P_j x_η)  →  the Gauss-Seidel numerator gains
//     + a_η · P_j · (x_{j+1} - x_{j-1}) / 2.
// In the 1D limit (other-direction metrics negligible) this reduces to
// the exact attraction form above; in 3D the ζ-curvature (polar θ-term)
// and metric coupling shift the fixed point slightly off the target —
// the source BIASes the equilibrium toward s_j rather than pinning it
// exactly. ξ/ζ-direction sources (orthogonality control) remain future
// work; only the radial spacing control of S3.1 is delivered here.
//
// ── Stability bound (why no clamping is needed) ───────────────────────────
// For a STRICTLY INCREASING target s (validated input), with increments
// h_j = s_{j+1} - s_j > 0:
//     |Δ²s_j| = |h_{j+1} - h_j| < h_j + h_{j+1} = Δs_j  ⇒  |P_j| < 2.
// The update stays a convex-combination-plus-bounded-source: the eta
// neighbor coefficients a_η(1 ± P_j/2) are both in (0, 2a_η) and sum to
// 2a_η, so the multicolor GS iteration inherits the no-source stability.
// strength = 1 keeps |P_eff| < 2 by construction; larger strengths are
// the caller's responsibility (documented, not clamped silently).
//
// ── Degenerate semantics (sourceStrength == 0) ────────────────────────────
// strength 0 zeroes the source coefficient per node BEFORE the sweep and
// the arithmetic path is value-identical to smoothBlock (the added term
// is exactly ±0.0, and a_η > 0 is guarded): same iterates, same history,
// same convergence flag. targetS is NOT validated (may be empty) when
// strength == 0 — the field is simply ignored.
//
// L0/L1 boundary (DEVELOPMENT §4.1): depends only on L0 headers (block)
// plus the sibling L1 header smooth.hpp (type reuse only, no symbol
// dependency — smooth_src.cpp shares no code with smooth.cpp at link
// time, each TU keeps its own anonymous-namespace helpers).
#pragma once

#include <vector>

#include "core/block/block.hpp"
#include "core/stages/smooth.hpp"

namespace revmesh {
namespace stages {

/// Input of the source-term TTM smoothing stage (S3.1 with P_d).
/// Extends SmoothInput with the target radial distribution and the
/// source strength.
struct SmoothSrcInput : public SmoothInput {
  /// \param b block whose interior node coordinates are updated in place
  explicit SmoothSrcInput(block::Block& b) : SmoothInput(b) {}

  /// Target radial distribution s_j, one entry per block J node
  /// (size == block extent(1)), dimensionless, STRICTLY INCREASING
  /// (affine normalization is the caller's choice — P is
  /// affine-invariant; the natural source is block2d's rNodes
  /// normalized: s_j = (r_j - r_0)/(r_back - r_0)). Ignored when
  /// sourceStrength == 0. [dimensionless]
  std::vector<double> targetS;

  /// Source strength multiplier: effective control function is
  /// strength * P_j. 0 degenerates EXACTLY to the no-source smoother
  /// (smoothBlock); 1 makes the 1D limit of the target an exact fixed
  /// point. Must be >= 0 and finite; |strength * P_j| < 2 is guaranteed
  /// only for strength <= 1 (see the stability bound above).
  /// [dimensionless]
  double sourceStrength = 1.0;
};

/// Smooth a structured block in place with the SOURCE-TERM TTM system
/// (S3.1 with the radial Poisson control function), serial multicolor
/// Gauss-Seidel.
/// \param in smoothing parameters (block updated in place)
/// \returns SmoothResult (reused: the run record is identical in shape
///          to the no-source version); on kInvalidArgument the block is
///          untouched
/// \pre all SmoothInput preconditions, plus when sourceStrength != 0:
///      targetS.size() == extent(1), targetS finite and strictly
///      increasing, J dimension NOT periodic (the radial source needs
///      Dirichlet J faces to anchor the distribution), sourceStrength
///      finite and >= 0
/// \post On kOk: boundary nodes of non-periodic dimensions are
///       bit-identical to their pre-smooth values (Dirichlet, S3.3);
///       with sourceStrength == 0 the node coordinates, iteration
///       history and convergence flag are value-identical to
///       smoothBlock on the same input; no heap allocation happens
///       inside the iteration loop (§4.6.3.5)
SmoothResult smoothBlockSrc(const SmoothSrcInput& in);

/// @brief L1 source-term smoothing stage alias (same pattern as
/// runSmooth/runSweep).
inline SmoothResult runSmoothSrc(const SmoothSrcInput& in) {
  return smoothBlockSrc(in);
}

} // namespace stages
} // namespace revmesh
