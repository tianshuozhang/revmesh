// RevMesh L1 stage — smooth: Thompson elliptic smoother (TTM), serial
// multicolor Gauss-Seidel (SPEC_ALGORITHMS.md S3.1–S3.3, TP-10).
//
// ── System (S3.1, no-source TTM) ──────────────────────────────────────────
// The mapping x(ξ,η,ζ) → (x,y,z) satisfies ∇²ξ = ∇²η = ∇²ζ = 0 in physical
// space. The chain-rule reduction gives the contravariant-metric form
//   Σ_{a,b} g^{ab} ∂²x_m/∂q_a∂q_b = 0      (m = x,y,z)
// and multiplying by det(g) yields the Handbook-of-Grid-Generation Ch.4
// "TTM no-source" form
//   a_ξ x_ξξ + a_η x_ηη + a_ζ x_ζζ
//     + 2(b_ξη x_ξη + b_ξζ x_ξζ + b_ηζ x_ηζ) = 0
// with the cofactor combinations of the covariant metrics
// (g_ab = x_a · x_b, dot products of the first differences):
//   a_ξ  = g_ηη·g_ζζ − g_ηζ²        (cofactor C11)
//   a_η  = g_ξξ·g_ζζ − g_ξζ²        (cofactor C22)
//   a_ζ  = g_ξξ·g_ηη − g_ξη²        (cofactor C33)
//   b_ξη = g_ξζ·g_ηζ − g_ξη·g_ζζ    (cofactor C12)
//   b_ξζ = g_ξη·g_ηζ − g_ξζ·g_ηη    (cofactor C13)
//   b_ηζ = g_ξη·g_ξζ − g_ξξ·g_ηζ    (cofactor C23)
// The 2D reduction is the classical Thompson system
//   g_ηη x_ξξ − 2 g_ξη x_ξη + g_ξξ x_ηη = 0
// which fixes the sign convention of the cross terms.
//
// ── Discretization (S3.2) ─────────────────────────────────────────────────
// Computational space uniform with step 1: pure terms by second central
// differences, cross terms by 4-point mixed differences. Solved for the
// central node (denominator = −2(a_ξ+a_η+a_ζ) moved to the right side):
//   x_m ← N_m / (2 (a_ξ + a_η + a_ζ)),  N_m =
//     a_ξ(x_ip+x_im) + a_η(x_jp+x_jm) + a_ζ(x_kp+x_km)
//     + (b_ξη/2)(x_ipjp − x_ipjm − x_imjp + x_imjm)
//     + (b_ξζ/2)(x_ipkp − x_ipkm − x_imkp + x_imkm)
//     + (b_ηζ/2)(x_jpkp − x_jpkm − x_jmkp + x_jmkm)
// A uniform Cartesian grid is an exact fixed point of the scheme (all
// second and mixed differences vanish ⇒ x_new = x_old); a uniform POLAR
// grid is not (the θ-curvature of cos/sin keeps x_ζζ ≠ 0), so smoothing
// rebalances the radial distribution toward the discrete harmonic map.
//
// ── Boundary conditions (S3.3) ────────────────────────────────────────────
// Face nodes of non-periodic dimensions are Dirichlet-fixed (never
// updated, bit-identical after smoothing). Metrics are evaluated only at
// updated nodes, whose axis neighbors always exist, so the one-sided
// boundary metric differences of S3.3 are never needed in this variant.
// Periodic dimensions (K in the sweep blocks) wrap their stencil modulo
// through IndexGrid::flat() — the ζ-direction stencil is taken in k mod n.
//
// ── Iteration (S3.2, DEVELOPMENT §3.2) ────────────────────────────────────
// Multicolor Gauss-Seidel, node color = (i + 2j + 3k) mod nColors. The
// weighted offsets of the 18-point stencil (6 axis + 12 mixed neighbors)
// span {±1..±5}, so nColors ≥ 6 separates every stencil-neighbor pair:
// nodes of one color never read each other and the color sweep is an
// in-place Jacobi-style pass (in-place update IS Gauss-Seidel across
// colors). Metric coefficients are recomputed once per iteration (TTM
// standard practice). Convergence (S3.2 + S7): the per-iteration maximum
// node-coordinate change max|Δx| compared against convergeTol *
// domainScale (relative to the domain scale), or maxIter iterations.
//
// L0/L1 boundary (DEVELOPMENT §4.1): includes only L0 headers (block).
// Mirrored Status enum — the L2 wrapper maps it onto
// orchestration::Status (same pattern as block2d/sweep, API_CONTRACTS §8).
#pragma once

#include <cstdint>
#include <vector>

#include "core/block/block.hpp"

namespace revmesh {
namespace stages {

/// Input of the TTM smoothing stage (in-place on a Block).
struct SmoothInput {
  /// \param b block whose interior node coordinates are updated in place
  explicit SmoothInput(block::Block& b) : block(b) {}

  /// Block to smooth — coordinates updated IN PLACE; topology (extents,
  /// periodicity, node/cell counts) is never touched.
  block::Block& block;

  /// Maximum Gauss-Seidel iterations (S7 default 500). [dimensionless]
  int32_t maxIter = 500;

  /// Convergence tolerance RELATIVE to the domain scale: the iteration
  /// stops when max|Δcoordinate| <= convergeTol * domainScale (S3.2).
  /// Explicit input field — never hard-coded (DEVELOPMENT §4.6.3.1).
  /// [dimensionless]
  double convergeTol = 1e-8;

  /// Multicolor color count (S7 default 8). Must be >= 6: the 18-point
  /// TTM stencil requires the weighted coloring (i + 2j + 3k) mod nColors
  /// to separate stencil neighbors, whose weighted offsets span ±5.
  /// [dimensionless]
  int32_t nColors = 8;
};

/// Result of the TTM smoothing run.
struct SmoothResult {
  /// L2 orchestration Status mirror (same pattern as sweep; the L2
  /// wrapper maps non-kOk onto orchestration::Status).
  enum class Status {
    kOk = 0,            // smoothing ran (possibly unconverged — check `converged`)
    kInvalidArgument,   // bad maxIter/convergeTol/nColors, degenerate block
  };

  /// Status of the run.
  Status status = Status::kInvalidArgument;

  /// True iff the final max|Δ| reached convergeTol * domainScale.
  bool converged = false;

  /// Number of iterations actually performed (= history length).
  int32_t iterations = 0;

  /// Per-iteration max|Δcoordinate| history [m], pre-reserved to maxIter
  /// (no allocation inside the iteration loop, §4.6.3.5).
  std::vector<double> maxDeltaHistory;

  /// Last iteration's max|Δcoordinate| (0 for a boundary-only block). [m]
  double finalMaxDelta = 0.0;

  /// Domain characteristic scale (max axis extent of the block bbox) used
  /// by the convergence criterion. [m]
  double domainScale = 0.0;
};

/// Smooth a structured block in place with the no-source TTM system
/// (S3.1–S3.3), serial multicolor Gauss-Seidel.
/// \param in smoothing parameters (block updated in place)
/// \returns SmoothResult; on kInvalidArgument the block is untouched
/// \pre in.maxIter >= 1, in.convergeTol > 0, 6 <= in.nColors (stencil
///      separation), periodic dimensions of the block have extent >= 3,
///      block bbox has a nonzero axis extent
/// \post On kOk: boundary nodes of non-periodic dimensions are
///       bit-identical to their pre-smooth values (Dirichlet, S3.3);
///       periodic-K stencil neighbors are wrapped modulo; the iteration
///       loop itself performs no heap allocation (coefficient tables and
///       color node lists are preallocated before it)
SmoothResult smoothBlock(const SmoothInput& in);

/// @brief L1 smoothing stage alias (TP-10, same pattern as runSweep).
inline SmoothResult runSmooth(const SmoothInput& in) {
  return smoothBlock(in);
}

} // namespace stages
} // namespace revmesh
