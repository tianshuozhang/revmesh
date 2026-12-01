// RevMesh L1 stage — smooth_omp: OpenMP-parallel TTM elliptic smoother
// (SPEC_ALGORITHMS.md S3.2/S3.4 parallel design, DEVELOPMENT.md §4.6.4
// parallel rules; TP-11, M3).
//
// ── What is parallel (S3.4: "intra-block OpenMP, multicolor partitioned
// parallel update") ─────────────────────────────────────────────────────────
// Two parallelizable loops of the serial smoothBlock (TP-10, golden
// reference — NOT modified by TP-11):
//   1. metric-coefficient recomputation (per-node, per-iteration):
//      parallelized with `#pragma omp parallel for collapse(2)` over the
//      (i,j) planes — every coefficient write is keyed by the flat node id
//      and each (i,j,k) triple maps to a distinct flat id, so the shared
//      coefficient arrays are written node-partitioned with NO write
//      conflict (see smooth_omp.cpp for the full argument);
//   2. the per-color node-list update: parallelized with
//      `#pragma omp parallel for` over one color's nodes — the multicolor
//      separation (S3.2) guarantees nodes of one color never read each
//      other, so an in-place Jacobi-style pass inside one color is
//      dependency-free; colors are still swept sequentially, which
//      preserves the exact Gauss-Seidel-across-colors semantics of the
//      serial version.
//
// ── Deterministic reduction (DEVELOPMENT §4.6.3.7) ────────────────────────
// The convergence metric max|Δx| is reduced with `reduction(max:...)`.
// Unlike a floating-point SUM (order-nondeterministic), max(a,b) returns
// the identical bit pattern regardless of evaluation order (max is exactly
// associative AND commutative on non-NaN values), so the OpenMP max
// reduction is deterministic for any thread count — the §4.6.3.7
// determinism rule is satisfied by construction, not by serialization.
//
// ── Thread count ──────────────────────────────────────────────────────────
// DEVELOPMENT §4.6.4: thread count is bound to the OpenMP runtime environment
// (OMP_NUM_THREADS). There is deliberately no per-call knob: the input
// struct is the frozen SmoothInput of the serial golden reference (TP-10)
// and must not be modified.
//
// ── §4.6.4 compliance summary ─────────────────────────────────────────────
//   * no `#pragma omp critical` (the two parallel loops need none);
//   * no `atomic` on inner-iteration paths;
//   * false sharing: the color node lists are read-only during the update
//     phase; the shared coefficient arrays are written node-partitioned
//     (cacheline sharing can only occur at (i,j)-row boundaries — a
//     performance boundary effect, not a race; §4.6.4 padding applies to
//     per-THREAD accumulators, which this design does not use: the only
//     cross-thread coupling is the order-independent max reduction);
//   * schedule(static) is recorded here and revisited by TP-13 (§4.6.4
//     "choice rationale goes into the benchmark report").
//
// L0/L1 boundary: includes only L0 headers transitively via smooth.hpp.
// Mirrors the serial stage's Status enum via SmoothResult (same type).
#pragma once

#include "core/stages/smooth.hpp"

namespace revmesh {
namespace stages {

/// Smooth a structured block in place with the no-source TTM system
/// (S3.1–S3.3) using OpenMP-parallel multicolor Gauss-Seidel.
/// Semantically identical to smoothBlock (same SmoothInput, same
/// SmoothResult, same per-node arithmetic — see file header).
/// \param in smoothing parameters (block updated in place)
/// \returns SmoothResult; on kInvalidArgument the block is untouched
/// \pre identical to smoothBlock: in.maxIter >= 1, in.convergeTol > 0,
///      6 <= in.nColors, periodic dimensions of the block have
///      extent >= 3, block bbox has a nonzero axis extent
/// \post On kOk: boundary nodes of non-periodic dimensions are
///       bit-identical to their pre-smooth values (Dirichlet, S3.3);
///       periodic-K stencil neighbors wrap modulo; the iteration loop
///       performs no heap allocation; the number of OpenMP threads is
///       the runtime default (OMP_NUM_THREADS env var) — results are
///       thread-count-invariant up to floating-point reduction order,
///       which for the max reduction is exactly none.
SmoothResult smoothBlockOmp(const SmoothInput& in);

/// @brief L1 parallel smoothing stage alias (TP-11, same pattern as
/// runSmooth).
inline SmoothResult runSmoothOmp(const SmoothInput& in) {
  return smoothBlockOmp(in);
}

} // namespace stages
} // namespace revmesh
