// RevMesh L1 stage — march: hyperbolic boundary-layer / far-field marching
// (SPEC_ALGORITHMS.md S4.1–S4.3, Steger–Chaussee 2D hyperbolic system).
//
// Domain specialization (S4.3): marching is performed in the 2D meridional
// (r, z) half-plane — each (i, k) surface column is marched independently
// along the outward normal, and the circumferential index k is carried
// through by structural inheritance (revolution sweep topology). This
// reduces the "3D hyperbolic" system to a 2D one — the domain-specific
// simplification that keeps the mesh all-hexahedral.
//
// Algorithm (S4.1–S4.3):
//   Step s (s = 0..nLayers-1):
//     1. Compute outward surface normal n_i at each axial station i
//        (2D normal of the (r,z) surface polyline, rotated to (x,y,z)).
//     2. Step length: ds = h1 * g^s, capped at 0.5 * local surface spacing
//        (S4.2). Growth rate g default 1.2 (S7).
//     3. New layer nodes: x_{s+1}(i,k) = x_s(i,k) + ds * n_i * (cosθ_k, sinθ_k, 0)
//        (normal points outward radially for a body of revolution).
//     4. Volume smoothing filter (S4.1): x^{s+1}_i += ε * (x_{i+1} - 2*x_i + x_{i-1})
//        explicit trapezoidal filter, ε = 0.2 (pyHyp default scale).
//     5. Jacobian check (S4.2): if min_J < 0.05 → halve ds, retry (≤3×);
//        still failing → Status = kMarchFallback (§9 DAG fallback trigger).
//
// L0/L1 boundary (§4.1): includes only L0 headers (block/math).
#pragma once

#include <cstdint>
#include <vector>

#include "core/block/block.hpp"
#include "core/math/nearly_equal.hpp"

namespace revmesh {
namespace stages {

/// Input of the march stage: surface grid + marching parameters.
/// The surface is extracted from a swept block's j=0 face (body surface).
struct MarchInput {
  /// Surface node coordinates in Block flat layout (i*nj*nk + j*nk + k).
  /// Only the j=0 plane is used; caller passes the full block's coordinate
  /// arrays and the stage reads nodes(i, 0, k) for all i, k.
  /// [m] SoA arrays, length ni*nj*nk (j is the radial dim of the source).
  const double* surfX = nullptr;
  const double* surfY = nullptr;
  const double* surfZ = nullptr;
  /// Grid extents of the source block (ni = axial, nj = radial, nk = theta).
  int32_t ni = 0;
  int32_t nj = 0;  // only nj>=1 needed (j=0 plane extracted)
  int32_t nk = 0;  // circumferential (periodic)
  /// First-layer thickness h1 (S7 default 1e-4, but caller sets from Config).
  /// [m]
  double h1 = 1e-4;
  /// Growth rate (S7 default 1.2).
  /// [dimensionless]
  double growthRate = 1.2;
  /// Number of marching layers to generate (= nj of the output block).
  /// [dimensionless]
  int32_t nLayers = 32;
  /// Volume smoothing coefficient ε (S4.1, pyHyp default 0.2).
  /// [dimensionless]
  double smoothEps = 0.2;
  /// Jacobian degeneracy threshold (S4.2: min_J < threshold → retry/fallback).
  /// [dimensionless]
  double jacobianThreshold = 0.05;
  /// Maximum step length cap = 0.5 * local surface spacing (S4.2).
  /// Set to 0 to use the automatic cap; positive to override. [m]
  double maxStepCap = 0.0;
};

/// Result of the march: one structured hexahedral block (boundary layer or
/// full far-field if nLayers covers the radial extent).
struct MarchResult {
  enum class Status {
    kOk = 0,
    kInvalidArgument,
    kMarchFallback,   // S4.2: Jacobian degenerate after 3 retries (§9 DAG)
  };

  Status status = Status::kInvalidArgument;
  /// The generated block (ni, nLayers+1, nk) — layer 0 = surface copy.
  block::Block block{1, 1, 1, false, false, true};
  /// Number of successful steps (may be < nLayers on fallback).
  int32_t stepsCompleted = 0;
};

/// Run the hyperbolic march. Produces a block whose j=0 plane copies the
/// input surface and j=1..nLayers are marched outward.
MarchResult marchBlock(const MarchInput& in);

} // namespace stages
} // namespace revmesh
