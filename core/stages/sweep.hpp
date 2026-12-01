// RevMesh L1 stage — sweep: 2D O-grid cross-section layout -> 3D
// single-block hexahedral mesh for an arbitrary body-of-revolution profile
// (SPEC_ALGORITHMS.md S2.4 sweep formulas, S2.1 O-grid cross-section
// topology, S1.2 surface parameterization).
//
// Node formula (S2.4 + task contract):
//   P(i, j, k) = ( r(i,j) * cos(theta_k), r(i,j) * sin(theta_k), z(i) )
//   theta_k = 2*pi*k / nTheta          (K dimension periodic, modulo wrap)
//   r(i, j) = r_s(z_i) + ( rFar - r_s(z_i) ) * s_j
//     j = 0        -> r_s(z_i)   (body surface, O-grid inner boundary)
//     j = nj - 1   -> rFar       (far field, exact by s_{nj-1} == 1)
//     s_j          = (rNodes[j] - rNodes[0]) / (rNodes.back() - rNodes[0])
//                    (normalized radial distribution from block2d / S2.2)
//
// L0 friction point (refine has no (segment, t) pairs): the surface radius
// r_s(z) is NOT available as a closed-form z->r map from the frozen L0
// Profile API (refine() returns a bare PointRZ polyline). Resolution: sweep
// refines the profile once at a caller-chosen spacing hSurface and evaluates
// r_s(z) by z-indexed LINEAR INTERPOLATION over that sample polyline. The
// interpolation is exact for line-segment profiles (F1/F2) and O(hSurface^2)
// for arcs; the caller must match hSurface to the accuracy target (TP-8 DoD
// ③: surface r error is the dominant term of volume correctness < 1e-6).
//
// L0/L1 boundary (DEVELOPMENT §4.1): this header includes ONLY L0 headers
// (block/profile). Per §4.1 rule 2, sweep does NOT include block2d.hpp —
// the layout arrives as plain vectors (rNodes/zStations) through the L2
// wiring (core/orchestration/sweep_stage.hpp).
#pragma once

#include <cstdint>
#include <vector>

#include "core/block/block.hpp"
#include "core/profile/profile.hpp"
#include "core/profile/segment.hpp"

namespace revmesh {
namespace stages {

/// Input of the sweep stage: cross-section layout + surface evaluation.
struct SweepInput {
  /// Inner boundary (body surface). Not default-constructible (Profile has
  /// no default ctor) — construct with a profile, then set the scalars.
  explicit SweepInput(profile::Profile prof) : profile(std::move(prof)) {}
  profile::Profile profile;
  /// Radial node coordinates from the block2d layout (absolute radii,
  /// strictly increasing; rNodes[0] = body max radius, back() = rFar).
  /// Only the DISTRIBUTION SHAPE is used: sweep normalizes to s_j and maps
  /// between the local surface radius and the far field per station. [m]
  std::vector<double> rNodes;
  /// Axial station z-coordinates (strictly increasing; from block2d,
  /// corner-aligned per S2.3). [m]
  std::vector<double> zStations;
  /// Far-field radius (outer boundary of the annulus, S2.1). [m]
  double rFar = 20.0;
  /// Circumferential node count N_theta = periodic K extent. [dimensionless]
  int32_t nTheta = 64;
  /// Surface sampling spacing for the r_s(z) interpolation polyline.
  /// Must be > 0; match to the accuracy target (see header comment). [m]
  double hSurface = 0.01;
};

/// Result of the sweep: one structured hexahedral block.
struct SweepResult {
  /// L2 orchestration Status mirror (L1 stages must not include L2 headers,
  /// DEVELOPMENT §4.1 rule 2 — mirrored codes are kept in sync by the L2
  /// wrapper mapping them onto orchestration::Status).
  enum class Status {
    kOk = 0,              // block generated
    kInvalidArgument,     // invalid input (empty profile, bad radii/stations)
    kGeometryUnsupported, // non-monotone-z profile path (r_s(z) undefined)
  };

  /// Status of the run.
  Status status = Status::kInvalidArgument;
  /// The generated block. Valid only on kOk; a 1x1x1 sentinel otherwise
  /// (Block is not default-constructible; the sentinel allocates 3 doubles).
  block::Block block{1, 1, 1, false, false, true};
};

/// Generate the single-block swept mesh (S2.4).
/// \param in sweep input (profile, radial distribution, stations, far field)
/// \returns SweepResult; on non-kOk status the block is the 1x1x1 sentinel
/// \pre !in.profile.empty(), in.hSurface > 0, in.rFar > 0, in.nTheta >= 3,
///      in.rNodes.size() >= 2 strictly increasing with back() > front(),
///      in.zStations.size() >= 2 strictly increasing
/// \post On kOk: block extents (ni, nj, nk) = (zStations.size(),
///       rNodes.size(), nTheta) with periodic K;
///       cellCount == (ni-1)*(nj-1)*nTheta;
///       node (i, nj-1, k) lies exactly on the far-field cylinder r = rFar;
///       node (i, 0, k) lies on the interpolated body surface;
///       node (i, j, nk) wraps to node (i, j, 0) (periodic closure);
///       no allocation inside the node-fill loop (§4.6.3.5)
SweepResult sweepBlock(const SweepInput& in);

/// @brief L1 sweep stage (TP-8, S2.4 generalization of the M1 cylinder).
/// \param in sweep input
/// \returns the swept block (status field carries the outcome; never throws)
inline SweepResult runSweep(const SweepInput& in) { return sweepBlock(in); }

} // namespace stages
} // namespace revmesh
