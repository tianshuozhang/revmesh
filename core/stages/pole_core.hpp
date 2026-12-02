// RevMesh L1 stage — pole_core: PROTOTYPE (phase-2 / §3.2a option A,
// "极点核心块" pole collapse). NOT production code: a feasibility
// validation of the pole-core-block scheme for CLOSED bodies of
// revolution (interior meshes whose domain touches the axis r=0).
//
// Scheme (DEVELOPMENT.md §3.2a, simplified prototype path):
//   The interior of a closed body (r_s(z) >= 0, r=0 at the nose pole)
//   is split into TWO structured blocks sharing a J-interface:
//     ① core block  (pole collapse): j = 0 plane collapsed onto the
//        axis — ALL k nodes of the j=0 layer coincide at (0, 0, z_i).
//        Cells spanning j = 0..1 are WEDGES (degenerate hexes with a
//        zero-area j-min face); they are EXPLICITLY COUNTED (P3-style
//        accounting, §1.1/§3.2a: hex fraction < 100% is allowed only
//        with explicit degenerate counts).
//     ② outer block (regular O-grid annulus): from the core edge
//        r_core(z) = coreFraction * r_s(z) out to the body surface
//        r_s(z). All-hex except at a closed-nose station, where the
//        whole cross-section collapses to the pole POINT (an inherent
//        singularity of any closed-nose structured mesh — see the
//        feasibility notes in tests/test_pole_core.cpp).
//   Both blocks are periodic in K (circumferential modulo closure,
//   DEVELOPMENT §3.2) with the same (ni, nTheta) tangential extents,
//   so the shared J-interface is conformal 1-to-1 by construction.
//
// Input note (phase-2 relaxation of S1.1): the L0 Profile class
// enforces r > 0 along the chain — a PHASE-1 (external-domain)
// constraint. A closed body has r = 0 at the nose, so this prototype
// takes the body surface as a discretized z-indexed polyline
// (zSurf/rSurf, r >= 0 allowed) instead of a Profile. The production
// path (if this scheme is adopted) requires an S1.1 contract revision
// first (document-first rule, §0).
//
// L0/L1 boundary (DEVELOPMENT §4.1): includes ONLY L0 headers
// (block + quality edge numbering). Like sweep, this stage does not
// include any other L1 stage.
#pragma once

#include <cstdint>
#include <vector>

#include "core/block/block.hpp"

namespace revmesh {
namespace stages {

/// Input of the pole-core prototype: closed-body surface polyline +
/// axial stations + circumferential resolution + core split.
struct PoleCoreInput {
  /// Body-surface sample z-coordinates, strictly increasing. [m]
  std::vector<double> zSurf;
  /// Body-surface radii at zSurf, same size; r >= 0 everywhere
  /// (r = 0 allowed: closed pole, phase-2; r > 0 everywhere: flat
  /// end faces). At least one entry must be > 0. [m]
  std::vector<double> rSurf;
  /// Axial station z-coordinates of the blocks, strictly increasing,
  /// within [zSurf.front(), zSurf.back()]. [m]
  std::vector<double> zStations;
  /// Circumferential node count N_theta = periodic K extent.
  /// [dimensionless]
  int32_t nTheta = 64;
  /// Core split fraction f: r_core(z) = f * r_s(z), 0 < f < 1.
  /// [dimensionless]
  double coreFraction = 0.5;
  /// Radial cell layers of the core block (j = 0..nCoreLayers).
  /// [dimensionless]
  int32_t nCoreLayers = 4;
  /// Radial cell layers of the outer block (j = 0..nOuterLayers).
  /// [dimensionless]
  int32_t nOuterLayers = 8;
};

/// Explicit degenerate-cell accounting (P3-style, §3.2a: wedges must
/// be counted, never silently passed as hexes). A cell is degenerate
/// iff at least one of its six faces has zero area (all four face
/// nodes coincident or collinear).
struct PoleCoreCounts {
  /// Total cell count of the block (dimensionless).
  int64_t totalCells = 0;
  /// Cells with NO degenerate face — true hexes (dimensionless).
  int64_t hexCount = 0;
  /// Cells whose j-min face collapsed onto the axis: the pole
  /// wedges (dimensionless). Zero for the outer block by design.
  int64_t axisWedgeCount = 0;
  /// Cells whose i-min/i-max face collapsed to a point (closed
  /// nose/tail station where the whole cross-section shrinks to the
  /// axis) (dimensionless). A cell may be counted here AND in
  /// axisWedgeCount (core corner cells at the pole station).
  int64_t polePointCount = 0;
};

/// Result of the pole-core prototype: the two blocks + counts.
struct PoleCoreResult {
  /// L2 orchestration Status mirror (L1 stages must not include L2
  /// headers, DEVELOPMENT §4.1 rule 2 — mirrored codes are kept in
  /// sync by the L2 wrapper mapping them onto orchestration::Status).
  enum class Status {
    kOk = 0,          // both blocks generated
    kInvalidArgument, // invalid input (bad tables/counts/fraction)
  };

  /// Status of the run.
  Status status = Status::kInvalidArgument;
  /// ① pole-collapse core block (j=0 on the axis). Valid only on kOk;
  /// a 1x1x1 sentinel otherwise.
  block::Block core{1, 1, 1, false, false, true};
  /// ② outer O-grid annulus block (core edge -> body surface). Valid
  /// only on kOk; a 1x1x1 sentinel otherwise.
  block::Block outer{1, 1, 1, false, false, true};
  /// Explicit degenerate accounting, per block and combined.
  PoleCoreCounts coreCounts;
  PoleCoreCounts outerCounts;
  PoleCoreCounts totalCounts;
};

/// Generate the two-block pole-core interior mesh (§3.2a option A).
/// \param in pole-core input (surface polyline, stations, resolution)
/// \returns PoleCoreResult; on non-kOk status both blocks are 1x1x1
///          sentinels and all counts are zero
/// \pre in.zSurf strictly increasing, size >= 2; in.rSurf same size,
///      all >= 0, max > 0; in.zStations strictly increasing, size >= 2,
///      within the surface z-range; in.nTheta >= 3;
///      0 < in.coreFraction < 1; in.nCoreLayers >= 1;
///      in.nOuterLayers >= 1
/// \post On kOk:
///       core extents (ni, nCoreLayers+1, nTheta) with periodic K;
///       outer extents (ni, nOuterLayers+1, nTheta) with periodic K;
///       core node (i, 0, k) == (0, 0, z_i) for every k (pole
///       collapse — the whole j=0 layer sits on the axis);
///       core node (i, nCoreLayers, k) and outer node (i, 0, k) lie
///       at radius coreFraction * r_s(z_i) (the shared interface);
///       outer node (i, nOuterLayers, k) lies on the body surface
///       r_s(z_i);
///       counts satisfy hexCount + degenerates == totalCells per
///       block (degenerates explicitly counted, never hidden);
///       no allocation inside the node-fill loops (§4.6.3.5)
PoleCoreResult poleCoreMesh(const PoleCoreInput& in);

/// @brief L1 pole-core stage entry (prototype, §3.2a option A).
/// \param in pole-core input
/// \returns the two-block result (status carries the outcome; never
///          throws)
inline PoleCoreResult runPoleCore(const PoleCoreInput& in) {
  return poleCoreMesh(in);
}

} // namespace stages
} // namespace revmesh
