// RevMesh L1 stage — block2d: 2D meridional-section block layout for the
// single-block O-grid topology (SPEC_ALGORITHMS.md S2.1–S2.3).
//
// Responsibilities:
//   S2.2  radial distribution via math::radialDistribution (geometric
//         stretching; h1/H/N_j come straight from the caller);
//   S2.3  axial (i-direction) station table with boundaries FORCIBLY
//         aligned to profile corner z-coordinates ("拐点柱面……轴向分段
//         边界强制对齐拐点 z 坐标……不产生额外块" — corners only shape
//         the i-distribution, no extra blocks);
//   S2.1  the layout is the parameter set of the single-block O-grid
//         cross-section (this TP delivers the description; the sweep that
//         turns it into a 3D block is TP-8).
//
// L0/L1 boundary (DEVELOPMENT §4.1): this header includes ONLY L0 headers
// (math/profile). It is a component, not an orchestration PipelineStage:
// the StageInput/StageOutput plumbing lives in L2 and will be wired in
// TP-8's sweep generalization; the stage contract for block2d/sweep is
// scheduled for freezing at M2 exit (API_CONTRACTS §8, TP-9).
#pragma once

#include <cstddef>
#include <vector>

#include "core/math/radial.hpp"
#include "core/profile/profile.hpp"
#include "core/profile/segment.hpp"

namespace revmesh {
namespace stages {

/// L0 friction note: profile::ProfileSegment exposes no RTTI-free type
/// tag, so the axial station table needs the arc-length path mapping z :=
/// z(s) — this stage therefore discretizes each segment and maps corner
/// indices to z via Profile::refine() samples instead of a per-segment-type
/// switch (avoids dynamic_cast chains in L1; §4.6.2 RTTI restriction).
struct Block2dInput {
  /// Inner boundary (body surface). Not default-constructible (Profile has
  /// no default ctor) — construct with a profile, then set the scalars.
  explicit Block2dInput(profile::Profile prof) : profile(std::move(prof)) {}
  profile::Profile profile;
  /// Far-field radius R_far (S2.1: outer boundary of the annular half-plane
  /// domain, default 20x max radius per S7). [m]
  double rFar = 20.0;
  /// First-layer (near-wall) radial thickness h1 (S7 default 1e-4). [m]
  double h1 = 1e-4;
  /// Radial interval count N_j (S7 default 32; from L2 resolution.nRadial).
  std::size_t nRadial = 32;
  /// Axial station spacing target (from L2 h_target; S1.1 discretization
  /// spacing). [m]
  double hTarget = 0.25;
};

/// Result layout: parameter set of the single-block O-grid cross-section.
struct Block2dResult {
  /// L2 orchestration Status mirror (L1 stages must not include L2
  /// headers, DEVELOPMENT §4.1 rule 2 — mirrored codes are kept in sync
  /// by the L2 wrapper mapping them onto orchestration::Status).
  enum class Status {
    kOk = 0,             // layout produced
    kInvalidArgument,     // invalid input (empty profile, bad radii, h1, ...)
    kGeometryUnsupported, // non-monotone z path (z must increase for the
                         // axial station table; bell shapes arrive with the
                         // sweep generalization in TP-8)
  };

  /// Radial node coordinates r_j, j = 0..N_j (r_0 = r_max of the profile
  /// at the station sweep, r_{N_j} = rFar). [m]
  std::vector<double> rNodes;
  /// Axial station z-coordinates, strictly increasing, z[0] = z_min of the
  /// profile, z[last] = z_max; corner z-coordinates are exact members
  /// (S2.3 forced alignment). [m]
  std::vector<double> zStations;
  /// Corner z-coordinates that were forced into zStations (subset of
  /// zStations; empty when the profile has no corners — F1). [m]
  std::vector<double> cornerZ;
  /// Solved growth rate of the radial distribution (1.0 on the uniform
  /// branch). [dimensionless]
  double growthRate = 1.0;
  /// True iff the radial distribution fell back to uniform (h1*N_j >= H).
  bool radialUniform = false;
  /// Status of the run.
  Status status = Status::kInvalidArgument;
};

/// Compute the cross-section block layout.
/// \param in input (profile, far-field radius, radial parameters)
/// \returns Block2dResult; on non-kOk status the vectors are empty
/// \pre !in.profile.empty(), in.rFar > 0, in.h1 > 0, in.nRadial >= 1,
///      in.hTarget > 0
/// \post On kOk: rNodes.size() == nRadial + 1, rNodes back == rFar exactly,
///       rNodes strictly increasing; zStations strictly increasing with
///       endpoints at the profile z-extent; every profile corner z appears
///       in zStations within 1e-12 [m] (S2.3, DoD ③)
Block2dResult block2dLayout(const Block2dInput& in);

/// @brief L1 block2d stage (first real stage in core/stages/).
/// \param in input (profile + spacing parameters)
/// \returns the layout (status field carries the outcome; never throws)
inline Block2dResult runBlock2d(const Block2dInput& in) { return block2dLayout(in); }

} // namespace stages
} // namespace revmesh
