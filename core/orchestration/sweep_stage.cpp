// RevMesh L2/orchestration — SweepStage implementation: Config ->
// Block2dInput -> block2dLayout -> SweepInput -> sweepBlock -> BlockSet.
#include "core/orchestration/sweep_stage.hpp"

#include <utility>

namespace revmesh {
namespace orchestration {

StageOutput SweepStage::run(StageInput& in) {
  layout_ = stages::Block2dResult{}; // reset for this run

  const Config& cfg = in.cfg;
  if (cfg.validate() != Status::kOk) {
    StageOutput out;
    out.status = Status::kInvalidConfig;
    return out;
  }
  const GeometryConfig::ProfileConfig& pc = cfg.geometry.profile;
  if (!pc.enabled) {
    // Wiring contract: SweepStage is only registered on the profile path;
    // arriving here with a disabled profile is a pipeline assembly error,
    // not a user data error (explicit, §4.4).
    StageOutput out;
    out.status = Status::kStageError;
    return out;
  }

  // ---- Config -> Block2dInput -------------------------------------------
  // Profile scale: 0 sentinel means "derive at build time" (S7: length scale
  // = max radius; the far-field radius is a sane monotone proxy here).
  const double scale = pc.scale > 0.0 ? pc.scale : cfg.geometry.rOut; // [m]
  stages::Block2dInput b2in(
      profile::Profile(pc.lines, pc.arcs, scale));
  b2in.rFar = cfg.geometry.rOut; // [m] S2.1 far field = rOut on this path
  b2in.h1 = pc.h1;               // [m]
  b2in.nRadial =
      static_cast<std::size_t>(cfg.resolution.nRadial); // dimensionless
  b2in.hTarget = pc.hTarget;     // [m]

  // ---- block2d (S2.1–S2.3) ------------------------------------------------
  const stages::Block2dResult layout = stages::block2dLayout(b2in);
  if (layout.status != stages::Block2dResult::Status::kOk) {
    StageOutput out;
    out.status = layout.status ==
                         stages::Block2dResult::Status::kGeometryUnsupported
                     ? Status::kGenerationFailed
                     : Status::kInvalidConfig;
    return out;
  }
  layout_ = layout;

  // ---- Block2dResult -> SweepInput (plain-data handoff, §4.1 rule 2) ----
  stages::SweepInput swin(profile::Profile(pc.lines, pc.arcs, scale));
  swin.rNodes = layout.rNodes;   // [m] absolute radii (shape-only use)
  swin.zStations = layout.zStations; // [m] corner-aligned stations (S2.3)
  swin.rFar = b2in.rFar;         // [m]
  swin.nTheta = cfg.resolution.nTheta; // dimensionless
  swin.hSurface = pc.hSurface;   // [m]

  // ---- sweep (S2.4) --------------------------------------------------------
  stages::SweepResult swept = stages::sweepBlock(swin);
  if (swept.status != stages::SweepResult::Status::kOk) {
    StageOutput out;
    out.status = swept.status ==
                         stages::SweepResult::Status::kGeometryUnsupported
                     ? Status::kGenerationFailed
                     : Status::kInvalidConfig;
    return out;
  }

  StageOutput out;
  out.metrics.nodeCount = swept.block.nodeCount();
  out.metrics.cellCount = swept.block.cellCount();
  in.blocks.addBlock(std::move(swept.block));
  out.status = Status::kOk;
  return out;
}

} // namespace orchestration
} // namespace revmesh
