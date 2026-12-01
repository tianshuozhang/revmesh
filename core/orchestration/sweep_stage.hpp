// RevMesh L2/orchestration — profile-based generation stage (TP-8):
// block2d (S2.1–S2.3 cross-section layout) -> sweep (S2.4) for an arbitrary
// body-of-revolution profile.
//
// This is the M2 generalization of the M1 hand-written CylinderStage: when
// Config.geometry.profile.enabled is true, the pipeline should use
// SweepStage instead of CylinderStage (the CLI wires exactly that
// alternative; CylinderStage remains untouched as the M1 compatibility
// path — its 8+2 tests keep passing unchanged).
//
// Layering (DEVELOPMENT §4.1): this L2 stage includes L1 stages (legal,
// L2 -> L1) and glues them through plain data (Block2dResult -> SweepInput
// field copies) because L1 stages must not include each other (§4.1 rule
// 2); the L2 layer is the designated place for the inter-stage data
// contract (frozen at M2 exit per API_CONTRACTS §8).
#pragma once

#include "core/orchestration/pipeline.hpp"
#include "core/stages/block2d.hpp"
#include "core/stages/sweep.hpp"

namespace revmesh {
namespace orchestration {

/// Generation stage: profile -> block2d layout -> swept 3D block.
///
/// Config usage:
///   geometry.profile.lines/arcs/scale — the inner-boundary chain (S1.1);
///   geometry.rOut                      — far-field radius rFar (S2.1);
///   geometry.profile.h1                — first-layer radial thickness (S2.2);
///   geometry.profile.hTarget           — axial station spacing (S1.1);
///   geometry.profile.hSurface          — sweep surface sampling spacing;
///   resolution.nRadial                 — radial interval count N_j;
///   resolution.nTheta                  — circumferential node count N_theta.
///   (resolution.nAxial is NOT used by this stage: the axial node count
///   comes from the block2d station table, i.e. from hTarget and the
///   profile z-extent with forced corner alignment, S2.3.)
class SweepStage : public PipelineStage {
public:
  /// @brief run block2d + sweep and add the resulting block to the BlockSet.
  /// @param in config + (initially empty) block set
  /// @returns StageOutput: kOk on success; kInvalidConfig on bad Config;
  ///          kGenerationFailed if block2d/sweep report geometry failures
  ///          (non-monotone z, empty profile after construction, ...);
  ///          kStageError on unexpected internal state
  /// @post on success the BlockSet holds one K-periodic block with
  ///       cellCount == (ni-1)*(nj-1)*nTheta where ni = station count,
  ///       nj = nRadial+1; no allocation inside the sweep node-fill loop
  StageOutput run(StageInput& in) override;

  /// @returns the block2d layout of the last successful run (for tests and
  ///          benchmark telemetry; empty vectors before the first run)
  const stages::Block2dResult& layout() const noexcept { return layout_; }

  /// @returns stage name [dimensionless]
  const char* name() const noexcept override { return "sweep"; }

private:
  stages::Block2dResult layout_; // last-run block2d result (L1 data)
};

} // namespace orchestration
} // namespace revmesh
