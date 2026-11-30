// RevMesh L2/orchestration — M1 hand-written cylinder O-grid generation
// stage (SPEC_ALGORITHMS.md S2.1 M1 version + S2.4 sweep formulas).
//
// Single-block annular O-grid: inner boundary r=rIn (body surface), outer
// boundary r=rOut (far field), z in [0, zLen]; theta_k = 2*pi*k/nTheta with
// periodic K dimension (modulo wrap in IndexGrid, no duplicate nodes);
// uniform r_j and z_i; node coordinates written by closed-form analytic
// expressions. The setNode loop performs zero allocation (Block pre-sizes
// its SoA arrays at construction, DEVELOPMENT §4.6.3.5).
#pragma once

#include "core/orchestration/pipeline.hpp"

namespace revmesh {
namespace orchestration {

/// Generation stage: builds the single annular block into the BlockSet.
class CylinderStage : public PipelineStage {
public:
  /// @brief generate the annulus block per SPEC S2.1/S2.4.
  /// @param in config + (initially empty or reusable) block set
  /// @returns StageOutput: kOk on success; kInvalidConfig if Config is bad
  ///          (checked again defensively); kGenerationFailed if the
  ///          requested extents overflow int32 node indices
  /// @post on success the BlockSet holds one block with K-periodicity,
  ///       cellCount == nAxial * nRadial * nTheta, node coordinates
  ///       analytic; no allocation inside the node-fill loop
  StageOutput run(StageInput& in) override;

  /// @returns stage name [dimensionless]
  const char* name() const noexcept override { return "cylinder"; }
};

} // namespace orchestration
} // namespace revmesh
