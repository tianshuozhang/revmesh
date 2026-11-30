// RevMesh L2/orchestration — central Status error codes for the pipeline
// layer (DEVELOPMENT.md §4.6.5: error codes are centrally defined in one
// header per layer; bool returns are reserved for true predicates).
//
// This is the L2 enum, deliberately distinct from the L0
// revmesh::topology::Status (DEVELOPMENT §4.4: L2 carries pipeline-level
// failures — config, stage execution, quality policy — while L0 codes cover
// kernel-level validation).
#pragma once

namespace revmesh {
namespace orchestration {

/// Pipeline-level error codes (all dimensionless).
enum class Status {
  kOk = 0,            // operation succeeded
  kInvalidConfig,     // Config::validate failed (bad geometry/resolution)
  kGenerationFailed,  // a generation stage failed to produce its block
  kQualityNotChecked, // quality stage ran with no cells to evaluate
  kQualityFailed,     // quality thresholds violated (no silent degradation)
  kStageError,        // unexpected stage failure not covered above
};

/// Human-readable name of a Status value (for CLI/test output).
/// @param s status to name
/// @returns static string, never null
inline const char* statusName(Status s) noexcept {
  switch (s) {
  case Status::kOk:
    return "kOk";
  case Status::kInvalidConfig:
    return "kInvalidConfig";
  case Status::kGenerationFailed:
    return "kGenerationFailed";
  case Status::kQualityNotChecked:
    return "kQualityNotChecked";
  case Status::kQualityFailed:
    return "kQualityFailed";
  case Status::kStageError:
    return "kStageError";
  }
  return "kUnknown";
}

} // namespace orchestration
} // namespace revmesh
