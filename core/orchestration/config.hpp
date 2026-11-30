// RevMesh L2/orchestration — Config schema with S7 default values
// (SPEC_ALGORITHMS.md S7; DEVELOPMENT.md §4.4: single layered Config as the
// only entry point; numerical knobs are configured, never hard-coded).
#pragma once

#include "core/orchestration/status.hpp"

namespace revmesh {
namespace orchestration {

/// Geometry sub-schema (F1 cylinder, M1 hand-written O-grid, SPEC S2.1).
struct GeometryConfig {
  /// Inner boundary radius (cylinder surface). [m]
  double rIn = 1.0;
  /// Outer boundary radius (far field). [m]
  double rOut = 20.0;
  /// Axial length, z in [0, zLen]. [m]
  double zLen = 5.0;
};

/// Resolution sub-schema (node counts; cells = product of extents).
struct ResolutionConfig {
  /// Circumferential node count N_theta (periodic K dim). [dimensionless]
  int32_t nTheta = 64;
  /// Radial node count N_j (nodes, so N_j - 1 radial cell layers). [dimensionless]
  int32_t nRadial = 32;
  /// Axial node count N_i (nodes, so N_i - 1 axial cell layers). [dimensionless]
  int32_t nAxial = 16;
};

/// Smoothing sub-schema (stored but unused this TP — the elliptic smoother
/// is M3; knobs live in Config now so schema is stable, SPEC S7).
struct SmoothingConfig {
  /// Max smoother iterations. [dimensionless]
  int32_t maxIter = 500;
  /// Convergence tolerance (relative to domain scale). [dimensionless]
  double convergeTol = 1e-8;
};

/// Output sub-schema (writer arrives TP-5; only the path/format are kept).
struct OutputConfig {
  /// Output file path stem. [path]
  const char* path = "revmesh";
  /// Output format name. [dimensionless]
  const char* format = "msh";
};

/// Layered pipeline configuration (single entry point, DEVELOPMENT §4.4).
struct Config {
  GeometryConfig geometry;
  ResolutionConfig resolution;
  SmoothingConfig smoothing; // unused this TP (M3)
  OutputConfig output;

  /// @brief validate the schema values (never aborts on user data,
  ///        DEVELOPMENT §4.6.5).
  /// @returns kOk or kInvalidConfig with the failing field in `field`
  /// @post on failure, field names the first offending field
  Status validate(const char** field = nullptr) const noexcept {
    const ResolutionConfig& r = resolution;
    if (!(geometry.rIn > 0.0)) {
      if (field) { *field = "geometry.rIn"; }
      return Status::kInvalidConfig;
    }
    if (!(geometry.rOut > geometry.rIn)) {
      if (field) { *field = "geometry.rOut"; }
      return Status::kInvalidConfig;
    }
    if (!(geometry.zLen > 0.0)) {
      if (field) { *field = "geometry.zLen"; }
      return Status::kInvalidConfig;
    }
    if (r.nTheta < 4) {
      if (field) { *field = "resolution.nTheta"; }
      return Status::kInvalidConfig;
    }
    if (r.nRadial < 2) {
      if (field) { *field = "resolution.nRadial"; }
      return Status::kInvalidConfig;
    }
    if (r.nAxial < 2) {
      if (field) { *field = "resolution.nAxial"; }
      return Status::kInvalidConfig;
    }
    return Status::kOk;
  }
};

} // namespace orchestration
} // namespace revmesh
