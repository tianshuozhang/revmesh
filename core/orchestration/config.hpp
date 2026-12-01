// RevMesh L2/orchestration — Config schema with S7 default values
// (SPEC_ALGORITHMS.md S7; DEVELOPMENT.md §4.4: single layered Config as the
// only entry point; numerical knobs are configured, never hard-coded).
#pragma once

#include <cstdint>
#include <vector>

#include "core/orchestration/status.hpp"
#include "core/profile/segment.hpp"

namespace revmesh {
namespace orchestration {

/// Geometry sub-schema (F1 cylinder, M1 hand-written O-grid, SPEC S2.1).
/// M2 (TP-7): optional profile-based inner boundary. Backward compatible —
/// the default profileEnabled = false with an empty segment list means the
/// M1 cylinder path (rIn/rOut/zLen) stays exactly as before; all M1 tests
/// keep passing unchanged.
struct GeometryConfig {
  /// Inner boundary radius (cylinder surface). [m]
  /// Still the active inner boundary when profileEnabled = false.
  double rIn = 1.0;
  /// Outer boundary radius (far field). [m]
  /// Also the default far-field radius for profile mode (rFar).
  double rOut = 20.0;
  /// Axial length, z in [0, zLen]. [m]
  double zLen = 5.0;

  /// Profile sub-schema: explicit inner-boundary segments (M2, SPEC S1.1).
  /// When profileEnabled = true the far-field is rOut (S2.1) and rIn/zLen
  /// are ignored by the block2d path (kept for M1 backward compatibility).
  struct ProfileConfig {
    /// Whether the profile-based path is active (M2). [dimensionless flag]
    bool enabled = false;
    /// Line segments of the inner boundary, chain-ordered (S1.1). [m]
    std::vector<profile::LineSegment> lines;
    /// Arc segments of the inner boundary, chain-ordered (S1.1). [m],[rad]
    std::vector<profile::ArcSegment> arcs;
    /// Domain characteristic length for tolerance checks (S7: length scale
    /// = max radius when left at the 0 sentinel). [m]
    double scale = 0.0; // 0 = derive from rOut at build time
    /// First-layer (near-wall) thickness h1 (S7 default 1e-4). [m]
    double h1 = 1e-4;
    /// Growth rate g (S7 default 1.2) — DOCUMENTATION field: the actual
    /// growth rate is solved from h1/H/N_j per SPEC S2.2 (closed-form
    /// Newton); this default records the S7 reference magnitude.
    /// [dimensionless]
    double growthRate = 1.2;
    /// Axial station spacing target h_target (S1.1 discretization spacing;
    /// feeds block2d's station table). [m]
    double hTarget = 0.25;
    /// Surface sampling spacing for the sweep r_s(z) interpolation polyline
    /// (TP-8: dominant term of the surface-radius accuracy; tune jointly
    /// with hTarget — the DoD volume check < 1e-6 needs the surface polyline
    /// to resolve the geometry well below the station spacing). [m]
    double hSurface = 0.01;
  };
  ProfileConfig profile;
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
    if (geometry.profile.enabled) {
      if (geometry.profile.lines.empty() && geometry.profile.arcs.empty()) {
        if (field) { *field = "geometry.profile (empty segment list)"; }
        return Status::kInvalidConfig;
      }
      if (!(geometry.profile.h1 > 0.0)) {
        if (field) { *field = "geometry.profile.h1"; }
        return Status::kInvalidConfig;
      }
      if (!(geometry.profile.hTarget > 0.0)) {
        if (field) { *field = "geometry.profile.hTarget"; }
        return Status::kInvalidConfig;
      }
      if (!(geometry.profile.hSurface > 0.0)) {
        if (field) { *field = "geometry.profile.hSurface"; }
        return Status::kInvalidConfig;
      }
      if (!(geometry.profile.scale >= 0.0)) {
        if (field) { *field = "geometry.profile.scale"; }
        return Status::kInvalidConfig;
      }
    }
    return Status::kOk;
  }
};

} // namespace orchestration
} // namespace revmesh
