// RevMesh L0/quality — report data structure (DEVELOPMENT.md §4.4: no silent
// degradation — this struct is the machine-readable carrier of quality
// failures; logs are for humans, this is for machines).
#pragma once

#include <cstdint>

namespace revmesh {
namespace quality {

/// Per-cell quality flags for failure accounting (bitmask, dimensionless).
enum class CellFlag : uint32_t {
  kNone = 0,
  kInvertedVolume = 1u << 0,  ///< volume <= 0 (or below guard)
  kBadJacobian = 1u << 1,      ///< min-J below its threshold
  kBadSkewness = 1u << 2,      ///< max skewness above its threshold
  kBadOrthogonality = 1u << 3, ///< min orthogonality below its threshold
};

/// Batch quality report: six-metric aggregate + failure accounting.
/// All metrics dimensionless except volumes/thickness ([L^3], [L] in user
/// units). Totals are computed by deterministic serial reduction
/// (reduce.hpp) so repeated runs on identical input are bitwise identical.
struct QualityReport {
  /// Total cell count, dimensionless.
  int32_t cellCount = 0;
  /// Cells failing one or more threshold flags (CellFlag), dimensionless.
  int32_t failedCellCount = 0;

  /// Minimum normalized corner Jacobian over all cells, dimensionless.
  double jacobianMin = 0.0;
  /// Maximum equiangular skewness over all cells, dimensionless [0, 1].
  double skewnessMax = 0.0;
  /// Minimum face orthogonality over all cells, dimensionless [-1, 1].
  double orthogonalityMin = 0.0;
  /// Total volume, Kahan-summed, [L^3].
  double totalVolume = 0.0;
  /// Minimum first-layer thickness, [L] (user units).
  double firstLayerThicknessMin = 0.0;
  /// Median first-layer thickness, [L] (user units).
  double firstLayerThicknessMedian = 0.0;
  /// Maximum adjacent-cell volume ratio (two-directional), dimensionless.
  double volumeSmoothnessMax = 1.0;

  /// Thresholds used to classify failures (mirrored here so a report is
  /// self-describing; dimensionless). Defaults per DEVELOPMENT.md §7.1.
  double thresholdJacobian = 0.1;     ///< Knupp condition-number criterion
  double thresholdSkewness = 0.5;     ///< Fluent acceptable limit
  double thresholdOrthogonality = 0.15; ///< 3x Fluent hard limit 0.05

  /// \brief True when every cell passed all thresholds.
  /// \note Explicit, per §4.4: quality failure must be visible, not
  /// silently tolerated.
  bool allPassed() const {
    return failedCellCount == 0 && cellCount > 0;
  }
};

} // namespace quality
} // namespace revmesh
