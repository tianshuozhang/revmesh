// RevMesh L2/orchestration — quality evaluation stage: adapts a L0 Block
// to the quality::BlockLike concept and stores the QualityReport.
//
// Adapter note (L0 friction point): core/block::Block exposes
// nodeCount() (int64) and coordsX/Y/Z() (vector<double>&) while the
// quality::BlockLike concept requires nodeCount() (int32) and x()/y()/z()
// (const double*), plus nx()/ny()/nz() — the names and return types do not
// align, so a thin view struct adapts Block to the concept without
// modifying the frozen L0 interfaces.
#pragma once

#include "core/orchestration/pipeline.hpp"
#include "core/quality/reduce.hpp"
#include "core/quality/report.hpp"

namespace revmesh {
namespace orchestration {

/// Adapts a revmesh::block::Block to quality::BlockLike.
///
/// Layout note (the second L0 friction point): Block stores nodes in
/// i-major order idx = i*nj*nk + j*nk + k (k fastest), while the frozen
/// quality storage contract (edge_numbering.hpp) is idx = i + ni*j +
/// (ni*nj)*k (i fastest). The adapter therefore performs a one-time
/// layout permutation into owned buffers (O(n) copy, one allocation per
/// block per quality run — outside any per-cell hot loop, §4.6.3 rule 5
/// boundary) instead of re-freezing either convention.
struct BlockAdapter {
  /// @param blk block to view and permute (caller keeps it alive)
  /// @post owned x_/y_/z_ buffers hold the block's coordinates in the
  ///       quality storage contract layout
  explicit BlockAdapter(const block::Block& blk);

  /// @returns node count along i (local xi), dimensionless.
  /// @note int32 by concept contract: block-local extents never exceed
  ///       int32 (DEVELOPMENT §4.6.3.4); quality uses node counts.
  int32_t nodeCount() const noexcept { return nx_ * ny_ * nz_; }

  const double* x() const noexcept { return x_.data(); } // [m] SoA X
  const double* y() const noexcept { return y_.data(); } // [m] SoA Y
  const double* z() const noexcept { return z_.data(); } // [m] SoA Z
  int32_t nx() const noexcept { return nx_; }     // dimensionless
  int32_t ny() const noexcept { return ny_; }     // dimensionless
  int32_t nz() const noexcept { return nz_; }     // dimensionless
  /// @brief k-dimension periodicity (see reduce.hpp BlockLike).
  /// @note The cylinder O-grid block is K-periodic (circumferential
  ///       closure); qualityReport then counts nz cells along k and
  ///       wraps the k+1 corner gather modulo nz.
  bool kPeriodic() const noexcept { return kPeriodic_; }

private:
  int32_t nx_;          // dimensionless extent along I (axial)
  int32_t ny_;          // dimensionless extent along J (radial)
  int32_t nz_;          // dimensionless extent along K (circumferential)
  bool kPeriodic_;      // dimensionless: K periodic flag from the block
  std::vector<double> x_; // [m] permuted SoA X (quality layout)
  std::vector<double> y_; // [m] permuted SoA Y
  std::vector<double> z_; // [m] permuted SoA Z
};

/// Quality evaluation stage: runs quality::qualityReport over every block
/// in the BlockSet and merges the reports (worst-of + Kahan volume sum).
class QualityStage : public PipelineStage {
public:
  /// @brief evaluate quality of all blocks.
  /// @param in config + block set produced by generation stages
  /// @returns StageOutput with the aggregate QualityReport stored in
  ///          `report`; kQualityNotChecked if there are no blocks/cells
  ///          (explicit, not silent — §4.4); kOk otherwise
  /// @post report() holds the merged QualityReport of the last run
  StageOutput run(StageInput& in) override;

  /// @returns the merged QualityReport of the last run [report]
  const quality::QualityReport& report() const noexcept { return report_; }

  /// @returns stage name [dimensionless]
  const char* name() const noexcept override { return "quality"; }

private:
  quality::QualityReport report_; // last-run merged report
};

} // namespace orchestration
} // namespace revmesh
