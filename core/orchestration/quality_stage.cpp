// RevMesh L2/orchestration — quality stage implementation: L0 Block ->
// BlockLike adapter -> qualityReport, merged across blocks.
#include "core/orchestration/quality_stage.hpp"

#include "core/math/kahan.hpp"

namespace revmesh {
namespace orchestration {

BlockAdapter::BlockAdapter(const block::Block& blk)
    : nx_(blk.grid().extent(0)), ny_(blk.grid().extent(1)),
      nz_(blk.grid().extent(2)), kPeriodic_(blk.grid().periodic(2)),
      x_(static_cast<std::size_t>(nx_) * static_cast<std::size_t>(ny_) *
          static_cast<std::size_t>(nz_)),
      y_(x_.size()), z_(x_.size()) {
  // Permute i-major (k fastest, Block) -> i fastest (quality contract):
  // Block flat = i*nj*nk + j*nk + k; quality flat = i + ni*j + (ni*nj)*k.
  const std::size_t sx = static_cast<std::size_t>(nx_);
  const std::size_t sy = static_cast<std::size_t>(ny_);
  const std::size_t sk = static_cast<std::size_t>(nz_);
  const auto& bx = blk.coordsX();
  const auto& by = blk.coordsY();
  const auto& bz = blk.coordsZ();
  for (std::size_t k = 0; k < sk; ++k) {
    for (std::size_t j = 0; j < sy; ++j) {
      for (std::size_t i = 0; i < sx; ++i) {
        // Block-side flat id of node (i,j,k):
        const std::size_t src = i * sy * sk + j * sk + k;
        // quality-side flat id of node (i,j,k):
        const std::size_t dst = i + sx * (j + sy * k);
        x_[dst] = bx[static_cast<std::size_t>(src)];
        y_[dst] = by[static_cast<std::size_t>(src)];
        z_[dst] = bz[static_cast<std::size_t>(src)];
      }
    }
  }
}

StageOutput QualityStage::run(StageInput& in) {
  report_ = quality::QualityReport{}; // reset for this run

  const std::size_t blockCount = in.blocks.blockCount();
  if (blockCount == 0) {
    StageOutput out;
    out.status = Status::kQualityNotChecked; // explicit, not silent (§4.4)
    return out;
  }

  // Volume sum uses Kahan (DEVELOPMENT §4.6.3.2: 10^6+ cell sums must be
  // compensated; the per-report qualityReport totals are already
  // Kahan-summed internally, and here we merge across blocks with another
  // Kahan accumulator).
  math::KahanSum<double> volumeSum; // [m^3]

  bool first = true;
  for (std::size_t b = 0; b < blockCount; ++b) {
    const block::Block& blk = in.blocks.block(static_cast<int32_t>(b));
    if (blk.cellCount() == 0) {
      continue; // empty blocks contribute nothing
    }
    BlockAdapter view(blk);
    const quality::QualityReport r = quality::qualityReport(view);

    if (first) {
      report_ = r;
      first = false;
    } else {
      // worst-of merge across blocks (dimensionless metrics take min/max;
      // counts and failure accounting add; thresholds kept from the first).
      report_.cellCount += r.cellCount; // int32 add: totals << 2^31 here
      report_.failedCellCount += r.failedCellCount;
      if (r.jacobianMin < report_.jacobianMin) {
        report_.jacobianMin = r.jacobianMin;
      }
      if (r.skewnessMax > report_.skewnessMax) {
        report_.skewnessMax = r.skewnessMax;
      }
      if (r.orthogonalityMin < report_.orthogonalityMin) {
        report_.orthogonalityMin = r.orthogonalityMin;
      }
      if (r.firstLayerThicknessMin < report_.firstLayerThicknessMin) {
        report_.firstLayerThicknessMin = r.firstLayerThicknessMin;
      }
      if (r.firstLayerThicknessMedian < report_.firstLayerThicknessMedian) {
        report_.firstLayerThicknessMedian = r.firstLayerThicknessMedian;
      }
      if (r.volumeSmoothnessMax > report_.volumeSmoothnessMax) {
        report_.volumeSmoothnessMax = r.volumeSmoothnessMax;
      }
    }
    volumeSum.add(r.totalVolume); // [m^3]
  }

  report_.totalVolume = volumeSum.value(); // [m^3]

  StageOutput out;
  out.metrics.cellCount = report_.cellCount;
  out.metrics.nodeCount = in.blocks.totalNodeCount();
  if (report_.cellCount == 0) {
    out.status = Status::kQualityNotChecked; // no cells to check
  } else {
    out.status = Status::kOk;
  }
  return out;
}

} // namespace orchestration
} // namespace revmesh
