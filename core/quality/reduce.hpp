// RevMesh L0/quality — deterministic serial reduction + batch entry points.
//
// File-boundary note: TP-2 (core/block) is in parallel development and is
// deliberately not included. The batch layer accepts either raw SoA node
// arrays (pointer + grid dims) or any BlockLike type satisfying the concept
// below (nodeCount() + coordinate access). The concrete Block adapter is a
// later TP (integration) deliverable.
//
// Determinism (DEVELOPMENT.md §4.6.3.7): reduction order is fixed (cells in
// index order, sums via Kahan), so identical input produces bitwise-identical
// reports. The OpenMP version (S5) must reproduce these serial gold values
// via deterministic reduction; this file is the serial gold reference.
#pragma once

#include <concepts>
#include <cstddef>

#include "core/quality/metrics.hpp"
#include "core/quality/report.hpp"

namespace revmesh {
namespace quality {
namespace detail {

/// Kahan-compensated accumulator (§4.6.3.2). Usage: add() in fixed order.
class KahanSum {
public:
  /// \param value addend (any unit)
  void add(double value) {
    const double y = value - comp_;
    const double t = sum_ + y;
    comp_ = (t - sum_) - y;
    sum_ = t;
  }
  /// \returns compensated sum (unit of the addends)
  double value() const { return sum_; }

private:
  double sum_ = 0.0;
  double comp_ = 0.0;
};

} // namespace detail

/// \brief Batch quality report over a structured hexahedral node grid
/// stored as raw SoA arrays (i-major, then j, then k; see
/// edge_numbering.hpp for the storage contract).
/// \param x node x-coordinates [L], nx*ny*nz entries
/// \param y node y-coordinates [L], same count
/// \param z node z-coordinates [L], same count
/// \param nx node count along i (local xi), dimensionless, >= 2
/// \param ny node count along j (local eta), dimensionless, >= 2
/// \param nz node count along k (local zeta), dimensionless, >= 2
/// \param neighborLink describes face adjacency (see below), may be null
/// \returns QualityReport with deterministic serial-reduced aggregates
/// \note firstLayerThickness is reported for the j=0 -> j=1 column pair
/// (near-wall interpretation, SPEC S5); volumeSmoothness is the max
/// adjacent-volume ratio across i-face neighbors (and, when neighborLink
/// is provided, j/k neighbors too).
/// \note neighborLink semantics: an optional array of cellCount entries
/// giving the flat neighbor-cell index across the i+ face (-1 = none);
/// null means only in-grid i/j/k adjacency is used. Reserved for the
/// multi-block adapter (integration TP); in-grid adjacency is symmetric
/// complete for a single grid.
QualityReport qualityReport(const double* x, const double* y,
                           const double* z, int32_t nx, int32_t ny,
                           int32_t nz, const int32_t* neighborLink);

/// Concept: a minimal block-like view exposing node count and SoA
/// coordinate access. Satisfying this is all quality needs (keeps TP-3
/// decoupled from core/block).
template <typename BlockLikeT>
concept BlockLike = requires(const BlockLikeT b) {
  { b.nodeCount() } -> std::same_as<int32_t>;
  { b.x() } -> std::convertible_to<const double*>;
  { b.y() } -> std::convertible_to<const double*>;
  { b.z() } -> std::convertible_to<const double*>;
  { b.nx() } -> std::same_as<int32_t>;
  { b.ny() } -> std::same_as<int32_t>;
  { b.nz() } -> std::same_as<int32_t>;
};

/// \brief Template batch entry for any BlockLike view.
/// \param block a block-like SoA node grid view
/// \param neighborLink optional i+ face neighbor flat-cell indices
/// (cellCount entries, -1 = none), may be null
/// \returns QualityReport (deterministic serial reduction)
template <BlockLike BlockLikeT>
QualityReport qualityReport(const BlockLikeT& block,
                            const int32_t* neighborLink = nullptr) {
  return qualityReport(block.x(), block.y(), block.z(), block.nx(),
                      block.ny(), block.nz(), neighborLink);
}

} // namespace quality
} // namespace revmesh
