#pragma once

#include <vector>

#include "core/block/index.hpp"

namespace revmesh {
namespace block {

/// @brief Structured hex block: (I,J,K) extents + periodicity + SoA
/// coordinate arrays (DEVELOPMENT §3.2, §4.6.3.3: coordinates stored as
/// separate x[]/y[]/z[] arrays; interleaved AoS is forbidden in L0).
/// Not polymorphic on purpose — a data structure, not a pipeline stage.
class Block {
public:
  /// @param ni node count along I (axial)
  /// @param nj node count along J (radial)
  /// @param nk node count along K (circumferential)
  /// @param perI periodic flag of I dimension
  /// @param perJ periodic flag of J dimension
  /// @param perK periodic flag of K dimension
  /// @pre ni,nj,nk >= 1
  /// @post coordinate arrays are sized nodeCount() and zero-initialized;
  ///       no allocation happens after construction (§4.6.3.5)
  Block(int32_t ni, int32_t nj, int32_t nk, bool perI, bool perJ, bool perK)
      : grid_(ni, nj, nk, perI, perJ, perK) {
    // one-time capacity reservation at block creation; inner sweep loops
    // then only write (§4.6.3.5 loop-allocation ban)
    const int64_t total = grid_.nodeCount();
    // int64 -> size_t: node totals are positive and < 2^63, safe
    const std::size_t n = static_cast<std::size_t>(total);
    x_.resize(n);
    y_.resize(n);
    z_.resize(n);
  }

  /// @returns the index/extent/periodic descriptor of this block
  constexpr const IndexGrid& grid() const noexcept { return grid_; }

  /// @returns total node count of the block
  constexpr int64_t nodeCount() const noexcept { return grid_.nodeCount(); }

  /// @returns total cell count of the block
  constexpr int64_t cellCount() const noexcept { return grid_.cellCount(); }

  /// @brief write one node coordinate (no allocation: arrays are
  ///        pre-sized in the constructor)
  /// @param i I index (may be wrapped if periodic)
  /// @param j J index
  /// @param k K index
  /// @param px X coordinate [m]
  /// @param py Y coordinate [m]
  /// @param pz Z coordinate [m]
  /// @post node (i,j,k) holds (px,py,pz); flat id via grid().flat()
  void setNode(int32_t i, int32_t j, int32_t k, double px, double py,
               double pz) noexcept {
    const int64_t f = grid_.flat(i, j, k);
    // int64 -> size_t: f is a valid non-negative flat id
    const std::size_t s = static_cast<std::size_t>(f);
    x_[s] = px;
    y_[s] = py;
    z_[s] = pz;
  }

  /// @brief read one node's coordinates (no allocation on this path —
  ///        returns a small trivially-copyable struct, no container is
  ///        constructed)
  /// @param i I index
  /// @param j J index
  /// @param k K index
  /// @returns the coordinates of node (i,j,k) in [m]
  NodePoint node(int32_t i, int32_t j, int32_t k) const noexcept {
    const int64_t f = grid_.flat(i, j, k);
    // int64 -> size_t: f is a valid non-negative flat id
    const std::size_t s = static_cast<std::size_t>(f);
    return NodePoint{x_[s], y_[s], z_[s]};
  }

  /// @returns direct const access to the SoA coordinate arrays
  /// @note flat ordering: idx(i,j,k) = i*nj*nk + j*nk + k
  const std::vector<double>& coordsX() const noexcept { return x_; }
  const std::vector<double>& coordsY() const noexcept { return y_; }
  const std::vector<double>& coordsZ() const noexcept { return z_; }

private:
  IndexGrid grid_;           // dimensionless extents + periodicity
  std::vector<double> x_;   // [m] SoA node X coordinates
  std::vector<double> y_;   // [m] SoA node Y coordinates
  std::vector<double> z_;   // [m] SoA node Z coordinates
};

} // namespace block
} // namespace revmesh
