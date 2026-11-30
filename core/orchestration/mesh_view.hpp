// RevMesh L2/orchestration — BlockSet → io::MeshView adapter (TP-5).
//
// Layer note (DEVELOPMENT.md §4.1): this is the ONLY new L2 file of TP-5.
// It includes core/block (L2 -> L0 is legal) and presents each Block of a
// BlockSet as a pure-pointer io::MeshView for the L0 writers. The L0 io
// module never sees Block/BlockSet — the dependency direction stays
// strictly downward.
//
// Layout note (one permutation IS needed, same as quality's BlockAdapter):
// the io MeshView contract (core/io/writer.hpp) uses flat = i + ni*j +
// (ni*nj)*k (i fastest) — matching the .msh/VTU corner-assembly tables —
// while Block stores flat = i*nj*nk + j*nk + k (k fastest). A raw
// pointer view cannot serve both layouts at once, so the adapter
// materializes an io-layout copy once per block (one O(n) allocation
// pass outside every per-cell hot loop — §4.6.3 rule 5 boundary, the
// same discipline quality's BlockAdapter applies).
#pragma once

#include <cstdint>
#include <vector>

#include "core/block/block.hpp"
#include "core/io/writer.hpp"
#include "core/topology/blockset.hpp"

namespace revmesh {
namespace orchestration {

/// @brief Materialize one Block as a full io-layout MeshView (owned SoA
///        copies in the io storage contract; one O(n) pass per block,
///        outside any per-cell hot loop — §4.6.3 rule 5 boundary, same
///        discipline as quality's BlockAdapter permutation).
/// @param blk block to copy into io layout
/// @returns a MeshViewData owning x/y/z in io-contract layout plus the
///          corresponding io::MeshView (pointer fields view the owned
///          arrays; keep both alive for the writer call duration)
struct MeshViewData {
  /// @brief build the io-layout copy of the block.
  /// @param blk block to adapt (caller keeps it alive until this object
  ///        is destroyed — coordinates are copied, extents mirrored)
  explicit MeshViewData(const block::Block& blk) : view_{} {
    const int32_t ni = blk.grid().extent(0); // dimensionless
    const int32_t nj = blk.grid().extent(1); // dimensionless
    const int32_t nk = blk.grid().extent(2); // dimensionless
    view_.ni = ni;
    view_.nj = nj;
    view_.nk = nk;
    view_.kPeriodic = blk.grid().periodic(2);
    const std::size_t total = static_cast<std::size_t>(blk.nodeCount());
    // one-time reservation per construction (§4.6.3.5); the permute loop
    // below only writes
    x_.resize(total);
    y_.resize(total);
    z_.resize(total);
    // Permute Block storage (flat = i*nj*nk + j*nk + k, k fastest) into
    // the io storage contract (flat = i + ni*j + (ni*nj)*k, i fastest).
    const std::size_t si = static_cast<std::size_t>(ni);
    const std::size_t sj = static_cast<std::size_t>(nj);
    const std::size_t sk = static_cast<std::size_t>(nk);
    const auto& bx = blk.coordsX();
    const auto& by = blk.coordsY();
    const auto& bz = blk.coordsZ();
    for (std::size_t k = 0; k < sk; ++k) {
      for (std::size_t j = 0; j < sj; ++j) {
        for (std::size_t i = 0; i < si; ++i) {
          const std::size_t src = i * sj * sk + j * sk + k; // Block-flat
          const std::size_t dst = i + si * (j + sj * k);    // io-contract
          x_[dst] = bx[src];
          y_[dst] = by[src];
          z_[dst] = bz[src];
        }
      }
    }
    // MeshView pointer fields reference the owned arrays
    view_.x = x_.data();
    view_.y = y_.data();
    view_.z = z_.data();
  }

  /// @returns the io::MeshView over the owned arrays
  const io::MeshView& view() const noexcept { return view_; }

  std::vector<double> x_; // [m] io-layout SoA X (i fastest)
  std::vector<double> y_; // [m] io-layout SoA Y
  std::vector<double> z_; // [m] io-layout SoA Z
  io::MeshView view_;     // dimensionless: pointer view over x_/y_/z_
};

} // namespace orchestration
} // namespace revmesh
