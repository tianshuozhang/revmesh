#pragma once

#include "core/topology/topology.hpp"

namespace revmesh {
namespace topology {

/// @brief Explicit periodic boundary declaration at the topology layer.
/// The k=0 / k=nk-1 modulo handling itself already lives in
/// core/block/index.hpp (IndexGrid::wrap); this type makes the intent
/// "block X is circumferentially periodic" an explicit, queryable
/// topology statement.
///
/// @note A block whose K dimension is periodic closes on itself and does
///       NOT need an InterfaceFace for the circumferential closure
///       (§3.2: no duplicate-node merging problem).
struct PeriodicPair {
  int32_t block = -1;  // [dimensionless] id of the periodic block
  Face face = Face::kKMin; // low side of the periodic pair
  int32_t dualBlock = -1;  // [dimensionless] dual block id (== block for
                           // self-closed circumferential periodicity)
  Face dualFace = Face::kKMax; // high side of the periodic pair

  /// @returns true iff both sides of the pair are assigned
  /// @note a true predicate, allowed to be bool (§4.6.5)
  bool complete() const noexcept { return block >= 0 && dualBlock >= 0; }

  /// @returns true iff this pair closes a block onto itself
  /// @note a true predicate, allowed to be bool (§4.6.5)
  bool selfClosed() const noexcept { return block == dualBlock; }
};

/// @brief Table of periodic declarations over a block set.
class PeriodicTopology {
public:
  /// @param pair fully-populated periodic pair
  /// @post the pair is stored
  void addPeriodicPair(const PeriodicPair& pair) { pairs_.push_back(pair); }

  /// @returns number of stored periodic pairs
  std::size_t size() const noexcept { return pairs_.size(); }

  /// @returns read access to the stored pairs
  const std::vector<PeriodicPair>& pairs() const noexcept { return pairs_; }

  /// @brief validate: every pair must be complete and, when self-closed,
  ///        must couple kMin with kMax of the same block's periodic K dim.
  /// @param grids per-block grids, indexed by block id
  /// @returns kOk, or kInvalidArgument on malformed/missing entries
  Status validate(const std::vector<block::IndexGrid>& grids) const {
    for (const PeriodicPair& p : pairs_) {
      if (!p.complete() ||
          static_cast<std::size_t>(p.block) >= grids.size() ||
          static_cast<std::size_t>(p.dualBlock) >= grids.size()) {
        return Status::kInvalidArgument;
      }
      if (p.selfClosed()) {
        // self-closure must couple the two K faces of a periodic K dim
        const bool kminMax =
            (p.face == Face::kKMin && p.dualFace == Face::kKMax);
        const bool kmaxMin =
            (p.face == Face::kKMax && p.dualFace == Face::kKMin);
        if (!kminMax && !kmaxMin) {
          return Status::kInvalidArgument;
        }
        if (!grids[static_cast<std::size_t>(p.block)].periodic(2)) {
          return Status::kInvalidArgument;
        }
      }
    }
    return Status::kOk;
  }

private:
  std::vector<PeriodicPair> pairs_; // dimensionless: periodic declarations
};

} // namespace topology
} // namespace revmesh
