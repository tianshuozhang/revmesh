#pragma once

#include <cstdint>
#include <utility>
#include <vector>

#include "core/block/block.hpp"
#include "core/topology/topology.hpp"

namespace revmesh {
namespace topology {

/// @brief BlockSet — the pipeline currency (DEVELOPMENT §4.2): the list of
/// all blocks plus the stitching topology, plus global numbering tables.
/// Global ids are assigned by block-order prefix sums (M1 simple scheme).
class BlockSet {
public:
  /// @brief append a block and register it with the topology
  /// @param block the block to add (moved in)
  /// @returns the id assigned to the block (= index in blocks_)
  /// @post topology knows the new id; prefix-sum tables are refreshed
  int32_t addBlock(block::Block&& b) {
    const int32_t id = static_cast<int32_t>(blocks_.size());
    // size_t -> int32_t: M1/M2 block counts are far below 2^31
    blocks_.push_back(std::move(b));
    topo_.registerBlock(id);
    rebuildPrefixSums();
    return id;
  }

  /// @returns number of blocks
  std::size_t blockCount() const noexcept { return blocks_.size(); }

  /// @returns read/write access to the topology table
  Topology& topology() noexcept { return topo_; }

  /// @returns read access to the topology table
  const Topology& topology() const noexcept { return topo_; }

  /// @returns read access to a block
  /// @pre 0 <= id < blockCount()
  const block::Block& block(int32_t id) const noexcept {
    return blocks_[static_cast<std::size_t>(id)];
  }

  /// @returns read/write access to a block
  /// @pre 0 <= id < blockCount()
  block::Block& block(int32_t id) noexcept {
    return blocks_[static_cast<std::size_t>(id)];
  }

  /// @returns global node id of (blockId, localNode) — M1 scheme:
  ///          block-order prefix sums (each block owns a disjoint range)
  /// @param blockId owning block id
  /// @param localNode flat local node id within the block
  /// @pre 0 <= blockId < blockCount(); 0 <= localNode < nodeCount
  int64_t nodeGlobalId(int32_t blockId, int64_t localNode) const noexcept {
    return nodePrefix_[static_cast<std::size_t>(blockId)] + localNode;
  }

  /// @returns global cell id of (blockId, localCell) — same prefix-sum
  ///          scheme over cells
  /// @param blockId owning block id
  /// @param localCell flat local cell id within the block
  /// @pre 0 <= blockId < blockCount(); 0 <= localCell < cellCount
  int64_t cellGlobalId(int32_t blockId, int64_t localCell) const noexcept {
    return cellPrefix_[static_cast<std::size_t>(blockId)] + localCell;
  }

  /// @returns total node count over all blocks (interface nodes still
  ///          counted once per side in M1)
  int64_t totalNodeCount() const noexcept {
    // nodePrefix_ is an inclusive prefix (size = blocks+1); its back()
    // element is already the grand total — do not add a block count again
    return nodePrefix_.empty() ? 0 : nodePrefix_.back();
  }

  /// @returns total cell count over all blocks
  int64_t totalCellCount() const noexcept {
    return cellPrefix_.empty() ? 0 : cellPrefix_.back();
  }

  /// @returns grids of all blocks, indexed by block id (for
  ///          Topology::validate)
  std::vector<block::IndexGrid> grids() const {
    std::vector<block::IndexGrid> g;
    g.reserve(blocks_.size());
    for (const block::Block& b : blocks_) {
      g.push_back(b.grid());
    }
    return g;
  }

  /// @brief convenience: validate the interface table against this set
  /// @returns Status from Topology::validate
  Status validate() const { return topo_.validate(grids()); }

private:
  /// @post nodePrefix_/cellPrefix_ hold exclusive prefix sums of the
  ///       per-block node/cell counts
  void rebuildPrefixSums() {
    nodePrefix_.assign(blocks_.size() + 1, 0);
    cellPrefix_.assign(blocks_.size() + 1, 0);
    for (std::size_t b = 0; b < blocks_.size(); ++b) {
      nodePrefix_[b + 1] = nodePrefix_[b] + blocks_[b].nodeCount();
      cellPrefix_[b + 1] = cellPrefix_[b] + blocks_[b].cellCount();
    }
  }

  std::vector<block::Block> blocks_; // dimensionless: all blocks, id == index
  Topology topo_;                    // dimensionless: interface table
  // TODO(M2): interface-node dedup table — after the sweep stage lands,
  // global node ids must merge interface nodes shared between blocks
  // (currently counted once per side; totalNodeCount over-counts shared
  // boundary nodes). Prefix-sum assignment stays; a dedup/merge map keyed
  // by InterfaceFace node pairs will be added then.
  std::vector<int64_t> nodePrefix_; // dimensionless: exclusive prefix sums (nodes)
  std::vector<int64_t> cellPrefix_; // dimensionless: exclusive prefix sums (cells)
};

} // namespace topology
} // namespace revmesh
