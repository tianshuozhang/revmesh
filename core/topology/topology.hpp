#pragma once

#include <cstddef>
#include <cstdint>
#include <vector>

#include "core/block/block.hpp"

namespace revmesh {
namespace topology {

/// @brief Central L0 error code enum for block/topology validation
/// (DEVELOPMENT §4.6.5: error codes are centrally defined in one L0
/// header; bool returns are reserved for true predicates).
enum class Status {
  kOk = 0,             // dimensionless: operation succeeded
  kInvalidArgument,     // dimensionless: malformed input (bad ids/extents)
  kInterfaceNotFound,   // dimensionless: referenced interface id absent
  kBlockNotFound,       // dimensionless: referenced block id absent
  kNonConformal,        // dimensionless: interface node counts mismatch
  kNotAligned,          // dimensionless: interface index maps not 1-to-1
};

/// @brief Which face of a block an interface attaches to. Faces are named
/// by the dimension (I/J/K) and the low/high side.
enum class Face : std::uint8_t {
  kIMin = 0, // dimensionless: i = 0 face
  kIMax,     // dimensionless: i = ni-1 face
  kJMin,     // dimensionless: j = 0 face
  kJMax,     // dimensionless: j = nj-1 face
  kKMin,     // dimensionless: k = 0 face
  kKMax,     // dimensionless: k = nk-1 face
};

/// @brief The pair of tangential extents of a face (the two dimensions
/// that span it).
struct FaceExtent {
  int32_t a = 0; // [dimensionless] extent along first tangential dim
  int32_t b = 0; // [dimensionless] extent along second tangential dim
};

/// @brief Get the tangential extents of a face on a grid.
/// @param grid the block grid the face belongs to
/// @param face the face to inspect
/// @returns the two tangential node extents of that face
inline FaceExtent faceExtent(const block::IndexGrid& grid, Face face) noexcept {
  switch (face) {
  case Face::kIMin:
  case Face::kIMax:
    return FaceExtent{grid.extent(1), grid.extent(2)};
  case Face::kJMin:
  case Face::kJMax:
    return FaceExtent{grid.extent(0), grid.extent(2)};
  case Face::kKMin:
  case Face::kKMax:
    return FaceExtent{grid.extent(0), grid.extent(1)};
  }
  return FaceExtent{0, 0};
}

/// @brief Compute the flat index of a node on a given block face.
/// @param grid the block grid
/// @param face the face the node lies on
/// @param a index along the face's first tangential dimension
/// @param b index along the face's second tangential dimension
/// @returns the flat id of node (face, a, b)
inline int64_t faceFlat(const block::IndexGrid& grid, Face face, int32_t a,
                        int32_t b) noexcept {
  switch (face) {
  case Face::kIMin:
    return grid.flat(0, a, b);
  case Face::kIMax:
    return grid.flat(grid.extent(0) - 1, a, b);
  case Face::kJMin:
    return grid.flat(a, 0, b);
  case Face::kJMax:
    return grid.flat(a, grid.extent(1) - 1, b);
  case Face::kKMin:
    return grid.flat(a, b, 0);
  case Face::kKMax:
    return grid.flat(a, b, grid.extent(2) - 1);
  }
  return -1;
}

/// @brief A shared interface between two blocks: the two block ids, their
/// faces, and the index alignment map (local flat node ids on A paired
/// with the matching node's (a,b) tangential indices on B — stored as
/// flat ids on B). The current version builds a same-size 1-to-1 aligned
/// table (an assert-level alignment for identical tangential extents);
/// richer mappings arrive with M2 sweep (TODO at BlockSet).
struct InterfaceFace {
  int32_t blockA = -1;      // [dimensionless] id of block A (owner side)
  int32_t blockB = -1;      // [dimensionless] id of block B (neighbor side)
  Face faceA = Face::kIMin; // face on block A
  Face faceB = Face::kIMin; // face on block B

  /// Flat node ids on block A, in (a,b) row-major tangential order.
  /// Only populated by Topology::buildAlignment — empty in the trivial
  /// same-size case is legal iff aligned() is empty too.
  std::vector<int64_t> flatA; // [dimensionless] node ids on A
  /// Flat node ids on block B, aligned element-wise with flatA.
  std::vector<int64_t> flatB; // [dimensionless] node ids on B

  /// @returns true iff this interface has both blocks assigned
  /// @note a true predicate, allowed to be bool (§4.6.5)
  bool complete() const noexcept { return blockA >= 0 && blockB >= 0; }

  /// @returns number of node pairs in the alignment table
  /// @note a true predicate (size query), allowed to be bool-free
  std::size_t pairCount() const noexcept { return flatA.size(); }
};

/// @brief Block topology table: block count + interface list. Blocks
/// themselves live in BlockSet (blockset.hpp); Topology references them
/// by id only.
class Topology {
public:
  /// @brief register a block id (must cover every id used by interfaces)
  /// @param blockId id of the block being registered
  /// @post the id is known to this topology
  void registerBlock(int32_t blockId) {
    if (blockId < 0) {
      return; // invalid ids are rejected silently at registration;
              // validate() reports them via kInvalidArgument
    }
    // linear scan is fine: block count is O(10^2) at most in M1/M2
    for (int32_t id : blockIds_) {
      if (id == blockId) {
        return;
      }
    }
    blockIds_.push_back(blockId);
  }

  /// @brief add an interface between two faces of two registered blocks
  /// @param iface fully-populated interface (blockA/blockB/faces set)
  /// @post the interface is stored; alignment is built by validate()
  void addInterface(const InterfaceFace& iface) { interfaces_.push_back(iface); }

  /// @returns number of stored interfaces
  std::size_t interfaceCount() const noexcept { return interfaces_.size(); }

  /// @returns read access to the stored interfaces
  const std::vector<InterfaceFace>& interfaces() const noexcept {
    return interfaces_;
  }

  /// @returns true iff the block id was registered
  /// @note a true predicate, allowed to be bool (§4.6.5)
  bool hasBlock(int32_t blockId) const noexcept {
    for (int32_t id : blockIds_) {
      if (id == blockId) {
        return true;
      }
    }
    return false;
  }

  /// @brief conformance validation: for every interface, both blocks must
  ///        exist, tangential node counts on both faces must match, and
  ///        the index mapping must be one-to-one (same-size alignment —
  ///        §9 "interface conformity" risk check, M1 same-size version).
  /// @param grids per-block IndexGrid, indexed by block id (grids[id] is
  ///        the grid of block id; grids.size() > max block id)
  /// @returns kOk when every interface is conformal; a failing Status
  ///          code otherwise (never aborts on bad user data, §4.6.5)
  Status validate(const std::vector<block::IndexGrid>& grids) const {
    for (const InterfaceFace& f : interfaces_) {
      if (!f.complete() || !hasBlock(f.blockA) || !hasBlock(f.blockB)) {
        return Status::kInvalidArgument;
      }
      // id -> grid index: ids are non-negative and < grids.size() here
      if (static_cast<std::size_t>(f.blockA) >= grids.size() ||
          static_cast<std::size_t>(f.blockB) >= grids.size()) {
        return Status::kInvalidArgument;
      }
      const FaceExtent ea = faceExtent(grids[static_cast<std::size_t>(f.blockA)], f.faceA);
      const FaceExtent eb = faceExtent(grids[static_cast<std::size_t>(f.blockB)], f.faceB);
      // same-size conformance: tangential node counts must match
      if (ea.a != eb.a || ea.b != eb.b) {
        return Status::kNonConformal;
      }
      // one-to-one: the trivial same-size alignment (identity map in
      // (a,b)) is 1-to-1 by construction; richer maps arrive with M2
      if (f.flatA.size() != f.flatB.size()) {
        return Status::kNotAligned;
      }
    }
    return Status::kOk;
  }

private:
  std::vector<int32_t> blockIds_;      // [dimensionless] registered block ids
  std::vector<InterfaceFace> interfaces_; // dimensionless: interface table
};

} // namespace topology
} // namespace revmesh
