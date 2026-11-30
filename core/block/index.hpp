#pragma once

#include <cstddef>
#include <cstdint>

namespace revmesh {
namespace block {

/// @brief (I,J,K) multi-index of a structured block node. Dimension-wise
/// index type is fixed to int32_t (DEVELOPMENT §4.6.3.4: block-local
/// indices never exceed int32 range).
struct Ijk {
  int32_t i = 0; // [dimensionless] node index along I (axial, z)
  int32_t j = 0; // [dimensionless] node index along J (radial, r)
  int32_t k = 0; // [dimensionless] node index along K (circumferential, theta)

  constexpr Ijk() = default;
  constexpr Ijk(int32_t ii, int32_t jj, int32_t kk) noexcept
      : i(ii), j(jj), k(kk) {}

  /// @returns true iff all three components are equal.
  /// @note Intentionally value-equality on indices (integers; == allowed —
  ///       the float-equal ban targets scalars, DEVELOPMENT §4.6.3.1).
  friend constexpr bool operator==(const Ijk& a, const Ijk& b) noexcept {
    return a.i == b.i && a.j == b.j && a.k == b.k;
  }
  friend constexpr bool operator!=(const Ijk& a, const Ijk& b) noexcept {
    return !(a == b);
  }
};

/// @brief A single node position, returned by value from read-only access
/// paths (trivially copyable — constructing one performs no heap
/// allocation; §4.6.3.5).
struct NodePoint {
  double x = 0.0; // [m]
  double y = 0.0; // [m]
  double z = 0.0; // [m]
};

/// @brief std::hash-compatible hasher for Ijk (for node-id maps later).
struct IjkHash {
  /// @param idx multi-index to hash
  /// @returns hash value of the multi-index
  std::size_t operator()(const Ijk& idx) const noexcept {
    // dimensionless mixing of three int32 indices
    const uint64_t mixed =
        (static_cast<uint64_t>(static_cast<uint32_t>(idx.i)) << 44) ^
        (static_cast<uint64_t>(static_cast<uint32_t>(idx.j)) << 22) ^
        static_cast<uint64_t>(static_cast<uint32_t>(idx.k));
    return static_cast<std::size_t>(mixed);
  }
};

/// @brief Dimension-wise grid extent + periodicity flags, with unified
/// periodic/clamped index access (DEVELOPMENT §3.2: circumferential
/// periodic closure is expressed via modulo indexing, no duplicate
/// nodes are produced).
class IndexGrid {
public:
  /// @param ni node count along I (>= 1)
  /// @param nj node count along J (>= 1)
  /// @param nk node count along K (>= 1)
  /// @param perI periodic flag of I dimension
  /// @param perJ periodic flag of J dimension
  /// @param perK periodic flag of K dimension
  /// @pre ni,nj,nk >= 1
  /// @post stores extents and periodicity for index access
  constexpr IndexGrid(int32_t ni, int32_t nj, int32_t nk, bool perI, bool perJ,
                      bool perK) noexcept
      : ni_(ni), nj_(nj), nk_(nk), periodic_{perI, perJ, perK} {}

  /// @returns node count along the requested dimension (0=I,1=J,2=K)
  /// @pre 0 <= dim <= 2
  constexpr int32_t extent(int dim) const noexcept {
    return dim == 0 ? ni_ : (dim == 1 ? nj_ : nk_);
  }

  /// @returns periodicity flag of the requested dimension
  /// @pre 0 <= dim <= 2
  constexpr bool periodic(int dim) const noexcept {
    return periodic_[dim];
  }

  /// @brief Wrap one dimension-wise index: modulo if periodic, clamp to
  ///        [0, n-1] otherwise.
  /// @param idx raw (possibly out-of-range or negative) index
  /// @param n extent of that dimension
  /// @param periodic periodic flag of that dimension
  /// @returns the canonical in-range index in [0, n-1]
  /// @pre n >= 1
  /// @post returned value is in [0, n-1]
  static constexpr int32_t wrap(int32_t idx, int32_t n, bool isPeriodic) noexcept {
    if (isPeriodic) {
      // int32 arithmetic: |idx| < 2^31 guarantees no overflow in mod/add
      return static_cast<int32_t>(((idx % n) + n) % n);
    }
    if (idx < 0) {
      return 0;
    }
    if (idx > n - 1) {
      return n - 1;
    }
    return idx;
  }

  /// @returns the wrapped (in-range) node multi-index of (i,j,k)
  /// @post all components of result are within their extents
  constexpr Ijk wrapIndex(int32_t i, int32_t j, int32_t k) const noexcept {
    return Ijk(wrap(i, ni_, periodic_[0]), wrap(j, nj_, periodic_[1]),
               wrap(k, nk_, periodic_[2]));
  }

  /// @returns flat node id under the canonical ordering
  ///          idx(i,j,k) = i*nj*nk + j*nk + k (after periodic wrap);
  ///          int64_t because the node total can exceed int32 on 10^8-node
  ///          meshes (DEVELOPMENT §1.1 scale targets)
  /// @post 0 <= result < nodeCount()
  constexpr int64_t flat(int32_t i, int32_t j, int32_t k) const noexcept {
    const int32_t wi = wrap(i, ni_, periodic_[0]);
    const int32_t wj = wrap(j, nj_, periodic_[1]);
    const int32_t wk = wrap(k, nk_, periodic_[2]);
    // int32 products would overflow: promote to int64 before multiplying
    return static_cast<int64_t>(wi) * static_cast<int64_t>(nj_) *
               static_cast<int64_t>(nk_) +
           static_cast<int64_t>(wj) * static_cast<int64_t>(nk_) +
           static_cast<int64_t>(wk);
  }

  /// @returns total node count = ni*nj*nk
  constexpr int64_t nodeCount() const noexcept {
    return static_cast<int64_t>(ni_) * static_cast<int64_t>(nj_) *
           static_cast<int64_t>(nk_);
  }

  /// @returns cell count along one dimension: n if periodic (closure),
  ///          n-1 otherwise
  /// @pre 0 <= dim <= 2
  constexpr int32_t cellExtent(int dim) const noexcept {
    const int32_t n = extent(dim);
    return periodic_[dim] ? n : n - 1;
  }

  /// @returns total cell count of the block (product of cellExtent)
  constexpr int64_t cellCount() const noexcept {
    return static_cast<int64_t>(cellExtent(0)) *
           static_cast<int64_t>(cellExtent(1)) *
           static_cast<int64_t>(cellExtent(2));
  }

private:
  int32_t ni_;     // [dimensionless] node count along I
  int32_t nj_;     // [dimensionless] node count along J
  int32_t nk_;     // [dimensionless] node count along K
  bool periodic_[3]; // per-dimension periodic flags
};

} // namespace block
} // namespace revmesh
