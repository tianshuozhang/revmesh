// RevMesh L0 math: Kahan compensated summation (DEVELOPMENT.md §4.6.3.2).
// Deterministic sequential reduction — the golden-test reduction path
// (DEVELOPMENT.md §4.6.3.7).
#pragma once

#include <cstddef>
#include <type_traits>

namespace revmesh::math {

/// Concept: floating-point scalar types usable in compensated summation.
template <typename T>
concept floating_point_scalar = std::is_floating_point_v<T>;

/// Kahan compensated summation accumulator.
///
/// \tparam FloatT Floating-point scalar type (float/double/long double)
/// \note Header-only, no dynamic allocation (DEVELOPMENT.md §4.6.3.5).
template <floating_point_scalar FloatT> class KahanSum {
public:
  /// Add one term to the compensated accumulator.
  /// \param x Term to add [same unit as the running sum]
  /// \returns Reference to this accumulator for chaining
  /// \post value() reflects x having been added with compensation
  /// \note Each add is O(1) with no allocation.
  constexpr KahanSum &add(FloatT x) {
    const FloatT y = x - c_;
    const FloatT t = sum_ + y;
    c_ = (t - sum_) - y;
    sum_ = t;
    return *this;
  }

  /// Current compensated sum.
  /// \returns The running sum [unit of accumulated terms]
  /// \note Deterministic for a fixed term order (single-threaded path
  ///       required for golden tests, DEVELOPMENT.md §4.6.3.7).
  constexpr FloatT value() const { return sum_; }

  /// Reset the accumulator to zero.
  /// \post value() == 0 and the compensation term is zero
  constexpr void reset() {
    sum_ = static_cast<FloatT>(0);
    c_ = static_cast<FloatT>(0);
  }

private:
  FloatT sum_ = static_cast<FloatT>(0); // [unit of terms]
  FloatT c_ = static_cast<FloatT>(0);   // compensation term [unit of terms]
};

} // namespace revmesh::math
