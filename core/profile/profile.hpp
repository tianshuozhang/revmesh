// RevMesh L0 profile: segment chain, discretization (refine) and corner
// detection (SPEC_ALGORITHMS.md S1.1, S7 corner criterion 15 deg).
#pragma once

#include <cmath>
#include <cstddef>
#include <memory>
#include <vector>

#include "core/math/nearly_equal.hpp"
#include "core/profile/segment.hpp"

namespace revmesh::profile {

/// Corner detection threshold: tangent-direction change > 15 deg (S1.1,
/// S7 "corner criterion 15 deg"; midpoint of the 5-30 deg evidence band).
constexpr double kCornerThresholdRad = 15.0 * 3.14159265358979323846 / 180.0; // [rad]

/// A chain of segments forming a body-of-revolution profile.
/// Segments must be serially connected (S1.1: seg_{s+1}.start == seg_s.end).
class Profile {
public:
  /// Build a profile from a segment list.
  /// \param segments Ordered segment chain; ownership passes to the Profile
  /// \param scale Domain characteristic length for tolerance checks [m]
  /// \pre scale > 0
  /// \post All segments satisfy r > 0 along the chain (checked at t = 0,
  ///       0.25, 0.5, 0.75, 1), endpoints are serially connected within
  ///       kAbsTolPerScale*scale, and the chain is non-empty.
  /// \note Invalid input clears the segment list (Status plumbing arrives
  ///       in TP-4; L0 keeps the failure observable via empty()).
  explicit Profile(std::vector<LineSegment> lines, std::vector<ArcSegment> arcs,
                    double scale = 1.0)
      : scale_(scale) {
    for (const auto &l : lines) {
      segments_.push_back(std::make_unique<LineSegment>(l));
    }
    for (const auto &a : arcs) {
      segments_.push_back(std::make_unique<ArcSegment>(a));
    }
    if (!validate()) {
      segments_.clear();
    }
  }

  // Move-only semantics (segments are uniquely owned; copying a Profile
  // was never possible — the implicitly-declared copy operations are
  // deleted by the unique_ptr member). Declaring the moves explicitly
  // keeps value-return factory functions working (API_CONTRACTS §2
  // amendment: Profile is move-constructible / move-assignable).
  Profile(Profile &&) noexcept = default;
  Profile &operator=(Profile &&) noexcept = default;

  /// Whether the chain is valid and non-empty.
  /// \returns true if the profile holds at least one validated segment
  bool empty() const { return segments_.empty(); }

  /// Number of segments in the chain.
  /// \returns Segment count
  std::size_t size() const { return segments_.size(); }

  /// Read-only segment access.
  /// \param i Segment index
  /// \returns Const reference to segment i
  /// \pre i < size()
  const ProfileSegment &segment(std::size_t i) const { return *segments_[i]; }

  /// Discretize the chain at target spacing (S1.1: n_s = ceil(len/h_target)).
  /// \param h_target Target spacing [m]
  /// \returns Parameter points: one (segment index, t) list covering
  ///          every segment boundary and interior nodes
  /// \pre h_target > 0 and !empty()
  /// \post Consecutive points differ by at most h_target in arclength
  /// \note Output preallocated to the exact final size (no in-loop growth).
  std::vector<PointRZ> refine(double h_target) const {
    std::vector<PointRZ> pts;
    std::size_t total = 0;
    for (const auto &s : segments_) {
      const double len = s->arc_length(); // [m]
      const double nRaw = std::ceil(len / h_target);
      const auto n = static_cast<std::size_t>(nRaw < 1.0 ? 1.0 : nRaw);
      total += n + 1;
    }
    pts.reserve(total);
    for (const auto &s : segments_) {
      const double len = s->arc_length(); // [m]
      const double nRaw = std::ceil(len / h_target);
      const auto n = static_cast<std::size_t>(nRaw < 1.0 ? 1.0 : nRaw);
      for (std::size_t k = 0; k <= n; ++k) {
        const double t = static_cast<double>(k) / static_cast<double>(n);
        pts.push_back(s->eval(t));
      }
    }
    return pts;
  }

  /// Detect corners: joints whose tangent directions differ by more than
  /// kCornerThresholdRad (S1.1).
  /// \returns Indices i such that the joint between segment i-1 and i is a
  ///          corner (the list element is the index of the later segment)
  /// \pre !empty()
  /// \post Joint angle is clamped into [0, pi] before thresholding
  /// \note acos input is clamped to [-1,1] per DEVELOPMENT.md §4.6.3.2.
  std::vector<std::size_t> corners() const {
    std::vector<std::size_t> result;
    result.reserve(segments_.size());
    for (std::size_t i = 1; i < segments_.size(); ++i) {
      const PointRZ tPrev = segments_[i - 1]->tangent(1.0);
      const PointRZ tNext = segments_[i]->tangent(0.0);
      double cosA = tPrev.r * tNext.r + tPrev.z * tNext.z;
      if (cosA > 1.0) {
        cosA = 1.0;
      } else if (cosA < -1.0) {
        cosA = -1.0;
      }
      const double angle = std::acos(cosA); // [rad], in [0, pi]
      if (angle > kCornerThresholdRad) {
        result.push_back(i);
      }
    }
    return result;
  }

  /// Domain characteristic scale used for serial-connection tolerance.
  /// \returns scale [m]
  double scale() const { return scale_; }

private:
  std::vector<std::unique_ptr<ProfileSegment>> segments_; // owned chain
  double scale_;                                           // [m]

  /// Validate the chain: non-empty, r > 0 sampled along each segment, and
  /// serially connected endpoints (nearlyEqualScaled, §4.6.3.1).
  bool validate() {
    if (segments_.empty()) {
      return false;
    }
    constexpr double kZero = 0.0; // [m] r must be strictly positive
    constexpr double kSample[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
    for (const auto &s : segments_) {
      for (const double t : kSample) {
        const PointRZ p = s->eval(t);
        if (!(p.r > kZero)) {
          return false;
        }
      }
    }
    for (std::size_t i = 1; i < segments_.size(); ++i) {
      const PointRZ prevEnd = segments_[i - 1]->end();
      const PointRZ nextStart = segments_[i]->start();
      if (!revmesh::math::nearlyEqualScaled(prevEnd.r, nextStart.r, scale_) ||
          !revmesh::math::nearlyEqualScaled(prevEnd.z, nextStart.z, scale_)) {
        return false;
      }
    }
    return true;
  }
};

} // namespace revmesh::profile
