// RevMesh L0 profile: segment representation (SPEC_ALGORITHMS.md S1.1).
// r-z half-plane geometry primitives; ordinary virtual-function
// polymorphism per DEVELOPMENT.md §4.2 (no CRTP).
#pragma once

#include <cmath>
#include <cstddef>

#include "core/math/nearly_equal.hpp"

namespace revmesh::profile {

/// 2D point in the r-z half-plane.
struct PointRZ {
  double r = 0.0; // [m] radial coordinate (r > 0 in phase 1)
  double z = 0.0; // [m] axial coordinate
};

/// Abstract profile segment base class (Line | Arc, SPEC S1.1).
/// t in [0,1] is the segment-local parameter; t=0 is start, t=1 is end.
class ProfileSegment {
public:
  virtual ~ProfileSegment() = default;

  /// Evaluate the segment at parameter t.
  /// \param t Segment parameter in [0,1] [dimensionless]
  /// \returns Point (r,z) [m]
  /// \pre 0 <= t <= 1
  /// \post Exact analytic evaluation (no discretization error)
  /// \note Errors of the analytic formulas are bounded by double rounding
  ///       only (<< 1e-12 relative).
  virtual PointRZ eval(double t) const = 0;

  /// Segment start point (t=0).
  /// \returns Point (r,z) [m]
  /// \note Convenience; equal to eval(0).
  virtual PointRZ start() const = 0;

  /// Segment end point (t=1).
  /// \returns Point (r,z) [m]
  /// \note Convenience; equal to eval(1).
  virtual PointRZ end() const = 0;

  /// Total arc length of the segment.
  /// \returns Arc length [m]
  /// \note Closed-form for Line and Arc.
  virtual double arc_length() const = 0;

  /// Unit tangent vector at parameter t (direction t=0 -> t=1).
  /// \param t Segment parameter in [0,1] [dimensionless]
  /// \returns Unit tangent (dr, dz) [dimensionless]
  /// \pre 0 <= t <= 1
  /// \note Used for corner detection (S1.1) and surface normals (S1.2).
  virtual PointRZ tangent(double t) const = 0;
};

/// Straight segment from p0 to p1.
class LineSegment final : public ProfileSegment {
public:
  /// Construct a line segment.
  /// \param p0 Start point [m]
  /// \param p1 End point [m]
  /// \pre p0 != p1 (degenerate segments rejected by Profile validation)
  /// \note r > 0 enforced by Profile for phase 1 (DEVELOPMENT.md §1.1).
  LineSegment(PointRZ p0, PointRZ p1) : p0_(p0), p1_(p1) {}

  /// \copydoc ProfileSegment::eval
  PointRZ eval(double t) const override {
    return PointRZ{p0_.r + t * (p1_.r - p0_.r), p0_.z + t * (p1_.z - p0_.z)};
  }

  /// \copydoc ProfileSegment::start
  PointRZ start() const override { return p0_; }

  /// \copydoc ProfileSegment::end
  PointRZ end() const override { return p1_; }

  /// \copydoc ProfileSegment::arc_length
  double arc_length() const override {
    const double dr = p1_.r - p0_.r;
    const double dz = p1_.z - p0_.z;
    return std::sqrt(dr * dr + dz * dz);
  }

  /// \copydoc ProfileSegment::tangent
  PointRZ tangent(double t) const override {
    (void)t; // constant tangent along a straight segment
    const double dr = p1_.r - p0_.r;
    const double dz = p1_.z - p0_.z;
    const double len = std::sqrt(dr * dr + dz * dz);
    return PointRZ{dr / len, dz / len};
  }

private:
  PointRZ p0_; // [m]
  PointRZ p1_; // [m]
};

/// Circular-arc segment: center, radius, start/end angles in the r-z plane.
/// Positive radius; the arc sweeps from a0 to a1 (ccw if a1 > a0).
class ArcSegment final : public ProfileSegment {
public:
  /// Construct an arc segment.
  /// \param center Arc center in the r-z plane [m]
  /// \param radius Arc radius [m]
  /// \param a0 Start angle [rad]
  /// \param a1 End angle [rad]
  /// \pre radius > 0 and |a1 - a0| in (0, 2*pi)
  /// \note Points: r = c_r + R*cos(a), z = c_z + R*sin(a).
  ArcSegment(PointRZ center, double radius, double a0, double a1)
      : center_(center), radius_(radius), a0_(a0), a1_(a1) {}

  /// \copydoc ProfileSegment::eval
  PointRZ eval(double t) const override {
    const double a = a0_ + t * (a1_ - a0_);
    return PointRZ{center_.r + radius_ * std::cos(a), center_.z + radius_ * std::sin(a)};
  }

  /// \copydoc ProfileSegment::start
  PointRZ start() const override { return eval(0.0); }

  /// \copydoc ProfileSegment::end
  PointRZ end() const override { return eval(1.0); }

  /// \copydoc ProfileSegment::arc_length
  double arc_length() const override { return radius_ * sweep(); }

  /// \copydoc ProfileSegment::tangent
  /// \note d/da (r,z) = R*(-sin a, cos a); normalized is (-sin a, cos a).
  PointRZ tangent(double t) const override {
    const double a = a0_ + t * (a1_ - a0_);
    const double s = (sweep() >= 0.0) ? 1.0 : -1.0;
    return PointRZ{-s * std::sin(a), s * std::cos(a)};
  }

  /// Arc radius.
  /// \returns radius [m]
  /// \note Needed by the volume integrator (S1.3); analytic value.
  double radius() const { return radius_; }

  /// Arc center.
  /// \returns Center point [m]
  /// \note Needed by the volume integrator (S1.3); analytic value.
  PointRZ center() const { return center_; }

  /// Start angle.
  /// \returns a0 [rad]
  double a0() const { return a0_; }

  /// End angle.
  /// \returns a1 [rad]
  double a1() const { return a1_; }

  /// Sweep angle a1 - a0 (signed).
  /// \returns Signed sweep [rad]
  /// \note |sweep| < 2*pi by precondition.
  double sweep() const { return a1_ - a0_; }

private:
  PointRZ center_; // [m]
  double radius_;  // [m]
  double a0_;      // [rad]
  double a1_;      // [rad]
};

/// Free-function evaluation dispatch (S1.1 `eval(segment, t)` notation).
/// \param seg Segment to evaluate
/// \param t Segment parameter in [0,1] [dimensionless]
/// \returns Point (r,z) [m]
/// \pre seg != nullptr
inline PointRZ eval(const ProfileSegment &seg, double t) { return seg.eval(t); }

/// Free-function arc length dispatch.
/// \param seg Segment
/// \returns Arc length [m]
inline double arc_length(const ProfileSegment &seg) { return seg.arc_length(); }

/// Free-function tangent dispatch.
/// \param seg Segment
/// \param t Segment parameter in [0,1] [dimensionless]
/// \returns Unit tangent [dimensionless]
inline PointRZ tangent(const ProfileSegment &seg, double t) { return seg.tangent(t); }

} // namespace revmesh::profile
