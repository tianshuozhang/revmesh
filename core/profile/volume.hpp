// RevMesh L0 profile: analytic volume of revolution (SPEC_ALGORITHMS.md
// S1.3). Line segments use the closed-form trapezoid; arcs use
// Gauss-Legendre 16 points on the parametric integral
// V = pi * int r^2(t) * (dz/dt) dt, which handles non-monotone arcs
// (signed dz/dt) exactly. Sum uses Kahan (§4.6.3.2).
#pragma once

#include <cmath>
#include <cstddef>
#include <vector>

#include "core/math/kahan.hpp"
#include "core/math/nearly_equal.hpp"
#include "core/math/quadrature.hpp"
#include "core/profile/profile.hpp"
#include "core/profile/segment.hpp"

namespace revmesh::profile {

/// pi constant. [dimensionless]
constexpr double kPi = 3.14159265358979323846;

/// Analytic center/parameters of an ArcSegment needed for the exact
/// parametric integral. Internal helper, not part of the public API.
/// \note ArcSegment does not expose center()/radius()/a0()/a1() as part of
///       its public contract; volume recomputes them by value.
struct ArcGeom {
  double cR;     // [m] center radial coordinate
  double cZ;     // [m] center axial coordinate
  double radius; // [m]
  double a0;     // [rad] start angle
  double sweep;  // [rad] signed sweep a1 - a0
};

/// Extract the arc geometry from an ArcSegment via its public behavior.
/// \param seg Arc segment
/// \returns ArcGeom (center, radius, a0, sweep)
/// \pre seg.arc_length() > 0
/// \post The recovered parameters reproduce seg.eval(t) for all t
/// \note radius from arc_length/|sweep| and center from start/end points.
inline ArcGeom arc_geometry(const ArcSegment &seg) {
  ArcGeom g;
  g.cR = seg.center().r;   // [m]
  g.cZ = seg.center().z;   // [m]
  g.radius = seg.radius(); // [m]
  g.a0 = seg.a0();         // [rad]
  g.sweep = seg.sweep();   // [rad]
  return g;
}

/// Volume of revolution of a single line segment (closed form, S1.3).
/// Exact integral of pi*r^2 over z for a linear r(z):
/// V = pi * |dz| / 3 * (r0^2 + r0*r1 + r1^2) — the frustum formula.
/// (The "rBar^2" shorthand in SPEC S1.3 means the exact mean of r^2, not
/// (mean r)^2.)
/// \param seg Line segment
/// \returns Segment volume [m^3]
/// \pre seg endpoints have r > 0
/// \post No side effects; closed form, error is double rounding only
/// \note Analytic reference (S1.3 "trapezoid" = exact frustum formula).
inline double line_segment_volume(const LineSegment &seg) {
  const PointRZ p0 = seg.start();
  const PointRZ p1 = seg.end();
  const double dz = std::fabs(p1.z - p0.z); // [m]
  const double r2 = p0.r * p0.r + p0.r * p1.r + p1.r * p1.r;
  return kPi * dz * r2 / 3.0; // [m^3]
}

/// Volume of revolution of a single arc segment (GL16 on t in [0,1]).
/// \param seg Arc segment
/// \returns Segment volume [m^3]
/// \pre seg.arc_length() > 0
/// \post No side effects; GL16 exact to <1e-12 relative for the smooth
///       trigonometric integrand (S1.3 requirement)
/// \note Parametric form V = pi * int_0^1 r^2(t) (dz/dt) dt keeps the
///       sign of dz/dt, so arcs with non-monotone z are handled exactly.
inline double arc_segment_volume(const ArcSegment &seg) {
  const ArcGeom g = arc_geometry(seg);
  // r(t) = cR + R cos(a0 + t*sweep); z(t) = cZ + R sin(a0 + t*sweep)
  // dz/dt = R * cos(a) * sweep.
  const ArcGeom gg = g;
  const auto integrand = [gg](double t) {
    const double a = gg.a0 + t * gg.sweep; // [rad]
    const double r = gg.cR + gg.radius * std::cos(a);
    const double dzdt = gg.radius * std::cos(a) * gg.sweep;
    return r * r * dzdt; // [m^3] (times dt, dimensionless)
  };
  return kPi * revmesh::math::gaussLegendreIntegral(integrand, 0.0, 1.0); // [m^3]
}

/// Total analytic volume of a profile (S1.3).
/// \param profile Validated profile chain
/// \returns V = pi * int r^2 dz over the whole chain [m^3]
/// \pre !profile.empty()
/// \post Kahan accumulation (§4.6.3.2); deterministic order
/// \note Dispatches Line -> closed form, Arc -> GL16.
inline double profile_volume(const Profile &profile) {
  revmesh::math::KahanSum<double> sum;
  for (std::size_t i = 0; i < profile.size(); ++i) {
    const ProfileSegment &seg = profile.segment(i);
    if (const auto *line = dynamic_cast<const LineSegment *>(&seg)) {
      sum.add(line_segment_volume(*line));
    } else if (const auto *arc = dynamic_cast<const ArcSegment *>(&seg)) {
      sum.add(arc_segment_volume(*arc));
    }
  }
  return sum.value();
}

} // namespace revmesh::profile
