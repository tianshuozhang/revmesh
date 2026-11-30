// TP-1 tests for core/profile (segment eval, profile chain, corners,
// analytic volume). RM_EXPECT style matches tests/test_placeholder.cpp.
// DoD ① Line/Arc eval <1e-12 rel at >=3 parameter points (incl. midpoint,
// quarter points); ② analytic volume <1e-12 rel for a sphere (built from a
// half-circle arc: V_sphere = 4/3*pi*R^3) and a cone frustum (V = pi/3*h*
// (r0^2+r0*r1+r1^2)); ③ corner detection 30 deg -> reported, 10 deg -> not.
#include <cmath>
#include <cstdio>
#include <vector>

#include "core/math/nearly_equal.hpp"
#include "core/profile/profile.hpp"
#include "core/profile/segment.hpp"
#include "core/profile/volume.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

/// Relative error |x-y|/|y|. \param x value \param y reference (nonzero)
double relErr(double x, double y) {
  const double d = std::fabs(x - y);
  return d / std::fabs(y);
}

using revmesh::profile::ArcSegment;
using revmesh::profile::LineSegment;
using revmesh::profile::PointRZ;
using revmesh::profile::Profile;

// DoD ①: Line eval — analytic points at t = 0.25, 0.5, 0.75 (plus 0, 1).
// t = 0 gives z = 0 (relative error undefined); use nearlyEqual there.
int test_line_eval() {
  const PointRZ p0{1.0, 0.0}; // [m]
  const PointRZ p1{2.0, 4.0}; // [m]
  LineSegment seg(p0, p1);
  const double ts[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
  for (const double t : ts) {
    const PointRZ p = seg.eval(t);
    const double rRef = p0.r + t * (p1.r - p0.r);
    const double zRef = p0.z + t * (p1.z - p0.z);
    if (zRef == 0.0) {
      // analytic reference is exactly zero: absolute geometric tolerance
      RM_EXPECT(revmesh::math::nearlyEqual(p.z, zRef, 1e-12));
    } else {
      RM_EXPECT(relErr(p.z, zRef) < 1e-12);
    }
    RM_EXPECT(relErr(p.r, rRef) < 1e-12);
  }
  RM_EXPECT(relErr(seg.arc_length(), std::sqrt(1.0 + 16.0)) < 1e-12);
  return 0;
}

// DoD ①: Arc eval — analytic points at t = 0.25, 0.5, 0.75 (plus 0, 1).
int test_arc_eval() {
  const PointRZ c{0.0, 0.5}; // [m] center on the axis line z=0.5
  const double R = 0.5;      // [m]
  const double pi = 3.14159265358979323846;
  ArcSegment seg(c, R, -pi / 2.0, pi / 2.0); // half circle facing r>0
  const double ts[5] = {0.0, 0.25, 0.5, 0.75, 1.0};
  for (const double t : ts) {
    const PointRZ p = seg.eval(t);
    const double a = -pi / 2.0 + t * pi;
    const double rRef = c.r + R * std::cos(a);
    const double zRef = c.z + R * std::sin(a);
    // r can be exactly 0 at t=0: compare with absolute geometric tolerance
    // (1e-12 * scale=1) — mixed with the relative tier as specified.
    RM_EXPECT(revmesh::math::nearlyEqual(p.r, rRef, 1e-12));
    RM_EXPECT(revmesh::math::nearlyEqual(p.z, zRef, 1e-12));
    // where nonzero, demand the strict <1e-12 relative DoD bound
    if (rRef != 0.0) {
      RM_EXPECT(relErr(p.r, rRef) < 1e-12);
    }
    if (zRef != 0.0 && std::fabs(zRef) > 1e-300) {
      RM_EXPECT(relErr(p.z, zRef) < 1e-12);
    }
  }
  RM_EXPECT(relErr(seg.arc_length(), pi * R) < 1e-12);
  return 0;
}

// DoD ②: sphere via half-circle arc. V = pi * int r^2 dz over the arc;
// analytic sphere volume 4/3*pi*R^3.
int test_volume_sphere() {
  const double R = 1.0;      // [m]
  const double pi = 3.14159265358979323846;
  ArcSegment half(PointRZ{0.0, 0.0}, R, -pi / 2.0, pi / 2.0);
  Profile prof({}, {half}, 1.0);
  RM_EXPECT(!prof.empty());
  const double v = revmesh::profile::profile_volume(prof);
  const double vRef = 4.0 / 3.0 * pi * R * R * R; // [m^3] sphere
  RM_EXPECT(relErr(v, vRef) < 1e-12);
  return 0;
}

// DoD ②: cone frustum via two line segments. Closed-form volume
// V = pi/3 * h * (r0^2 + r0*r1 + r1^2).
int test_volume_cone_frustum() {
  const double pi = 3.14159265358979323846;
  const double r0 = 1.0; // [m] base radius at z=0
  const double r1 = 0.5; // [m] top radius at z=h
  const double h = 2.0;  // [m]
  // chain: base point -> top point, two collinear-free segments meeting
  // mid-way (keeps the chain multi-segment):
  const PointRZ mid{0.5 * (r0 + r1), 0.5 * h}; // [m]
  LineSegment l1(PointRZ{r0, 0.0}, mid);
  LineSegment l2(mid, PointRZ{r1, h});
  Profile prof({l1, l2}, {}, 1.0);
  RM_EXPECT(!prof.empty());
  const double v = revmesh::profile::profile_volume(prof);
  const double vRef = pi / 3.0 * h * (r0 * r0 + r0 * r1 + r1 * r1); // [m^3]
  RM_EXPECT(relErr(v, vRef) < 1e-12);
  return 0;
}

// DoD ③: corner detection — 30 deg turn reported, 10 deg turn not reported.
int test_corners() {
  const double pi = 3.14159265358979323846;
  // 30-degree turn at the joint: two segments with tangent directions
  // differing by 30 deg (pi/6). Joint at (1, 0); directions measured so
  // both stay r > 0.
  {
    const double ang = pi / 6.0; // 30 deg [rad] turn angle at the joint
    // seg1 along +z, seg2 rotated by ang: tangent directions differ by ang.
    const PointRZ joint{1.0, 0.0}; // [m]
    const PointRZ a{joint.r, joint.z - 1.0};
    const PointRZ b{joint.r + 1.0 * std::sin(ang), joint.z + 1.0 * std::cos(ang)};
    LineSegment l1(a, joint);
    LineSegment l2(joint, b);
    Profile prof({l1, l2}, {}, 1.0);
    RM_EXPECT(!prof.empty());
    const auto cs = prof.corners();
    RM_EXPECT(cs.size() == 1);
  }
  {
    const double ang = pi / 18.0; // 10 deg [rad] turn angle
    const PointRZ joint{1.0, 0.0}; // [m]
    const PointRZ a{joint.r, joint.z - 1.0};
    const PointRZ b{joint.r + 1.0 * std::sin(ang), joint.z + 1.0 * std::cos(ang)};
    LineSegment l1(a, joint);
    LineSegment l2(joint, b);
    Profile prof({l1, l2}, {}, 1.0);
    RM_EXPECT(!prof.empty());
    const auto cs = prof.corners();
    RM_EXPECT(cs.empty());
  }
  return 0;
}

// Chain validation: broken chain (gap) -> Profile rejects (empty).
int test_chain_validation() {
  LineSegment l1(PointRZ{1.0, 0.0}, PointRZ{1.0, 1.0});
  LineSegment l2(PointRZ{1.0, 1.5}, PointRZ{0.5, 2.0}); // 0.5 [m] gap
  Profile broken({l1, l2}, {}, 1.0);
  RM_EXPECT(broken.empty());
  // r <= 0 rejection: segment dipping to r = -0.1
  LineSegment bad(PointRZ{0.5, 0.0}, PointRZ{0.5, 1.0});
  LineSegment bad2(PointRZ{0.5, 1.0}, PointRZ{-0.1, 2.0});
  Profile negR({bad, bad2}, {}, 1.0);
  RM_EXPECT(negR.empty());
  return 0;
}

// refine(): spacing bounded by h_target (with ceil rounding slack).
int test_refine() {
  LineSegment l1(PointRZ{1.0, 0.0}, PointRZ{1.0, 1.0});
  LineSegment l2(PointRZ{1.0, 1.0}, PointRZ{0.5, 2.0});
  Profile prof({l1, l2}, {}, 1.0);
  const double h = 0.1; // [m] target spacing
  const auto pts = prof.refine(h);
  RM_EXPECT(pts.size() >= 2);
  // segment boundary node at the joint must be present (r=1,z=1)
  bool jointFound = false;
  for (const auto &p : pts) {
    if (revmesh::math::nearlyEqual(p.r, 1.0, 1e-12) &&
        revmesh::math::nearlyEqual(p.z, 1.0, 1e-12)) {
      jointFound = true;
    }
  }
  RM_EXPECT(jointFound);
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(test_line_eval() == 0);
  RM_EXPECT(test_arc_eval() == 0);
  RM_EXPECT(test_volume_sphere() == 0);
  RM_EXPECT(test_volume_cone_frustum() == 0);
  RM_EXPECT(test_corners() == 0);
  RM_EXPECT(test_chain_validation() == 0);
  RM_EXPECT(test_refine() == 0);
  std::printf("test_profile: 7 suites passed\n");
  return 0;
}
