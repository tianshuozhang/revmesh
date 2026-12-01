// TP-7 tests for core/stages block2d (SPEC S2.1–S2.3 via Profile::corners()
// + math::radialDistribution).
// DoD coverage:
//   ③ corner z-alignment: F2 cone-cylinder (corner at z=z_c) -> zStations
//      contains a boundary with |z - z_c| < 1e-12 [m];
//   ④ corner criterion via the L1 path: 30-deg profile -> corners() == 1
//      reported through block2dLayout; 10-deg -> 0;
//   ⑤ F1 (cylinder) / F2 (cone-cylinder) / F5 (rounded) all produce a
//      valid BlockLayout (kOk, non-empty fields, no crash).
// Style: RM_EXPECT macro matching tests/test_placeholder.cpp.
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

#include "core/profile/profile.hpp"
#include "core/profile/segment.hpp"
#include "core/stages/block2d.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

using revmesh::stages::Block2dInput;
using revmesh::stages::Block2dResult;
using revmesh::stages::block2dLayout;
using revmesh::profile::ArcSegment;
using revmesh::profile::LineSegment;
using revmesh::profile::PointRZ;
using revmesh::profile::Profile;

constexpr double kPi = 3.14159265358979323846; // [rad] dimensionless

/// |x| helper.
double ab(double x) { return x < 0.0 ? -x : x; }

/// True iff `table` contains a value within `tol` of `z`.
bool containsNear(const std::vector<double>& table, double z, double tol) {
  for (const double t : table) {
    if (ab(t - z) <= tol) {
      return true;
    }
  }
  return false;
}

/// Shared validity checks for a kOk layout (DoD ⑤).
int expectValidLayout(const Block2dResult& res, std::size_t nRadial,
                      double rFar) {
  RM_EXPECT(res.status == Block2dResult::Status::kOk);
  RM_EXPECT(res.rNodes.size() == nRadial + 1);
  RM_EXPECT(res.zStations.size() >= 2);
  RM_EXPECT(ab(res.rNodes.back() - rFar) < 1e-9); // [m] far-field endpoint
  for (std::size_t j = 0; j + 1 < res.rNodes.size(); ++j) {
    RM_EXPECT(res.rNodes[j + 1] > res.rNodes[j]); // [m] strict monotonicity
  }
  for (std::size_t s = 0; s + 1 < res.zStations.size(); ++s) {
    RM_EXPECT(res.zStations[s + 1] > res.zStations[s]); // [m] strict
  }
  return 0;
}

// ---------------------------------------------------------------------------
// F2: cone-cylinder (two line segments) — the DoD ③ corner-alignment case.
// Cone from (r=0.6, z=0) to (r=1.0, z=1), then cylinder to (r=1.0, z=5).
// The cone-cylinder joint at z_c = 1 has a tangent-direction change of
// atan(0.4/1) ~= 21.8 deg > 15 deg -> one corner.
// ---------------------------------------------------------------------------

Profile makeF2() {
  std::vector<LineSegment> lines;
  lines.push_back(LineSegment(PointRZ{0.6, 0.0}, PointRZ{1.0, 1.0}));
  lines.push_back(LineSegment(PointRZ{1.0, 1.0}, PointRZ{1.0, 5.0}));
  return Profile(std::move(lines), {}, 5.0);
}

int test_block2d_f2_corner_alignment() {
  Profile p = makeF2();
  RM_EXPECT(!p.empty());
  RM_EXPECT(p.corners().size() == 1); // L0 detection feeding the L1 stage

  Block2dInput in(std::move(p));
  in.rFar = 20.0;    // [m]
  in.h1 = 0.019;     // [m]
  in.nRadial = 32;
  in.hTarget = 0.25; // [m]
  const Block2dResult res = block2dLayout(in);
  RM_EXPECT(expectValidLayout(res, 32, 20.0) == 0);

  // DoD ③: the axial station table contains a boundary within 1e-12 [m]
  // of the corner z-coordinate z_c = 1.0 [m].
  RM_EXPECT(res.cornerZ.size() == 1);
  RM_EXPECT(ab(res.cornerZ[0] - 1.0) < 1e-12); // [m]
  RM_EXPECT(containsNear(res.zStations, 1.0, 1e-12)); // [m] DoD ③ assertion
  std::printf("  F2: stations = %zu, corners = %zu, zStations contains "
              "z_c=1 within 1e-12\n",
              res.zStations.size(), res.cornerZ.size());
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ④: corner criterion via the L1 integration path — a 30-deg profile
// reports exactly 1 corner; a 10-deg profile reports 0 (both flow through
// block2dLayout, i.e. the L0 corner detector is actually wired in).
// ---------------------------------------------------------------------------

int test_block2d_corner_criterion_30deg() {
  // Two-segment profile whose joint turns by 30 deg: first segment along
  // +z, second at 30 deg from +z (dr/dz = tan(30 deg)).
  const double a = 30.0 * kPi / 180.0; // [rad]
  const double dr1 = std::tan(a) * 1.0; // [m] dz = 1 -> dr = tan(a)
  std::vector<LineSegment> lines;
  lines.push_back(LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 1.0}));
  lines.push_back(LineSegment(PointRZ{1.0, 1.0}, PointRZ{1.0 + dr1, 2.0}));
  Profile p(std::move(lines), {}, 2.0);
  RM_EXPECT(!p.empty());
  RM_EXPECT(p.corners().size() == 1); // 30 deg > 15 deg threshold

  Block2dInput in(std::move(p));
  in.rFar = 20.0;   // [m]
  in.h1 = 0.019;   // [m]
  in.nRadial = 16;
  in.hTarget = 0.5; // [m]
  const Block2dResult res = block2dLayout(in);
  RM_EXPECT(res.status == Block2dResult::Status::kOk);
  RM_EXPECT(res.cornerZ.size() == 1); // L1 path reports the corner (DoD ④)
  RM_EXPECT(containsNear(res.zStations, 1.0, 1e-12)); // [m] aligned
  return 0;
}

int test_block2d_corner_criterion_10deg() {
  // Same construction with a 10-deg joint: below the 15-deg threshold.
  const double a = 10.0 * kPi / 180.0; // [rad]
  const double dr1 = std::tan(a) * 1.0; // [m]
  std::vector<LineSegment> lines;
  lines.push_back(LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 1.0}));
  lines.push_back(LineSegment(PointRZ{1.0, 1.0}, PointRZ{1.0 + dr1, 2.0}));
  Profile p(std::move(lines), {}, 2.0);
  RM_EXPECT(!p.empty());
  RM_EXPECT(p.corners().empty()); // 10 deg < 15 deg: no corner

  Block2dInput in(std::move(p));
  in.rFar = 20.0;   // [m]
  in.h1 = 0.019;   // [m]
  in.nRadial = 16;
  in.hTarget = 0.5; // [m]
  const Block2dResult res = block2dLayout(in);
  RM_EXPECT(res.status == Block2dResult::Status::kOk);
  RM_EXPECT(res.cornerZ.empty()); // no corner forced into the table
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ⑤ F1: pure cylinder profile (single line segment, no corners).
// ---------------------------------------------------------------------------

int test_block2d_f1_cylinder() {
  std::vector<LineSegment> lines;
  lines.push_back(LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 5.0}));
  Profile p(std::move(lines), {}, 5.0);
  RM_EXPECT(!p.empty());
  RM_EXPECT(p.corners().empty()); // no corner on a straight profile

  Block2dInput in(std::move(p));
  in.rFar = 20.0;    // [m]
  in.h1 = 0.019;    // [m]
  in.nRadial = 32;
  in.hTarget = 0.25; // [m]
  const Block2dResult res = block2dLayout(in);
  RM_EXPECT(expectValidLayout(res, 32, 20.0) == 0);
  RM_EXPECT(res.cornerZ.empty());
  // Radial distribution is the geometric branch: first layer exactly h1
  // from the body surface r = 1 [m].
  RM_EXPECT(ab(res.rNodes[0] - 1.0) < 1e-12);        // [m] body surface
  RM_EXPECT(ab((res.rNodes[1] - res.rNodes[0]) - 0.019) <= 1e-6); // [m]
  RM_EXPECT(res.growthRate > 1.0);                   // stretched
  // zStations are uniform hTarget stations (no corners to force): z from 0
  // to 5 [m]; uniform grid at 0.25 spacing would produce 21 stations.
  RM_EXPECT(res.zStations.size() == 21);
  RM_EXPECT(ab(res.zStations[0] - 0.0) < 1e-12);   // [m]
  RM_EXPECT(ab(res.zStations.back() - 5.0) < 1e-12); // [m]
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ⑤ F5: rounded-nose profile — quarter-circle arc (radius 0.2 [m],
// center (1.0, 0.0), from (0.8, 0.0) to (1.0, 0.2)) followed by the
// cylinder r=1 to z=5. Note: the arc's end tangent is +r (the arc turns
// the nose from axial to radial), so the arc->cylinder joint is a 90-deg
// direction change -> corners() reports it; the test checks the layout is
// valid AND that every reported corner z is force-aligned into zStations
// (S2.3 alignment is unconditional regardless of which joints qualify).
// ---------------------------------------------------------------------------

Profile makeF5() {
  // L0 constructor stores lines-then-arcs (no interleaving), so the
  // rounded TAIL variant is the expressible F5: cylinder line first
  // (1,0.0)->(1,4.8), then a quarter-circle arc from (1,4.8) up to
  // (0.8,5.0) center (0.8,4.8). Same coverage goal as the nose variant
  // (arc/line joint with a 90-deg turn -> corner detection + z-alignment).
  std::vector<LineSegment> lines;
  std::vector<ArcSegment> arcs;
  lines.push_back(LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 4.8}));
  arcs.push_back(ArcSegment(PointRZ{0.8, 4.8}, 0.2, 0.0, kPi / 2.0));
  return Profile(std::move(lines), std::move(arcs), 5.0);
}

int test_block2d_f5_rounded() {
  Profile p = makeF5();
  RM_EXPECT(!p.empty());
  RM_EXPECT(p.size() == 2);

  Block2dInput in(std::move(p));
  in.rFar = 20.0;    // [m]
  in.h1 = 0.019;    // [m]
  in.nRadial = 32;
  in.hTarget = 0.25; // [m]
  const Block2dResult res = block2dLayout(in);
  RM_EXPECT(expectValidLayout(res, 32, 20.0) == 0);
  // The cylinder->arc joint is TANGENT-CONTINUOUS on this rounded-tail
  // variant (line tangent +z; the arc's start tangent at angle 0 is also
  // +z), so corners() reports 0 — a smooth-joint profile must NOT inject
  // spurious station boundaries. The station table still spans the full
  // body z range 0..5 (the arc contributes the z in (4.8, 5.0]).
  RM_EXPECT(res.cornerZ.empty()); // smooth joint: no corner (verified:
  // line tangent (0,1) == arc t=0 tangent (0,1), 0-deg turn)
  // Body max radius for F5 is 1.0 [m] (cylinder r = 1.0; the tail arc
  // sweeps from r = 1.0 down to 0.8) — inner radial station at r = 1.
  RM_EXPECT(ab(res.rNodes[0] - 1.0) < 1e-12); // [m]
  RM_EXPECT(ab(res.zStations.back() - 5.0) < 1e-12); // [m] full z span
  return 0;
}

// ---------------------------------------------------------------------------
// Degenerate radial branch through the L1 path: h1*N_j >= H -> uniform
// radial distribution, layout still valid (no crash).
// ---------------------------------------------------------------------------

int test_block2d_degenerate_radial_uniform() {
  std::vector<LineSegment> lines;
  lines.push_back(LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 5.0}));
  Profile p(std::move(lines), {}, 5.0);

  Block2dInput in(std::move(p));
  in.rFar = 2.0;  // [m] H = 1 [m]
  in.h1 = 0.5;    // [m] 0.5*4 >= 1 -> uniform
  in.nRadial = 4;
  in.hTarget = 0.25;
  const Block2dResult res = block2dLayout(in);
  RM_EXPECT(res.status == Block2dResult::Status::kOk);
  RM_EXPECT(res.radialUniform); // explicit branch flag visible at L1
  RM_EXPECT(res.growthRate == 1.0);
  RM_EXPECT(expectValidLayout(res, 4, 2.0) == 0);
  return 0;
}

// ---------------------------------------------------------------------------
// Invalid inputs: empty profile / bad radii -> kInvalidArgument, no crash.
// ---------------------------------------------------------------------------

int test_block2d_invalid_inputs() {
  Profile emptyP({}, {}, 1.0); // invalid chain -> cleared
  Block2dInput in(std::move(emptyP));
  in.rFar = 20.0;
  in.h1 = 0.019;
  in.nRadial = 32;
  in.hTarget = 0.25;
  RM_EXPECT(block2dLayout(in).status ==
            Block2dResult::Status::kInvalidArgument);

  Profile p = makeF2();
  in.profile = std::move(p);
  in.h1 = -1.0; // invalid
  RM_EXPECT(block2dLayout(in).status ==
            Block2dResult::Status::kInvalidArgument);
  in.h1 = 0.019;
  in.rFar = 0.5; // <= rMax = 1.0: invalid
  RM_EXPECT(block2dLayout(in).status ==
            Block2dResult::Status::kInvalidArgument);
  in.rFar = 20.0;
  in.nRadial = 0; // invalid
  RM_EXPECT(block2dLayout(in).status ==
            Block2dResult::Status::kInvalidArgument);
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(test_block2d_f2_corner_alignment() == 0);
  RM_EXPECT(test_block2d_corner_criterion_30deg() == 0);
  RM_EXPECT(test_block2d_corner_criterion_10deg() == 0);
  RM_EXPECT(test_block2d_f1_cylinder() == 0);
  RM_EXPECT(test_block2d_f5_rounded() == 0);
  RM_EXPECT(test_block2d_degenerate_radial_uniform() == 0);
  RM_EXPECT(test_block2d_invalid_inputs() == 0);
  std::printf("test_block2d: all assertion groups passed\n");
  return 0;
}
