// L5 prototype tests — pole-core block (§3.2a option A, phase-2 interior
// mesh). DoD:
//   ① F2 closed-cone interior mesh generates: two blocks (core + outer);
//   ② wedge/total volume vs the ANALYTIC frustum formula (S1.3
//      line_segment_volume math, discrete trilinear-exact口径): the
//      2x2x2 Gauss cellVolume is exact for the trilinear map, and the
//      j-telescoping makes the block sums equal the closed form —
//      asserted at rel 1e-12 (rounding only);
//   ③ explicit degenerate counts (P3口径: hex fraction < 100% with the
//      wedges counted out);
//   ④ outer block all-hex (flat-end cylinder case: zero degenerates;
//      closed-nose F2 case: only pole-point cells, no axis wedges);
//   ⑤ two-block interface conformity (Topology validate + node-by-node
//      coordinate correspondence at the shared J face).
// Style: RM_EXPECT matching tests/test_conformity.cpp.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

#include "core/block/block.hpp"
#include "core/math/nearly_equal.hpp"
#include "core/quality/metrics.hpp"
#include "core/stages/pole_core.hpp"
#include "core/topology/blockset.hpp"
#include "core/topology/topology.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

using revmesh::stages::PoleCoreCounts;
using revmesh::stages::PoleCoreInput;
using revmesh::stages::PoleCoreResult;
using revmesh::stages::poleCoreMesh;

constexpr double kPi = 3.14159265358979323846; // [rad] dimensionless
constexpr double kScale = 5.0;                 // [m] domain scale
constexpr double kTol = 1e-12 * kScale;        // [m] geometric tier (§4.6.3.1)
/// Relative tolerance for the exact closed-form volume identity (the
/// Gauss rule is exact for trilinear maps; only rounding remains).
constexpr double kVolRelTol = 1e-12;           // dimensionless

double ab(double x) { return x < 0.0 ? -x : x; }

/// Deterministic Kahan sum (§4.6.3.2 / §4.6.9 serial-reduction rule).
class Kahan {
public:
  void add(double v) {
    const double y = v - comp_;
    const double t = sum_ + y;
    comp_ = (t - sum_) - y;
    sum_ = t;
  }
  double value() const { return sum_; }

private:
  double sum_ = 0.0;  // [m^3] running sum
  double comp_ = 0.0; // [m^3] compensation
};

/// F2 closed cone: nose pole at z=0 (r=0), tail r=1 at z=5. Piecewise
/// LINEAR surface — the interpolation in pole_core is exact for it.
PoleCoreInput makeF2Cone(int32_t nTheta, int32_t stations) {
  PoleCoreInput in;
  in.zSurf = {0.0, 5.0}; // [m]
  in.rSurf = {0.0, 1.0}; // [m] closed nose at z=0
  // zStations filled below [m]
  for (int32_t s = 0; s < stations; ++s) {
    in.zStations.push_back(5.0 * static_cast<double>(s) /
                           static_cast<double>(stations - 1));
  }
  in.nTheta = nTheta;
  in.coreFraction = 0.5; // dimensionless
  in.nCoreLayers = 3;
  in.nOuterLayers = 5;
  return in;
}

/// Flat-end cylinder interior (r=1 everywhere): NO closed pole — the
/// clean all-hex outer-block case for DoD ④.
PoleCoreInput makeCylinder(int32_t nTheta, int32_t stations) {
  PoleCoreInput in;
  in.zSurf = {0.0, 5.0}; // [m]
  in.rSurf = {1.0, 1.0}; // [m] open (flat) ends
  // zStations filled below [m]
  for (int32_t s = 0; s < stations; ++s) {
    in.zStations.push_back(5.0 * static_cast<double>(s) /
                           static_cast<double>(stations - 1));
  }
  in.nTheta = nTheta;
  in.coreFraction = 0.5;
  in.nCoreLayers = 3;
  in.nOuterLayers = 5;
  return in;
}

/// Analytic volume of the F2 cone (S1.3 frustum closed form):
/// V = pi * dz / 3 * (r0^2 + r0*r1 + r1^2) with r0=0, r1=1, dz=5.
double coneAnalyticVolume() { return kPi * 5.0 / 3.0; } // [m^3]

/// Sum of cell volumes of one block via the exact trilinear cellVolume
/// (quality L0), Kahan-accumulated. Corner order: edge_numbering.hpp
/// bits — corner n = (i + n&1, j + (n>>1)&1, k + (n>>2)&1), K wrapped.
/// \param blk filled structured block (periodic K)
/// \param minVolume floor for the per-cell positivity check [m^3]
/// \returns {total volume, min per-cell volume} [m^3]
std::pair<double, double> blockVolumes(const revmesh::block::Block& blk) {
  Kahan sum;
  double minV = 1e300; // [m^3]
  const int32_t ni = blk.grid().extent(0);
  const int32_t nj = blk.grid().extent(1);
  const int32_t nk = blk.grid().extent(2);
  const int32_t cellNk = blk.grid().cellExtent(2); // == nk (periodic)
  for (int32_t i = 0; i + 1 < ni; ++i) {
    for (int32_t j = 0; j + 1 < nj; ++j) {
      for (int32_t k = 0; k < cellNk; ++k) {
        double x[8];
        double y[8];
        double z[8];
        for (int n = 0; n < 8; ++n) {
          const int32_t ci = i + (n & 1);
          const int32_t cj = j + ((n >> 1) & 1);
          const int32_t ckRaw = k + ((n >> 2) & 1);
          const int32_t ck = (ckRaw % nk + nk) % nk;
          const revmesh::block::NodePoint p = blk.node(ci, cj, ck);
          x[n] = p.x;
          y[n] = p.y;
          z[n] = p.z;
        }
        const double v = revmesh::quality::cellVolume(x, y, z); // [m^3]
        sum.add(v);
        if (v < minV) {
          minV = v;
        }
      }
    }
  }
  return {sum.value(), minV};
}

// ---------------------------------------------------------------------------
// DoD ① + ② + ③: F2 closed cone — generation, volume identity, counts.
// ---------------------------------------------------------------------------

int test_f2_cone_generate_volume_counts() {
  constexpr int32_t kNTheta = 16;
  constexpr int32_t kStations = 7; // 6 axial intervals
  PoleCoreResult res = poleCoreMesh(makeF2Cone(kNTheta, kStations));
  RM_EXPECT(res.status == PoleCoreResult::Status::kOk);

  // ① two blocks with the contracted extents (core + outer, K periodic).
  RM_EXPECT(res.core.grid().extent(0) == kStations);
  RM_EXPECT(res.core.grid().extent(1) == 4); // nCoreLayers + 1
  RM_EXPECT(res.core.grid().extent(2) == kNTheta);
  RM_EXPECT(res.core.grid().periodic(2));
  RM_EXPECT(res.outer.grid().extent(0) == kStations);
  RM_EXPECT(res.outer.grid().extent(1) == 6); // nOuterLayers + 1
  RM_EXPECT(res.outer.grid().extent(2) == kNTheta);
  RM_EXPECT(res.outer.grid().periodic(2));

  // Pole collapse invariant: the whole j=0 layer of the core sits
  // EXACTLY on the axis (0, 0, z_i) for every k.
  for (int32_t i = 0; i < kStations; ++i) {
    for (int32_t k = 0; k < kNTheta; ++k) {
      const revmesh::block::NodePoint p = res.core.node(i, 0, k);
      RM_EXPECT(ab(p.x) < kTol); // [m]
      RM_EXPECT(ab(p.y) < kTol); // [m]
    }
  }
  // Interface radii: core j-max == f * r_s(z_i); outer j-max == r_s(z_i)
  // (cone: r_s(z) = z/5).
  for (int32_t i = 0; i < kStations; ++i) {
    const double z = res.core.node(i, 0, 0).z;          // [m]
    const double rS = z / 5.0;                          // [m]
    const revmesh::block::NodePoint pc = res.core.node(i, 3, 0);
    const revmesh::block::NodePoint po = res.outer.node(i, 5, 0);
    const double rc = std::sqrt(pc.x * pc.x + pc.y * pc.y); // [m]
    const double ro = std::sqrt(po.x * po.x + po.y * po.y); // [m]
    RM_EXPECT(ab(rc - 0.5 * rS) < kTol);                   // [m]
    RM_EXPECT(ab(ro - rS) < kTol);                         // [m]
  }

  // ② volume identity — DISCRETE closed form (§4.6.9: analytic reference,
  //    but for the DISCRETIZED geometry, not the smooth solid):
  //    the mesh uses chords (regular n-gon cross-sections), so the exact
  //    expected volume is the analytic frustum integral times the chord
  //    factor n*sin(dTheta)/2. The 2x2x2 Gauss cellVolume is exact for
  //    each trilinear cell and the j-layers telescope, so the identity
  //    holds to rounding:
  //      V_total = n*sin(dTheta)/2 * sum_i dz_i*(r_i^2+r_i*r_{i+1}+r_{i+1}^2)/3
  //    (the /3 is the exact mean of r^2 over a linear frustum interval;
  //    n*sin(dTheta)/2 is the chord-polygon disk-area factor)
  //    and V_core == f^2 * V_total, V_outer == (1-f^2) * V_total
  //    (radius-linear split -> volume ~ r^2). The smooth-solid analytic
  //    volume is reported alongside as the chord-bias context (the
  //    sin(dTheta)/dTheta -> 1 convergence is the nTheta refinement path).
  const auto volsCore = blockVolumes(res.core);
  const auto volsOuter = blockVolumes(res.outer);
  const double dTheta = 2.0 * kPi / static_cast<double>(kNTheta); // [rad]
  const double chordFactor =
      static_cast<double>(kNTheta) * std::sin(dTheta) / 2.0; // dimensionless
  // Discrete frustum sum over the station radii r_i = z_i/5 (cone).
  Kahan frustum;
  for (int32_t i = 0; i + 1 < kStations; ++i) {
    const double zi = res.core.node(i, 0, 0).z;      // [m]
    const double zo = res.core.node(i + 1, 0, 0).z;  // [m]
    const double ri = zi / 5.0;                      // [m]
    const double ro = zo / 5.0;                      // [m]
    frustum.add((zo - zi) * (ri * ri + ri * ro + ro * ro) / 3.0); // [m^3]
  }
  const double vDiscrete = chordFactor * frustum.value(); // [m^3]
  const double vTotal = volsCore.first + volsOuter.first;
  RM_EXPECT(volsCore.second > 0.0); // [m^3] no inverted/zero cells
  RM_EXPECT(volsOuter.second > 0.0);
  RM_EXPECT(ab(vTotal - vDiscrete) < kVolRelTol * vDiscrete);
  RM_EXPECT(ab(volsCore.first - 0.25 * vDiscrete) < kVolRelTol * vDiscrete);
  RM_EXPECT(ab(volsOuter.first - 0.75 * vDiscrete) <
            kVolRelTol * vDiscrete);
  const double vAnalytic = coneAnalyticVolume(); // [m^3]
  std::printf("  F2 cone: V_total=%.12e (discrete %.12e, rel %.1e; "
              "smooth analytic %.12e, chord factor %.4f)\n",
              vTotal, vDiscrete, ab(vTotal - vDiscrete) / vDiscrete,
              vAnalytic, chordFactor * 2.0 / kPi);

  // ③ explicit counts (P3口径). Closed nose at z=0: the whole i=0
  // cross-section is the pole POINT, so every cell of the first axial
  // interval is a pole-point cell (both blocks); the core j=0 layer is
  // the axis-wedge ring at every station.
  const PoleCoreCounts& cc = res.coreCounts;
  const PoleCoreCounts& oc = res.outerCounts;
  const int64_t coreTotal = 6 * 3 * kNTheta;  // intervals*jLayers*nTheta
  const int64_t outerTotal = 6 * 5 * kNTheta;
  RM_EXPECT(cc.totalCells == coreTotal);
  RM_EXPECT(oc.totalCells == outerTotal);
  RM_EXPECT(res.totalCounts.totalCells == coreTotal + outerTotal);
  RM_EXPECT(cc.axisWedgeCount == 6 * kNTheta); // j=0 ring, all intervals
  RM_EXPECT(oc.axisWedgeCount == 0);           // outer never axis-collapsed
  RM_EXPECT(cc.polePointCount == 3 * kNTheta); // interval i=0, all j
  RM_EXPECT(oc.polePointCount == 5 * kNTheta); // interval i=0, all j
  // hex = cells with NEITHER flag:
  // core: 6*3*N - 6*N - 3*N + N(overlap) = 10*N; outer: 6*5*N - 5*N = 25*N
  RM_EXPECT(cc.hexCount == 10 * kNTheta);
  RM_EXPECT(oc.hexCount == 25 * kNTheta);
  RM_EXPECT(res.totalCounts.hexCount == cc.hexCount + oc.hexCount);
  // P3-style report: hex fraction < 100% AND accounting closes
  // (hex + flagged - overlap == total, since a cell with both flags is
  // counted in each degenerate bucket but once as non-hex).
  RM_EXPECT(cc.hexCount + cc.axisWedgeCount + cc.polePointCount -
                kNTheta ==
            cc.totalCells);
  RM_EXPECT(oc.hexCount + oc.axisWedgeCount + oc.polePointCount ==
            oc.totalCells);
  const double hexFrac =
      static_cast<double>(res.totalCounts.hexCount) /
      static_cast<double>(res.totalCounts.totalCells);
  std::printf("  counts: total=%lld hex=%lld (%.1f%%) wedges=%lld "
              "polePoints=%lld\n",
              static_cast<long long>(res.totalCounts.totalCells),
              static_cast<long long>(res.totalCounts.hexCount),
              100.0 * hexFrac,
              static_cast<long long>(res.totalCounts.axisWedgeCount),
              static_cast<long long>(res.totalCounts.polePointCount));
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ④: outer block all-hex — flat-end cylinder (clean case) and the
// F2 closed-nose flavor (only pole-point degenerates, no wedges).
// ---------------------------------------------------------------------------

int test_outer_all_hex_cylinder() {
  constexpr int32_t kNTheta = 12;
  PoleCoreResult res = poleCoreMesh(makeCylinder(kNTheta, 5));
  RM_EXPECT(res.status == PoleCoreResult::Status::kOk);

  // Flat ends: the outer block has ZERO degenerate cells — all hex.
  const PoleCoreCounts& oc = res.outerCounts;
  RM_EXPECT(oc.totalCells == 4 * 5 * kNTheta);
  RM_EXPECT(oc.hexCount == oc.totalCells);
  RM_EXPECT(oc.axisWedgeCount == 0);
  RM_EXPECT(oc.polePointCount == 0);
  // Core: only the j=0 axis-wedge ring, everywhere else hex.
  const PoleCoreCounts& cc = res.coreCounts;
  RM_EXPECT(cc.axisWedgeCount == 4 * kNTheta);
  RM_EXPECT(cc.polePointCount == 0);
  RM_EXPECT(cc.hexCount == cc.totalCells - cc.axisWedgeCount);
  // Cylinder volume identity (discrete口径, chord factor as above):
  // V = chordFactor * r^2 * h, core f^2 share.
  const auto volsCore = blockVolumes(res.core);
  const auto volsOuter = blockVolumes(res.outer);
  const double dTheta = 2.0 * kPi / static_cast<double>(kNTheta); // [rad]
  const double chordFactor =
      static_cast<double>(kNTheta) * std::sin(dTheta) / 2.0; // dimensionless
  const double vDiscrete = chordFactor * 1.0 * 5.0;          // [m^3]
  RM_EXPECT(ab(volsCore.first + volsOuter.first - vDiscrete) <
            kVolRelTol * vDiscrete);
  RM_EXPECT(ab(volsCore.first - 0.25 * vDiscrete) < kVolRelTol * vDiscrete);
  std::printf("  cylinder: outer all-hex (%lld cells), V=%.12e "
              "(discrete %.12e)\n",
              static_cast<long long>(oc.totalCells),
              volsCore.first + volsOuter.first, vDiscrete);
  return 0;
}

int test_outer_f2_no_wedges() {
  // Closed-nose F2: the outer block's ONLY degenerates are the
  // pole-point cells of the nose interval — no axis wedges ever
  // (the wedge mechanism is exclusive to the core block by design).
  PoleCoreResult res = poleCoreMesh(makeF2Cone(8, 4));
  RM_EXPECT(res.status == PoleCoreResult::Status::kOk);
  RM_EXPECT(res.outerCounts.axisWedgeCount == 0);
  RM_EXPECT(res.outerCounts.polePointCount == 5 * 8);
  RM_EXPECT(res.outerCounts.hexCount ==
            res.outerCounts.totalCells - res.outerCounts.polePointCount);
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ⑤: interface conformity — BlockSet + Topology validate + shared
// face node-by-node coordinate correspondence.
// ---------------------------------------------------------------------------

int test_interface_conformal() {
  constexpr int32_t kNTheta = 16;
  constexpr int32_t kStations = 7;
  PoleCoreResult res = poleCoreMesh(makeF2Cone(kNTheta, kStations));
  RM_EXPECT(res.status == PoleCoreResult::Status::kOk);

  revmesh::topology::BlockSet blocks;
  const int32_t idCore = blocks.addBlock(std::move(res.core));
  const int32_t idOuter = blocks.addBlock(std::move(res.outer));
  RM_EXPECT(blocks.blockCount() == 2);

  using revmesh::topology::Face;
  using revmesh::topology::InterfaceFace;
  InterfaceFace iface;
  iface.blockA = idCore;
  iface.faceA = Face::kJMax; // core outer edge
  iface.blockB = idOuter;
  iface.faceB = Face::kJMin; // outer inner edge
  // 1-to-1 node pairing in (i, k) row-major on both faces (identical
  // tangential extents by construction — same ni and nTheta).
  const revmesh::block::Block& blkCore = blocks.block(idCore);
  const revmesh::block::Block& blkOuter = blocks.block(idOuter);
  const revmesh::topology::FaceExtent ea =
      revmesh::topology::faceExtent(blkCore.grid(), Face::kJMax);
  RM_EXPECT(ea.a == kStations && ea.b == kNTheta);
  const int32_t jCoreMax = blkCore.grid().extent(1) - 1;
  for (int32_t i = 0; i < ea.a; ++i) {
    for (int32_t k = 0; k < ea.b; ++k) {
      iface.flatA.push_back(
          revmesh::topology::faceFlat(blkCore.grid(), Face::kJMax, i, k));
      iface.flatB.push_back(
          revmesh::topology::faceFlat(blkOuter.grid(), Face::kJMin, i, k));
    }
  }
  blocks.topology().addInterface(iface);
  RM_EXPECT(blocks.topology().interfaceCount() == 1);

  // Topology validate: conformal (same tangential node counts, 1-to-1).
  const revmesh::topology::Status st = blocks.validate();
  RM_EXPECT(st == revmesh::topology::Status::kOk);

  // Node-by-node correspondence: core (i, jMax, k) == outer (i, 0, k)
  // at the geometric tier — both were placed at f * r_s(z_i) with the
  // same theta table, so equality is exact to rounding.
  std::size_t checked = 0;
  for (int32_t i = 0; i < ea.a; ++i) {
    for (int32_t k = 0; k < ea.b; ++k) {
      const revmesh::block::NodePoint pA = blkCore.node(i, jCoreMax, k);
      const revmesh::block::NodePoint pB = blkOuter.node(i, 0, k);
      RM_EXPECT(revmesh::math::nearlyEqual(pA.x, pB.x, kTol)); // [m]
      RM_EXPECT(revmesh::math::nearlyEqual(pA.y, pB.y, kTol)); // [m]
      RM_EXPECT(revmesh::math::nearlyEqual(pA.z, pB.z, kTol)); // [m]
      ++checked;
    }
  }
  RM_EXPECT(checked == static_cast<std::size_t>(kStations) *
                           static_cast<std::size_t>(kNTheta));
  std::printf("  interface: validate kOk, %zu node pairs coincident\n",
              checked);
  return 0;
}

// ---------------------------------------------------------------------------
// Invalid-input rejections (Status path, §4.6.5 — no crash on bad data).
// ---------------------------------------------------------------------------

int test_invalid_inputs_rejected() {
  PoleCoreInput in = makeF2Cone(8, 4);
  // r < 0 in the surface table.
  {
    PoleCoreInput bad = in;
    bad.rSurf[1] = -0.1; // [m]
    RM_EXPECT(poleCoreMesh(bad).status ==
              PoleCoreResult::Status::kInvalidArgument);
  }
  // coreFraction out of (0, 1).
  {
    PoleCoreInput bad = in;
    bad.coreFraction = 0.0;
    RM_EXPECT(poleCoreMesh(bad).status ==
              PoleCoreResult::Status::kInvalidArgument);
    bad.coreFraction = 1.0;
    RM_EXPECT(poleCoreMesh(bad).status ==
              PoleCoreResult::Status::kInvalidArgument);
  }
  // zStations outside the surface z-range.
  {
    PoleCoreInput bad = in;
    bad.zStations.back() = 6.0; // [m] > zSurf.back()
    RM_EXPECT(poleCoreMesh(bad).status ==
              PoleCoreResult::Status::kInvalidArgument);
  }
  // All-zero radii (no body).
  {
    PoleCoreInput bad = in;
    bad.rSurf = {0.0, 0.0};
    RM_EXPECT(poleCoreMesh(bad).status ==
              PoleCoreResult::Status::kInvalidArgument);
  }
  // nTheta too small.
  {
    PoleCoreInput bad = in;
    bad.nTheta = 2;
    RM_EXPECT(poleCoreMesh(bad).status ==
              PoleCoreResult::Status::kInvalidArgument);
  }
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(test_f2_cone_generate_volume_counts() == 0);
  RM_EXPECT(test_outer_all_hex_cylinder() == 0);
  RM_EXPECT(test_outer_f2_no_wedges() == 0);
  RM_EXPECT(test_interface_conformal() == 0);
  RM_EXPECT(test_invalid_inputs_rejected() == 0);
  std::printf("test_pole_core: all pole-core prototype checks passed\n");
  return 0;
}
