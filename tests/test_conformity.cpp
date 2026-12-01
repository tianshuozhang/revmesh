// TP-9 interface-conformity tests (M2 exit, DEVELOPMENT.md §9 risk item
// "扫掠块与推进块衔接面不共形" -> "M2 金测中加界面共形性专项检查项").
//
// Coverage:
//   ① single-block K-periodic sweep: no interfaces needed (self-closed
//      circumferential periodicity — validate on the periodic declaration);
//   ② cut one swept block at the i mid-station into two blocks sharing the
//      i-face -> Topology::validate kOk + shared-face node-by-node
//      coordinate correspondence (nearlyEqual, 1e-12*scale);
//   ③ mismatched construction (different tangential extents on the shared
//      face) -> kNonConformal, no crash (Status path, §4.4).
// Style: RM_EXPECT matching tests/test_sweep.cpp.
#include <cmath>
#include <cstdio>
#include <utility>
#include <vector>

#include "core/math/nearly_equal.hpp"
#include "core/profile/profile.hpp"
#include "core/profile/segment.hpp"
#include "core/stages/block2d.hpp"
#include "core/stages/sweep.hpp"
#include "core/topology/blockset.hpp"
#include "core/topology/periodic.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

using revmesh::stages::SweepInput;
using revmesh::stages::SweepResult;
using revmesh::stages::sweepBlock;
using revmesh::profile::LineSegment;
using revmesh::profile::PointRZ;
using revmesh::profile::Profile;

constexpr double kPi = 3.14159265358979323846;  // [rad] dimensionless
constexpr double kTwoPi = 2.0 * kPi;             // [rad] dimensionless
constexpr double kScale = 5.0;                 // [m] domain scale
constexpr double kTol = 1e-12 * kScale;        // [m] geometric tier (§4.6.3.1)

double ab(double x) { return x < 0.0 ? -x : x; }

/// F1 profile for a small swept block (nTheta=8, nj=4, ni=6 stations).
Profile makeF1() {
  std::vector<LineSegment> lines;
  lines.push_back(LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 5.0}));
  return Profile(std::move(lines), {}, kScale);
}

/// Build the small swept golden-style block: uniform radial 4 intervals,
/// uniform 6 stations, nTheta=8, rFar=20.
/// \note Returns the sentinel 1x1x1 block when the sweep fails (RM_EXPECT's
/// `return 1` does not fit a Block-returning helper; callers assert the
/// extents they expect, so a sentinel fails loudly at the first extent
/// check — no silent pass).
revmesh::block::Block makeSweptBlock() {
  std::vector<double> rNodes; // [m]
  for (std::size_t j = 0; j <= 4; ++j) {
    rNodes.push_back(1.0 + 19.0 * static_cast<double>(j) / 4.0);
  }
  std::vector<double> zStations; // [m]
  for (std::size_t i = 0; i < 6; ++i) {
    zStations.push_back(5.0 * static_cast<double>(i) / 5.0);
  }
  SweepInput in(makeF1());
  in.rNodes = rNodes;
  in.zStations = zStations;
  in.rFar = 20.0;
  in.nTheta = 8;
  in.hSurface = 0.05;
  SweepResult res = sweepBlock(in);
  if (res.status != SweepResult::Status::kOk) {
    std::printf("FAIL makeSweptBlock: sweep status %d\n",
                static_cast<int>(res.status));
    return revmesh::block::Block(1, 1, 1, false, false, false);
  }
  return std::move(res.block);
}

// ---------------------------------------------------------------------------
// ① Single-block K-periodic: no interface, periodic self-closure validates.
// ---------------------------------------------------------------------------

int test_single_block_periodic_self_closed() {
  revmesh::topology::BlockSet blocks;
  const int32_t id = blocks.addBlock(makeSweptBlock());
  RM_EXPECT(blocks.block(id).grid().periodic(2));

  revmesh::topology::PeriodicTopology periodic;
  revmesh::topology::PeriodicPair pair;
  pair.block = id;
  pair.dualBlock = id; // self-closed circumferential periodicity
  pair.face = revmesh::topology::Face::kKMin;
  pair.dualFace = revmesh::topology::Face::kKMax;
  periodic.addPeriodicPair(pair);
  RM_EXPECT(periodic.size() == 1);

  const revmesh::topology::Status st = periodic.validate(blocks.grids());
  RM_EXPECT(st == revmesh::topology::Status::kOk);

  // Topology with no interfaces trivially validates (kOk).
  RM_EXPECT(blocks.validate() == revmesh::topology::Status::kOk);

  // Self-consistency of the periodic INDEX-WRAP semantics: k=0 and k=nk-1
  // are DISTINCT physical nodes (theta=0 and theta=2pi-dTheta — different
  // coordinates); periodicity means the INDEX wraps: node(i,j,k=nk)
  // resolves to the SAME stored node as (i,j,0), and node(i,j,-1) to
  // (i,j,nk-1). Assert the wrap identity (API §3.1 modulo indexing) —
  // NOT "k=0 coords == k=nk-1 coords" (that would be a duplicated seam
  // node, exactly what the modulo design avoids, DEVELOPMENT §3.2).
  const revmesh::block::Block& blk = blocks.block(id);
  const int32_t nk = blk.grid().extent(2);
  const int32_t nkM1 = nk - 1;
  for (int32_t i = 0; i < blk.grid().extent(0); i += 2) {
    for (int32_t j = 0; j < blk.grid().extent(1); j += 2) {
      const revmesh::block::NodePoint a = blk.node(i, j, nk);   // wraps
      const revmesh::block::NodePoint a0 = blk.node(i, j, 0);
      RM_EXPECT(revmesh::math::nearlyEqual(a.x, a0.x, kTol)); // [m]
      RM_EXPECT(revmesh::math::nearlyEqual(a.y, a0.y, kTol)); // [m]
      const revmesh::block::NodePoint b = blk.node(i, j, -1);  // wraps back
      const revmesh::block::NodePoint bN = blk.node(i, j, nkM1);
      RM_EXPECT(revmesh::math::nearlyEqual(b.x, bN.x, kTol)); // [m]
      RM_EXPECT(revmesh::math::nearlyEqual(b.y, bN.y, kTol)); // [m]
    }
  }
  // And the last stored node k=nk-1 sits at theta = 2pi - dTheta (distinct
  // from k=0 at theta=0): the angular gap between k=nk-1 and k=nk(=0)
  // equals dTheta, i.e. uniform spacing holds across the seam.
  {
    const double dTheta = kTwoPi / static_cast<double>(nk); // [rad]
    const revmesh::block::NodePoint last = blk.node(0, 0, nkM1);
    const double rLast = std::sqrt(last.x * last.x + last.y * last.y); // [m]
    const double thetaLast = std::atan2(last.y, last.x);                // [rad]
    // theta of k=nk-1 should be -dTheta (equivalently 2pi - dTheta);
    // |thetaLast - (-dTheta)| < 1e-12 [rad]
    RM_EXPECT(revmesh::math::nearlyEqual(thetaLast, -dTheta, 1e-12)); // [rad]
    RM_EXPECT(rLast > 0.0); // [m] sanity: on the far-field circle
  }
  std::printf("  single-block periodic: kOk, index-wrap verified at nk=%d\n",
              nk);
  return 0;
}

// ---------------------------------------------------------------------------
// ② Two-block split at the i mid-station: shared i-face conformity.
// ---------------------------------------------------------------------------

/// Extract the i-slab [i0, i0+niSlab) of a swept block into a new Block.
/// \param blk source block
/// \param i0 first station of the slab
/// \param niSlab station count of the slab (>= 2)
/// \param perK inherit K periodicity (true for circumferential closure)
revmesh::block::Block slabOf(const revmesh::block::Block& blk, int32_t i0,
                             int32_t niSlab) {
  const int32_t nj = blk.grid().extent(1);
  const int32_t nk = blk.grid().extent(2);
  revmesh::block::Block sub(niSlab, nj, nk, false, false, true);
  for (int32_t i = 0; i < niSlab; ++i) {
    for (int32_t j = 0; j < nj; ++j) {
      for (int32_t k = 0; k < nk; ++k) {
        const revmesh::block::NodePoint p = blk.node(i0 + i, j, k);
        sub.setNode(i, j, k, p.x, p.y, p.z);
      }
    }
  }
  return sub;
}

int test_two_block_split_conformal() {
  const revmesh::block::Block whole = makeSweptBlock();
  const int32_t ni = whole.grid().extent(0); // 6
  RM_EXPECT(ni == 6);
  const int32_t iMid = ni / 2; // 3 -> split at station z=3.0

  // Two slabs sharing the mid station z=3.0: slab A = stations [0..3],
  // slab B = stations [3..5] — the shared plane is i=3 of A (kIMax) and
  // i=0 of B (kIMin) at the SAME coordinates (copied from the same source).
  revmesh::block::Block a = slabOf(whole, 0, iMid + 1);
  revmesh::block::Block b = slabOf(whole, iMid, ni - iMid);

  revmesh::topology::BlockSet blocks;
  const int32_t idA = blocks.addBlock(std::move(a));
  const int32_t idB = blocks.addBlock(std::move(b));
  RM_EXPECT(blocks.blockCount() == 2);

  // Shared-face extents: i-faces of both blocks are tangential (j,k) =
  // (5, 8) NODE COUNTS on both sides — conformal (5 = 4 radial intervals
  // + 1 node; faceExtent reports node extents, not intervals).
  using revmesh::topology::Face;
  using revmesh::topology::InterfaceFace;
  InterfaceFace iface;
  iface.blockA = idA;
  iface.faceA = Face::kIMax;
  iface.blockB = idB;
  iface.faceB = Face::kIMin;
  // 1-to-1 node pairing in (j,k) row-major on both faces.
  const revmesh::block::Block& blkA = blocks.block(idA);
  const revmesh::block::Block& blkB = blocks.block(idB);
  const revmesh::topology::FaceExtent ea =
      revmesh::topology::faceExtent(blkA.grid(), Face::kIMax);
  RM_EXPECT(ea.a == 5 && ea.b == 8); // (j nodes, k nodes)
  for (int32_t j = 0; j < ea.a; ++j) {
    for (int32_t k = 0; k < ea.b; ++k) {
      const int64_t fa =
          revmesh::topology::faceFlat(blkA.grid(), Face::kIMax, j, k);
      const int64_t fb =
          revmesh::topology::faceFlat(blkB.grid(), Face::kIMin, j, k);
      iface.flatA.push_back(fa);
      iface.flatB.push_back(fb);
    }
  }
  blocks.topology().addInterface(iface);
  RM_EXPECT(blocks.topology().interfaceCount() == 1);

  // Validate: conformal (same-size, 1-to-1, both blocks present).
  const revmesh::topology::Status st = blocks.validate();
  RM_EXPECT(st == revmesh::topology::Status::kOk);
  std::printf("  two-block split: validate kOk (pairCount=%zu)\n",
              iface.pairCount());

  // Node-by-node correspondence at the shared plane: block A's iMax node
  // (j,k) == block B's iMin node (j,k), nearlyEqual at geometric tier.
  // (Both are copies of the same source station — the "cut" construction
  // guarantees this; the assert pins the InterfaceFace semantics.)
  const int32_t niA = blkA.grid().extent(0);
  const int32_t niB = blkB.grid().extent(0);
  RM_EXPECT(niA == 4 && niB == 3);
  std::size_t checked = 0;
  for (int32_t j = 0; j < ea.a; ++j) {
    for (int32_t k = 0; k < ea.b; ++k) {
      const revmesh::block::NodePoint pA =
          blkA.node(niA - 1, j, k); // iMax of A
      const revmesh::block::NodePoint pB = blkB.node(0, j, k); // iMin of B
      RM_EXPECT(revmesh::math::nearlyEqual(pA.x, pB.x, kTol)); // [m]
      RM_EXPECT(revmesh::math::nearlyEqual(pA.y, pB.y, kTol)); // [m]
      RM_EXPECT(revmesh::math::nearlyEqual(pA.z, pB.z, kTol)); // [m]
      ++checked;
    }
  }
  RM_EXPECT(checked == 5 * 8); // (j nodes=5) x (k nodes=8)
  std::printf("  shared plane: %zu node pairs, all nearlyEqual (<%.1e [m])\n",
              checked, kTol);

  // Shared plane really is the mid station z=3.0 [m] (uniform 6 stations
  // 0,1,2,3,4,5 over [0,5]: the i=3 cut station is z=3, not 2.5).
  const revmesh::block::NodePoint pMid = blkA.node(niA - 1, 0, 0);
  RM_EXPECT(ab(pMid.z - 3.0) < kTol); // [m]
  return 0;
}

// ---------------------------------------------------------------------------
// ③ Mismatched construction: kNonConformal, no crash.
// ---------------------------------------------------------------------------

int test_two_block_mismatch_rejected() {
  // Block B with a DIFFERENT radial node count: a's i-face has (j,k) =
  // (5, 8) node extents (source nj=5 preserved by the slab), b is built
  // with nj=6 -> tangential node counts differ -> kNonConformal.
  const revmesh::block::Block wholeA = makeSweptBlock();
  revmesh::block::Block a = slabOf(wholeA, 0, 4);            // (4, 5, 8)
  // Mismatched neighbor: ni=3, nj=6 (radial +1 node), nk=8, distinct
  // coordinates (clamped source copy — the extent mismatch is the
  // trigger under test; node equality is not even consulted).
  revmesh::block::Block b(3, 6, 8, false, false, true);
  for (int32_t i = 0; i < 3; ++i) {
    for (int32_t j = 0; j < 6; ++j) {
      for (int32_t k = 0; k < 8; ++k) {
        revmesh::block::NodePoint p =
            wholeA.node(i + 3, j < 5 ? j : 4, k); // clamp j into the source
        b.setNode(i, j, k, p.x, p.y, p.z);
      }
    }
  }

  revmesh::topology::BlockSet blocks;
  const int32_t idA = blocks.addBlock(std::move(a));
  const int32_t idB = blocks.addBlock(std::move(b));
  using revmesh::topology::Face;
  using revmesh::topology::InterfaceFace;
  InterfaceFace iface;
  iface.blockA = idA;
  iface.faceA = Face::kIMax;
  iface.blockB = idB;
  iface.faceB = Face::kIMin;
  // populate the pair tables with the (naively) same (a,b) loop — the
  // extents mismatch is detected by validate(), not by the loop.
  const revmesh::block::Block& blkA = blocks.block(idA);
  const revmesh::block::Block& blkB = blocks.block(idB);
  for (int32_t j = 0; j < 4; ++j) {
    for (int32_t k = 0; k < 8; ++k) {
      iface.flatA.push_back(
          revmesh::topology::faceFlat(blkA.grid(), Face::kIMax, j, k));
      iface.flatB.push_back(
          revmesh::topology::faceFlat(blkB.grid(), Face::kIMin, j, k));
    }
  }
  blocks.topology().addInterface(iface);

  const revmesh::topology::Status st = blocks.validate();
  RM_EXPECT(st == revmesh::topology::Status::kNonConformal);
  std::printf("  mismatched (j 4 vs 5): kNonConformal (%d), no crash\n",
              static_cast<int>(st));

  // K-extent mismatch also reports kNonConformal (a second flavor).
  revmesh::topology::Topology topo2;
  topo2.registerBlock(0);
  topo2.registerBlock(1);
  InterfaceFace iface2;
  iface2.blockA = 0;
  iface2.faceA = Face::kIMax;
  iface2.blockB = 1;
  iface2.faceB = Face::kIMin;
  topo2.addInterface(iface2);
  const revmesh::topology::Status st2 = topo2.validate(
      {revmesh::block::IndexGrid(4, 4, 8, false, false, true),
       revmesh::block::IndexGrid(3, 4, 16, false, false, true)});
  RM_EXPECT(st2 == revmesh::topology::Status::kNonConformal);
  std::printf("  mismatched (k 8 vs 16): kNonConformal (%d), no crash\n",
              static_cast<int>(st2));
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(test_single_block_periodic_self_closed() == 0);
  RM_EXPECT(test_two_block_split_conformal() == 0);
  RM_EXPECT(test_two_block_mismatch_rejected() == 0);
  std::printf("test_conformity: all interface-conformity checks passed\n");
  return 0;
}
