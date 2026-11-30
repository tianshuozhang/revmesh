// TP-2 DoD tests for core/block (index + block).
// Style: RM_EXPECT macro mirroring tests/test_placeholder.cpp.
#include <cstdio>

#include "core/block/block.hpp"
#include "core/math/nearly_equal.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

using revmesh::math::nearlyEqual;

int testBlockIndexRoundTrip5x5x5() {
  constexpr int32_t ni = 5, nj = 5, nk = 5;
  revmesh::block::Block blk(ni, nj, nk, false, false, false);
  RM_EXPECT(blk.nodeCount() == 125);
  RM_EXPECT(blk.cellCount() == 64); // (5-1)^3, no periodic dim
  for (int32_t i = 0; i < ni; ++i) {
    for (int32_t j = 0; j < nj; ++j) {
      for (int32_t k = 0; k < nk; ++k) {
        const double px = static_cast<double>(i);        // [m] test coordinate
        const double py = 0.25 * static_cast<double>(j); // [m] test coordinate
        const double pz = -1.5 * static_cast<double>(k); // [m] test coordinate
        blk.setNode(i, j, k, px, py, pz);
      }
    }
  }
  // DoD ①: read-back equality within abs_tol tier (1e-12), via the
  // unified nearly_equal tool (DEVELOPMENT §4.6.3.1 bans hand-written
  // fabs(a-b) < eps and raw == on scalars)
  constexpr double kTol = 1e-12; // [m] abs_tol, geometry-construction tier
  for (int32_t i = 0; i < ni; ++i) {
    for (int32_t j = 0; j < nj; ++j) {
      for (int32_t k = 0; k < nk; ++k) {
        const revmesh::block::NodePoint p = blk.node(i, j, k);
        RM_EXPECT(nearlyEqual(p.x, static_cast<double>(i), kTol));
        RM_EXPECT(nearlyEqual(p.y, 0.25 * static_cast<double>(j), kTol));
        RM_EXPECT(nearlyEqual(p.z, -1.5 * static_cast<double>(k), kTol));
      }
    }
  }
  return 0;
}

int testPeriodicAccessWrapAround() {
  constexpr int32_t ni = 4, nj = 3, nk = 6;
  revmesh::block::Block blk(ni, nj, nk, false, false, true);
  RM_EXPECT(blk.cellCount() == 3 * 2 * 6); // periodic K closes: nk cells
  // distinct node ids: wrap(-1) == nk-1, wrap(nk) == 0
  const revmesh::block::IndexGrid& g = blk.grid();
  RM_EXPECT(g.flat(0, 0, -1) == g.flat(0, 0, nk - 1));
  RM_EXPECT(g.flat(0, 0, nk) == g.flat(0, 0, 0));
  RM_EXPECT(g.flat(1, 2, -7) == g.flat(1, 2, nk - 1)); // double wrap
  // non-periodic dims clamp instead of wrap
  RM_EXPECT(g.flat(-1, 0, 0) == g.flat(0, 0, 0));
  RM_EXPECT(g.flat(0, 99, 0) == g.flat(0, nj - 1, 0));
  return 0;
}

int testFlatOrderingMatchesDecl() {
  // declared flat ordering: idx(i,j,k) = i*nj*nk + j*nk + k
  constexpr int32_t ni = 3, nj = 4, nk = 5;
  revmesh::block::Block blk(ni, nj, nk, false, false, false);
  blk.setNode(1, 2, 3, 7.0, 8.0, 9.0); // [m] sentinel coordinates
  // expected flat id: 1*4*5 + 2*5 + 3 = 33
  const revmesh::block::IndexGrid& g = blk.grid();
  RM_EXPECT(g.flat(1, 2, 3) == 33);
  const revmesh::block::NodePoint p = blk.node(1, 2, 3);
  // sentinel comparison goes through nearlyEqual too: raw == is banned
  // on scalars (§4.6.3.1), even where exactness is obvious
  constexpr double kTol = 1e-12; // [m] abs_tol, geometry-construction tier
  RM_EXPECT(nearlyEqual(p.x, 7.0, kTol));
  RM_EXPECT(nearlyEqual(p.y, 8.0, kTol));
  RM_EXPECT(nearlyEqual(p.z, 9.0, kTol));
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(testBlockIndexRoundTrip5x5x5() == 0);
  RM_EXPECT(testPeriodicAccessWrapAround() == 0);
  RM_EXPECT(testFlatOrderingMatchesDecl() == 0);
  std::printf("test_block: all assertions passed\n");
  return 0;
}
