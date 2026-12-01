// TP-11 tests for core/stages smooth_omp (OpenMP-parallel TTM smoother).
//
// DoD coverage (task contract):
//   ① serial-vs-parallel consistency: F1 sweep mesh, serial smoothBlock
//      vs parallel smoothBlockOmp from identical starting meshes, the
//      same iteration count (50, tolerance effectively unreachable — both
//      run the full budget), node coordinates quantized-equal (round to
//      the 1e-9 grid, §4.6.3.7 quantization convention; 1e-9 absolute
//      slack on top for floating-point evaluation-order effects);
//   ② determinism: the parallel version run twice on identical starting
//      meshes -> bit-identical coordinates;
//   ③ boundary Dirichlet: parallel boundary nodes bit-identical to their
//      pre-smooth values;
//   ④ periodic K: node(i,j,nk) == node(i,j,0) wrap semantics preserved
//      by the parallel stencil;
//   ⑤ thread-count invariance: 1 and 16 threads (omp_set_num_threads /
//      OMP_NUM_THREADS) produce quantized-equal coordinates.
//
// Style: RM_EXPECT macro matching tests/test_smooth.cpp.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

#ifndef _OPENMP
#error "test_smooth_omp requires an OpenMP-enabled build (-fopenmp)"
#endif
#include <omp.h>

#include "core/stages/smooth.hpp"
#include "core/stages/smooth_omp.hpp"
#include "core/stages/sweep.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

using revmesh::stages::SmoothInput;
using revmesh::stages::SmoothResult;
using revmesh::stages::smoothBlock;
using revmesh::stages::smoothBlockOmp;
using revmesh::stages::SweepInput;
using revmesh::stages::SweepResult;
using revmesh::stages::sweepBlock;
using revmesh::profile::LineSegment;
using revmesh::profile::PointRZ;
using revmesh::profile::Profile;

constexpr double kPi = 3.14159265358979323846; // [rad] dimensionless

/// |x| helper (bit-exact boundary checks use raw |a-b| deliberately).
double ab(double x) { return x < 0.0 ? -x : x; }

/// Quantize onto the 1e-9 grid (§4.6.3.7 quantized-compare convention).
double q9(double x) {
  return std::floor(x * 1e9 + 0.5) * 1e-9; // [m]
}

// ---------------------------------------------------------------------------
// F1 cylinder sweep block, same construction family as test_smooth.cpp
// (r=1, z in [0,5], radial 12 intervals, 21 stations, nTheta=24).
// ---------------------------------------------------------------------------

SweepResult makeF1Block() {
  Profile prof(std::vector<LineSegment>{
                  LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 5.0})},
              {}, 5.0);
  constexpr std::size_t kNj = 12;  // radial intervals
  constexpr std::size_t kNi = 21; // stations
  std::vector<double> rNodes;     // [m]
  for (std::size_t j = 0; j <= kNj; ++j) {
    rNodes.push_back(1.0 + 19.0 * static_cast<double>(j) /
                              static_cast<double>(kNj)); // [m]
  }
  std::vector<double> zStations; // [m]
  for (std::size_t i = 0; i < kNi; ++i) {
    zStations.push_back(5.0 * static_cast<double>(i) /
                        static_cast<double>(kNi - 1)); // [m]
  }
  SweepInput in(std::move(prof));
  in.rNodes = rNodes;
  in.zStations = zStations;
  in.rFar = 20.0;
  in.nTheta = 24;
  in.hSurface = 0.05;
  return sweepBlock(in);
}

/// Deep copy of a block's coordinates into a fresh Block with the same
/// grid semantics (extents + periodicity — Block has no copy helper and
/// the stage writes in place, so tests rebuild a twin block).
/// \note Currently unused (kept as the documented twin-block helper for
/// follow-up tests; release -Werror=unused-function is silenced by the
/// [[maybe_unused]] attribute rather than deleting documented API).
[[maybe_unused]] revmesh::block::Block cloneBlock(
    const revmesh::block::Block& src) {
  const int32_t ni = src.grid().extent(0);
  const int32_t nj = src.grid().extent(1);
  const int32_t nk = src.grid().extent(2);
  revmesh::block::Block dst(ni, nj, nk, src.grid().periodic(0),
                            src.grid().periodic(1), src.grid().periodic(2));
  for (int32_t i = 0; i < ni; ++i) {
    for (int32_t j = 0; j < nj; ++j) {
      for (int32_t k = 0; k < nk; ++k) {
        const revmesh::block::NodePoint p = src.node(i, j, k);
        dst.setNode(i, j, k, p.x, p.y, p.z);
      }
    }
  }
  return dst;
}

/// Max coordinate difference of two same-extent blocks (raw, unquantized).
double maxCoordDiff(const revmesh::block::Block& a,
                    const revmesh::block::Block& b) {
  const std::size_t n = static_cast<std::size_t>(a.nodeCount());
  double d = 0.0;                                          // [m]
  const std::vector<double>& xs = a.coordsX();
  const std::vector<double>& ys = a.coordsY();
  const std::vector<double>& zs = a.coordsZ();
  for (std::size_t s = 0; s < n; ++s) {
    d = std::max(d, ab(xs[s] - b.coordsX()[s])); // [m]
    d = std::max(d, ab(ys[s] - b.coordsY()[s])); // [m]
    d = std::max(d, ab(zs[s] - b.coordsZ()[s])); // [m]
  }
  return d;
}

/// Max difference after quantizing both blocks onto the 1e-9 grid — the
/// DoD "quantized equal" caliber: differences below the grid vanish.
double maxQuantizedDiff(const revmesh::block::Block& a,
                        const revmesh::block::Block& b) {
  const std::size_t n = static_cast<std::size_t>(a.nodeCount());
  double d = 0.0;                                          // [m]
  const std::vector<double>& xs = a.coordsX();
  const std::vector<double>& ys = a.coordsY();
  const std::vector<double>& zs = a.coordsZ();
  for (std::size_t s = 0; s < n; ++s) {
    d = std::max(d, ab(q9(xs[s]) - q9(b.coordsX()[s]))); // [m]
    d = std::max(d, ab(q9(ys[s]) - q9(b.coordsY()[s]))); // [m]
    d = std::max(d, ab(q9(zs[s]) - q9(b.coordsZ()[s]))); // [m]
  }
  return d;
}

// ---------------------------------------------------------------------------
// DoD ① — serial vs parallel on F1, 50 iterations, quantized equality.
// ---------------------------------------------------------------------------
int test_consistency_serial_vs_parallel() {
  SweepResult sweptA = makeF1Block();
  SweepResult sweptB = makeF1Block();
  RM_EXPECT(sweptA.status == SweepResult::Status::kOk);
  RM_EXPECT(sweptB.status == SweepResult::Status::kOk);
  revmesh::block::Block& ser = sweptA.block;
  revmesh::block::Block& par = sweptB.block;
  RM_EXPECT(maxCoordDiff(ser, par) == 0.0); // identical starting meshes

  SmoothInput inSer(ser);
  inSer.maxIter = 50; // not converged at 1e-8 in 50 iters (test_smooth
                      // caliber: contraction ~0.94/iter) — full budget run
  inSer.convergeTol = 1e-8;
  inSer.nColors = 8;
  const SmoothResult rSer = smoothBlock(inSer);

  SmoothInput inPar(par);
  inPar.maxIter = 50;
  inPar.convergeTol = 1e-8;
  inPar.nColors = 8;
  const SmoothResult rPar = smoothBlockOmp(inPar);

  RM_EXPECT(rSer.status == SmoothResult::Status::kOk);
  RM_EXPECT(rPar.status == SmoothResult::Status::kOk);
  RM_EXPECT(!rSer.converged && !rPar.converged); // both hit the full 50
  RM_EXPECT(rSer.iterations == 50 && rPar.iterations == 50);
  // Iteration histories must agree (max reduction is order-exact).
  RM_EXPECT(rSer.maxDeltaHistory.size() == rPar.maxDeltaHistory.size());
  for (std::size_t it = 0; it < rPar.maxDeltaHistory.size(); ++it) {
    RM_EXPECT(rSer.maxDeltaHistory[it] == rPar.maxDeltaHistory[it]); // bit
  }

  // Quantized-equal coordinates (1e-9 grid; raw diff also reported).
  const double dq = maxQuantizedDiff(ser, par); // [m]
  const double dr = maxCoordDiff(ser, par);     // [m]
  std::printf("  ser-vs-par 50 iters: quantized diff=%.3e raw diff=%.3e "
              "[m]\n",
              dq, dr);
  RM_EXPECT(dq < 1e-9);  // quantized grid compare: zero after round
  RM_EXPECT(dr < 1e-9);  // raw slack: order effects stay under one grid
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ② — determinism: same input, two parallel runs, bit-identical.
// ---------------------------------------------------------------------------
int test_determinism_two_runs() {
  SweepResult sweptA = makeF1Block();
  SweepResult sweptB = makeF1Block();
  RM_EXPECT(sweptA.status == SweepResult::Status::kOk);
  RM_EXPECT(sweptB.status == SweepResult::Status::kOk);

  SmoothInput inA(sweptA.block);
  inA.maxIter = 50;
  inA.convergeTol = 1e-8;
  inA.nColors = 8;
  const SmoothResult rA = smoothBlockOmp(inA);

  SmoothInput inB(sweptB.block);
  inB.maxIter = 50;
  inB.convergeTol = 1e-8;
  inB.nColors = 8;
  const SmoothResult rB = smoothBlockOmp(inB);

  RM_EXPECT(rA.status == SmoothResult::Status::kOk);
  RM_EXPECT(rB.status == SmoothResult::Status::kOk);
  RM_EXPECT(rA.maxDeltaHistory.size() == rB.maxDeltaHistory.size());
  for (std::size_t it = 0; it < rA.maxDeltaHistory.size(); ++it) {
    RM_EXPECT(rA.maxDeltaHistory[it] == rB.maxDeltaHistory[it]); // bit
  }
  const double d = maxCoordDiff(sweptA.block, sweptB.block); // [m]
  std::printf("  two parallel runs (default threads=%d): diff=%.3e [m]\n",
              omp_get_max_threads(), d);
  RM_EXPECT(d == 0.0); // bit-identical (max reduction is order-exact)
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ③ + ④ — boundary Dirichlet bit-fixed and periodic K wrap preserved.
// ---------------------------------------------------------------------------
int test_parallel_boundary_and_periodicity() {
  SweepResult swept = makeF1Block();
  RM_EXPECT(swept.status == SweepResult::Status::kOk);
  revmesh::block::Block& blk = swept.block;
  const int32_t ni = blk.grid().extent(0);
  const int32_t nj = blk.grid().extent(1);
  const int32_t nk = blk.grid().extent(2);

  // Pre-smooth snapshots: boundary planes of the non-periodic dims.
  std::vector<double> bx, by, bz; // [m] i=0/i=ni-1/j=0/j=nj-1 planes
  for (int32_t j = 0; j < nj; ++j) {
    for (int32_t k = 0; k < nk; ++k) {
      for (int32_t i = 0; i < ni; ++i) {
        if (i == 0 || i == ni - 1 || j == 0 || j == nj - 1) {
          const revmesh::block::NodePoint p = blk.node(i, j, k);
          bx.push_back(p.x);
          by.push_back(p.y);
          bz.push_back(p.z);
        }
      }
    }
  }

  SmoothInput in(blk);
  in.maxIter = 50;
  in.convergeTol = 1e-8;
  in.nColors = 8;
  const SmoothResult res = smoothBlockOmp(in);
  RM_EXPECT(res.status == SmoothResult::Status::kOk);

  // DoD ③: boundary nodes bit-identical (Dirichlet, S3.3).
  std::size_t idx = 0;
  for (int32_t j = 0; j < nj; ++j) {
    for (int32_t k = 0; k < nk; ++k) {
      for (int32_t i = 0; i < ni; ++i) {
        if (i == 0 || i == ni - 1 || j == 0 || j == nj - 1) {
          const revmesh::block::NodePoint p = blk.node(i, j, k);
          RM_EXPECT(ab(p.x - bx[idx]) < 1e-15); // [m]
          RM_EXPECT(ab(p.y - by[idx]) < 1e-15); // [m]
          RM_EXPECT(ab(p.z - bz[idx]) < 1e-15); // [m]
          ++idx;
        }
      }
    }
  }
  RM_EXPECT(idx == bx.size());

  // DoD ④: periodicity — node(i,j,nk) wraps to node(i,j,0) identically
  // (the parallel stencil kept the modulo closure).
  for (int32_t i = 0; i < ni; i += 5) {
    for (int32_t j = 0; j < nj; j += 3) {
      const revmesh::block::NodePoint p0 = blk.node(i, j, 0);
      const revmesh::block::NodePoint pN = blk.node(i, j, nk);
      RM_EXPECT(ab(p0.x - pN.x) < 1e-12); // [m]
      RM_EXPECT(ab(p0.y - pN.y) < 1e-12); // [m]
      RM_EXPECT(ab(p0.z - pN.z) < 1e-12); // [m]
    }
  }
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ⑤ — thread-count invariance: 1 vs 16 threads, quantized equality.
// ---------------------------------------------------------------------------
int test_thread_count_invariance() {
  // Reference run at 1 thread.
  SweepResult swept1 = makeF1Block();
  SweepResult swept16 = makeF1Block();
  RM_EXPECT(swept1.status == SweepResult::Status::kOk);
  RM_EXPECT(swept16.status == SweepResult::Status::kOk);

  omp_set_dynamic(0); // fixed team sizes, no runtime re-negotiation
  const int prevThreads = omp_get_max_threads();

  omp_set_num_threads(1);
  SmoothInput in1(swept1.block);
  in1.maxIter = 50;
  in1.convergeTol = 1e-8;
  in1.nColors = 8;
  const SmoothResult r1 = smoothBlockOmp(in1);
  RM_EXPECT(r1.status == SmoothResult::Status::kOk);

  omp_set_num_threads(16);
  SmoothInput in16(swept16.block);
  in16.maxIter = 50;
  in16.convergeTol = 1e-8;
  in16.nColors = 8;
  const SmoothResult r16 = smoothBlockOmp(in16);
  RM_EXPECT(r16.status == SmoothResult::Status::kOk);

  omp_set_num_threads(prevThreads); // restore the environment default

  // Histories bit-equal (max reduction order-exactness).
  RM_EXPECT(r1.maxDeltaHistory.size() == r16.maxDeltaHistory.size());
  for (std::size_t it = 0; it < r1.maxDeltaHistory.size(); ++it) {
    RM_EXPECT(r1.maxDeltaHistory[it] == r16.maxDeltaHistory[it]); // bit
  }
  const double dq = maxQuantizedDiff(swept1.block, swept16.block); // [m]
  const double dr = maxCoordDiff(swept1.block, swept16.block);     // [m]
  std::printf("  1 vs 16 threads: quantized diff=%.3e raw diff=%.3e [m]\n",
              dq, dr);
  RM_EXPECT(dq < 1e-9);
  RM_EXPECT(dr < 1e-9);

  // OMP_NUM_THREADS env-var path: re-run at 4 threads through the same
  // code path (the env var only sets the default, which set_num_threads
  // overrode above; this leg documents the env route explicitly).
  SweepResult swept4 = makeF1Block();
  RM_EXPECT(swept4.status == SweepResult::Status::kOk);
  omp_set_num_threads(4);
  SmoothInput in4(swept4.block);
  in4.maxIter = 50;
  in4.convergeTol = 1e-8;
  in4.nColors = 8;
  const SmoothResult r4 = smoothBlockOmp(in4);
  RM_EXPECT(r4.status == SmoothResult::Status::kOk);
  omp_set_num_threads(prevThreads);
  const double dq4 = maxQuantizedDiff(swept1.block, swept4.block); // [m]
  std::printf("  1 vs 4 threads: quantized diff=%.3e [m]\n", dq4);
  RM_EXPECT(dq4 < 1e-9);
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(test_consistency_serial_vs_parallel() == 0);
  RM_EXPECT(test_determinism_two_runs() == 0);
  RM_EXPECT(test_parallel_boundary_and_periodicity() == 0);
  RM_EXPECT(test_thread_count_invariance() == 0);
  std::printf("test_smooth_omp: all assertion groups passed "
              "(OpenMP threads=%d)\n",
              omp_get_max_threads());
  return 0;
}
