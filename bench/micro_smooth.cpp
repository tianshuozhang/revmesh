// TP-11 micro-benchmark — 10^6-cell F1 sweep + smooth, serial vs
// OpenMP-parallel TTM smoother wall-time on NCS (data recorded for the
// TP-13 / M3 performance effort; NOT a TP-11 exit criterion).
//
// Caliber: F1 cylinder (r=1, z in [0,5]) with ni/nj/nk chosen to give
// ~10^6 cells, 50 smoothing iterations (the convergence budget of a
// 0.94-contraction mesh is ~470; 50 iterations is the standard
// comparison window — identical arithmetic work in both arms).
//
// Usage: bench/micro_smooth [serial_iters] [parallel_iters] [threads]
// (defaults 50/50/32). Output: one line per arm, walltime in seconds
// from std::chrono::steady_clock + the result maxDeltaHistory tail.
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>

#ifndef _OPENMP
#error "bench/micro_smooth requires an OpenMP-enabled build (-fopenmp)"
#endif
#include <omp.h>

#include "core/stages/smooth.hpp"
#include "core/stages/smooth_omp.hpp"
#include "core/stages/sweep.hpp"

int main(int argc, char** argv) {
  const int serIters = argc > 1 ? std::atoi(argv[1]) : 50;
  const int parIters = argc > 2 ? std::atoi(argv[2]) : 50;
  const int threads = argc > 3 ? std::atoi(argv[3]) : 32;
  if (threads > 0) {
    omp_set_num_threads(threads);
  } // threads <= 0: honor the OMP_NUM_THREADS / runtime default

  using revmesh::stages::SmoothInput;
  using revmesh::stages::smoothBlock;
  using revmesh::stages::smoothBlockOmp;
  using revmesh::stages::SweepInput;
  using revmesh::stages::sweepBlock;
  using revmesh::profile::LineSegment;
  using revmesh::profile::PointRZ;
  using revmesh::profile::Profile;

  // F1 at ~10^6 cells: ni=101, nj=64, nk=160 (interior cells 100*63*159
  // = 1,001,700 ≈ 10^6). Sweep construction is identical for both arms.
  Profile prof(std::vector<LineSegment>{
                   LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 5.0})},
               {}, 5.0);
  std::vector<double> rNodes; // [m]
  constexpr std::size_t kNj = 64; // radial intervals
  for (std::size_t j = 0; j <= kNj; ++j) {
    rNodes.push_back(1.0 + 19.0 * static_cast<double>(j) /
                              static_cast<double>(kNj)); // [m]
  }
  std::vector<double> zStations; // [m]
  constexpr std::size_t kNi = 101; // stations -> 100 axial intervals
  for (std::size_t i = 0; i < kNi; ++i) {
    zStations.push_back(5.0 * static_cast<double>(i) /
                        static_cast<double>(kNi - 1)); // [m]
  }
  SweepInput sw(std::move(prof));
  sw.rNodes = rNodes;
  sw.zStations = zStations;
  sw.rFar = 20.0;
  sw.nTheta = 160; // circumferential nodes
  sw.hSurface = 0.05;

  const auto tSweep0 = std::chrono::steady_clock::now();
  revmesh::stages::SweepResult swept = sweepBlock(sw);
  const auto tSweep1 = std::chrono::steady_clock::now();
  if (swept.status != revmesh::stages::SweepResult::Status::kOk) {
    std::printf("micro_smooth: sweep FAILED\n");
    return 1;
  }
  const int64_t cells = swept.block.cellCount();
  const double tSweep =
      std::chrono::duration<double>(tSweep1 - tSweep0).count(); // [s]

  // ---- Serial arm -------------------------------------------------------
  {
    SmoothInput in(swept.block);
    in.maxIter = serIters;
    in.convergeTol = 1e-8;
    in.nColors = 8;
    const auto t0 = std::chrono::steady_clock::now();
    const revmesh::stages::SmoothResult res = smoothBlock(in);
    const auto t1 = std::chrono::steady_clock::now();
    const double t = std::chrono::duration<double>(t1 - t0).count(); // [s]
    std::printf("micro_smooth serial: cells=%lld iters=%d walltime=%.3f s "
                "finalMaxDelta=%.3e (sweep %.3f s)\n",
                static_cast<long long>(cells), res.iterations, t,
                res.finalMaxDelta, tSweep);
  }

  // ---- Parallel arm -----------------------------------------------------
  {
    // Fresh sweep (the serial arm wrote into the block in place).
    Profile prof2(std::vector<LineSegment>{
                     LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 5.0})},
                 {}, 5.0);
    SweepInput sw2(std::move(prof2));
    sw2.rNodes = rNodes;
    sw2.zStations = zStations;
    sw2.rFar = 20.0;
    sw2.nTheta = 160;
    sw2.hSurface = 0.05;
    revmesh::stages::SweepResult swept2 = sweepBlock(sw2);

    SmoothInput in(swept2.block);
    in.maxIter = parIters;
    in.convergeTol = 1e-8;
    in.nColors = 8;
    const auto t0 = std::chrono::steady_clock::now();
    const revmesh::stages::SmoothResult res = smoothBlockOmp(in);
    const auto t1 = std::chrono::steady_clock::now();
    const double t = std::chrono::duration<double>(t1 - t0).count(); // [s]
    std::printf("micro_smooth parallel(threads=%d): cells=%lld iters=%d "
                "walltime=%.3f s finalMaxDelta=%.3e\n",
                omp_get_max_threads(), static_cast<long long>(cells),
                res.iterations, t, res.finalMaxDelta);
  }
  return 0;
}
