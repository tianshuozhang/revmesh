// TP-13 / M3-exit strong-scaling benchmark — 10^7-cell F1 sweep + smooth
// kernel (DEVELOPMENT §8 M3 exit: "扫掠+光滑内核基准 10⁷ <60s", NOT
// end-to-end — the outer-domain 10^7 criterion is M4's).
//
// Caliber: F1 cylinder (r=1, z in [0,5]) sized for ~10^7 interior cells.
// Fixed 50-iteration smoothing budget (throughput measurement — the
// convergence budget of a 0.94-contraction mesh is ~470 iterations; 50 is
// the standard comparison window, identical arithmetic work at every
// thread count, no convergence-based early exit).
//
// --------------------------- MEMORY BUDGET (10^7) ------------------------
// Default caliber ni=460 / nj=64 / nTheta=340:
//   nodes   = ni * (nj+1) * nTheta            = 460*65*340  = 10,166,000
//   cells   = (ni-1) * nj * nTheta            = 459*64*340  =  9,989,760 ≈ 10^7
//   Block coords (SoA 3 x double)             = 3  * 8B * nodes  =  244 MB
//   Metric coefficient arrays (6 x double/node)= 6  * 8B * nodes =  488 MB
//   Color lists (int64 flat id per node)      = 8B * nodes        =   81 MB
//   std::vector growth/fragmentation overhead  ~ 2x worst case    < 1.7 GB
//   TOTAL peak ~ 1.7 GB per 10^7-cell block — NCS has 502 GB RAM; the
//   bench keeps at most ONE block alive at a time (fresh sweep per arm,
//   previous block destroyed before the next is built), so headroom is
//   ample even at 128 threads.
// --------------------------------------------------------------------------
//
// Usage: scaling_smooth <ni> <nj> <nTheta> <iters> <reps> <t1> <t2> ...
//   e.g. ./build-release/scaling_smooth 460 64 340 50 3 1 8 16 32 64 128
// Each thread count is run <reps> times; the MEDIAN sweep / smooth / total
// wall time is reported, plus speedup and parallel efficiency vs the
// FIRST thread count in the list (use 1 as the first entry for the
// DoD efficiency definition eff = T1 / (N * T_N)).
//
// Binding: run under numactl --physcpubind=... and/or
// OMP_PROC_BIND=close OMP_PLACES=cores — the environment is echoed into
// the output header so the data file is self-describing.
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <vector>

#ifndef _OPENMP
#error "bench/scaling_smooth requires an OpenMP-enabled build (-fopenmp)"
#endif
#include <omp.h>

#include "core/stages/smooth.hpp"
#include "core/stages/smooth_omp.hpp"
#include "core/stages/sweep.hpp"

namespace {

double medianOf(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

std::string readFileOr(const char* path) {
  std::ifstream f(path);
  if (!f) {
    return "<unavailable>";
  }
  return std::string((std::istreambuf_iterator<char>(f)),
                    std::istreambuf_iterator<char>());
}

struct ArmResult {
  double sweepMed;  // [s]
  double smoothMed; // [s]
  double totalMed;  // [s] sweep + iters*smooth (== sweep+smooth here)
};

} // namespace

int main(int argc, char** argv) {
  if (argc < 7) {
    std::fprintf(stderr,
                 "usage: %s <ni> <nj> <nTheta> <iters> <reps> <t1> <t2>...\n",
                 argv[0]);
    return 2;
  }
  const std::size_t ni = static_cast<std::size_t>(std::atoi(argv[1]));
  const std::size_t nj = static_cast<std::size_t>(std::atoi(argv[2]));
  const std::size_t nTheta = static_cast<std::size_t>(std::atoi(argv[3]));
  const int iters = std::atoi(argv[4]);
  const int reps = std::atoi(argv[5]);
  std::vector<int> threads;
  for (int a = 6; a < argc; ++a) {
    threads.push_back(std::atoi(argv[a]));
  }

  // Radial distribution: r in [1, 20] over nj intervals (F1 track defaults).
  std::vector<double> rNodes;
  for (std::size_t j = 0; j <= nj; ++j) {
    rNodes.push_back(1.0 + 19.0 * static_cast<double>(j) /
                              static_cast<double>(nj)); // [m]
  }
  // Axial stations: z in [0, 5], ni stations -> ni-1 intervals.
  std::vector<double> zStations;
  for (std::size_t i = 0; i < ni; ++i) {
    zStations.push_back(5.0 * static_cast<double>(i) /
                        static_cast<double>(ni - 1)); // [m]
  }

  const std::size_t cells = (ni - 1) * nj * nTheta;
  const std::size_t nodes = ni * (nj + 1) * nTheta;

  // ---- Header (self-describing data) ------------------------------------
  std::printf("# scaling_smooth (TP-13 / M3 exit) — F1 caliber\n");
  std::printf("# ni=%zu nj=%zu nTheta=%zu cells=%zu nodes=%zu\n", ni, nj,
              nTheta, cells, nodes);
  std::printf("# iters=%d reps=%d (median of reps reported)\n", iters, reps);
  std::printf("# OMP_PROC_BIND=%s OMP_PLACES=%s OMP_NUM_THREADS(env)=%s\n",
              getenv("OMP_PROC_BIND") ? getenv("OMP_PROC_BIND") : "<unset>",
              getenv("OMP_PLACES") ? getenv("OMP_PLACES") : "<unset>",
              getenv("OMP_NUM_THREADS") ? getenv("OMP_NUM_THREADS") : "<unset>");
  std::printf("# loadavg: %s", readFileOr("/proc/loadavg").c_str());
  std::printf("# max_threads(runtime)=%d\n", omp_get_max_threads());
  std::printf("#\n");
  std::printf("# threads sweep_med_s smooth_med_s total_med_s speedup "
              "efficiency\n");

  double t1Total = 0.0;
  const int t1Threads = threads.front();
  std::vector<ArmResult> arms;
  for (int nt : threads) {
    std::vector<double> sweepT, smoothT;
    sweepT.reserve(static_cast<std::size_t>(reps));
    smoothT.reserve(static_cast<std::size_t>(reps));
    for (int rep = 0; rep < reps; ++rep) {
      // Fresh Block per repetition (smoothing mutates coordinates in place).
      revmesh::profile::Profile prof(
          std::vector<revmesh::profile::LineSegment>{
              revmesh::profile::LineSegment(revmesh::profile::PointRZ{1.0, 0.0},
                                            revmesh::profile::PointRZ{1.0, 5.0})},
          {}, 5.0);
      revmesh::stages::SweepInput sw(std::move(prof));
      sw.rNodes = rNodes;
      sw.zStations = zStations;
      sw.rFar = 20.0;
      sw.nTheta = static_cast<int32_t>(nTheta);
      sw.hSurface = 0.05;

      const auto tSweep0 = std::chrono::steady_clock::now();
      revmesh::stages::SweepResult swept = sweepBlock(sw);
      const auto tSweep1 = std::chrono::steady_clock::now();
      if (swept.status != revmesh::stages::SweepResult::Status::kOk) {
        std::printf("scaling_smooth: sweep FAILED at threads=%d\n", nt);
        return 1;
      }

      revmesh::stages::SmoothInput in(swept.block);
      in.maxIter = iters;
      in.convergeTol = 1e-8; // effectively never hit within 50 iters
      in.nColors = 8;        // S7 default
      omp_set_num_threads(nt);
      const auto t0 = std::chrono::steady_clock::now();
      const revmesh::stages::SmoothResult res = smoothBlockOmp(in);
      const auto t1 = std::chrono::steady_clock::now();
      if (res.status != revmesh::stages::SmoothResult::Status::kOk) {
        std::printf("scaling_smooth: smooth FAILED at threads=%d\n", nt);
        return 1;
      }
      sweepT.push_back(std::chrono::duration<double>(tSweep1 - tSweep0).count());
      smoothT.push_back(std::chrono::duration<double>(t1 - t0).count());
    }
    const ArmResult arm{medianOf(sweepT), medianOf(smoothT),
                        medianOf(sweepT) + medianOf(smoothT)};
    if (nt == t1Threads) {
      t1Total = arm.totalMed;
    }
    arms.push_back(arm);
    // Row printed after the loop so speedup uses the first row's total.
  }

  for (std::size_t q = 0; q < threads.size(); ++q) {
    const double total = arms[q].totalMed;
    const double speedup = t1Total / total;
    const double eff = speedup / static_cast<double>(threads[q]);
    std::printf("%d %.3f %.3f %.3f %.2f %.3f\n", threads[q], arms[q].sweepMed,
                arms[q].smoothMed, total, speedup, eff);
  }
  std::printf("# loadavg (end): %s", readFileOr("/proc/loadavg").c_str());
  return 0;
}
