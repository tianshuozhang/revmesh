// TP-9 golden tests (M2 exit): fixed-input -> quantized text hash of the
// block2d layout, the swept Block coordinates, and the QualityReport key
// metrics (DEVELOPMENT.md §4.6.9: fixed decimal quantization + FNV-1a 64
// over TEXT — never raw byte dumps; baselines generated on NCS aarch64).
//
// Fixed small tier: nTheta=16, nRadial=8, nAxial=8 (recorded; SweepStage
// derives the axial node count from the block2d station table, not nAxial).
//
// Hash protocol (frozen with this file):
//   1. every scalar v is quantized to q = llround(v * 1e6)  (6 decimals);
//   2. q is rendered with snprintf("%lld") and fed to FNV-1a 64 in a fixed
//      field order, each field followed by ';' (unambiguous delimiting);
//   3. node coordinates are fed per node in Block flat order (i outer, k
//      fastest — the frozen Block storage contract, API_CONTRACTS §3.2):
//      x, then y, then z of node n, then ';', for n = 0..nodeCount-1.
//
// Baseline generation: run `test_golden --print-hashes` on NCS, paste the
// values into kExpected* below. See tests/golden/README.md.
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <vector>

#include "core/orchestration/pipeline.hpp"
#include "core/orchestration/quality_stage.hpp"
#include "core/orchestration/sweep_stage.hpp"
#include "core/profile/segment.hpp"
#include "core/quality/report.hpp"
#include "core/stages/block2d.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

/// Hard-stop expectation used inside runGolden (a hash run cannot
/// meaningfully "return" a failure — the process must stop loudly).
#define RM_EXPECT_STRICT(cond)                                                                  \
  do {                                                                                          \
    if (!(cond)) {                                                                              \
      std::printf("FATAL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      std::exit(1);                                                                             \
    }                                                                                           \
  } while (0)

namespace {

using revmesh::orchestration::Config;
using revmesh::orchestration::Pipeline;
using revmesh::orchestration::QualityStage;
using revmesh::orchestration::SweepStage;
using revmesh::profile::ArcSegment;
using revmesh::profile::LineSegment;
using revmesh::profile::PointRZ;

// ---------------------------------------------------------------------------
// FNV-1a 64 over quantized text (§4.6.9: fixed-point text hash).
// ---------------------------------------------------------------------------

constexpr std::uint64_t kFnvOffsetBasis = 14695981039346656037ULL; // dimensionless
constexpr std::uint64_t kFnvPrime = 1099511628211ULL;              // dimensionless

/// Feed a NUL-terminated text fragment into the running hash.
void fnvUpdate(std::uint64_t& h, const char* s) {
  for (const char* p = s; *p != '\0'; ++p) {
    h ^= static_cast<std::uint64_t>(static_cast<unsigned char>(*p));
    h *= kFnvPrime;
  }
}

/// Feed one quantized integer (already rendered as text).
void fnvUpdateInt(std::uint64_t& h, long long v) {
  char buf[32];
  std::snprintf(buf, sizeof(buf), "%lld", v);
  fnvUpdate(h, buf);
  fnvUpdate(h, ";");
}

/// Quantize a scalar to 6 decimals (round-half-away-from-zero) — the §4.6.9
/// fixed-decimal stabilization step. int64 has no negative zero, so -0.0
/// inputs normalize to "0" text.
/// \param v value [any unit]
/// \returns llround(v * 1e6) as int64 [quantized unit]
long long quantize6(double v) {
  return static_cast<long long>(std::llround(v * 1.0e6)); // dimensionless
}

/// Hash one scalar (quantize + text feed).
void hashScalar(std::uint64_t& h, double v) { fnvUpdateInt(h, quantize6(v)); }

// ---------------------------------------------------------------------------
// Fixed golden Config (F1/F2/F5 profile families, small tier).
// ---------------------------------------------------------------------------

/// Fixed-profile Config (family 1 = cylinder, 2 = cone+cylinder,
/// 5 = rounded tail — same constructions as tests/test_sweep.cpp).
/// \param family 1/2/5
Config makeGoldenConfig(int family) {
  Config cfg;
  cfg.geometry.profile.enabled = true;
  if (family == 1) {
    cfg.geometry.profile.lines.push_back(
        LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 5.0}));
  } else if (family == 2) {
    cfg.geometry.profile.lines.push_back(
        LineSegment(PointRZ{0.6, 0.0}, PointRZ{1.0, 1.0}));
    cfg.geometry.profile.lines.push_back(
        LineSegment(PointRZ{1.0, 1.0}, PointRZ{1.0, 5.0}));
  } else {
    cfg.geometry.profile.lines.push_back(
        LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 4.8}));
    cfg.geometry.profile.arcs.push_back(
        ArcSegment(PointRZ{0.8, 4.8}, 0.2, 0.0, 3.14159265358979323846 / 2.0));
  }
  cfg.geometry.rOut = 20.0;                 // [m] far field
  cfg.geometry.profile.h1 = 0.019;           // [m] first layer
  cfg.geometry.profile.hTarget = 0.5;        // [m] station spacing
  cfg.geometry.profile.hSurface = 0.05;      // [m] surface sampling
  cfg.geometry.profile.scale = 5.0;          // [m] domain scale
  cfg.resolution.nTheta = 16;                 // dimensionless
  cfg.resolution.nRadial = 8;                 // dimensionless
  cfg.resolution.nAxial = 8;                  // dimensionless (recorded only)
  return cfg;
}

// ---------------------------------------------------------------------------
// One golden run: Config -> Pipeline(SweepStage -> QualityStage) -> hashes.
// ---------------------------------------------------------------------------

/// Hashes of one golden run (layout / block / quality).
struct GoldenHashes {
  std::uint64_t layout = 0;  // block2d rNodes + zStations
  std::uint64_t block = 0;   // swept Block x/y/z per node (flat order)
  std::uint64_t quality = 0; // QualityReport key metrics
  int64_t nodeCount = 0;     // dimensionless (printed alongside)
  int64_t cellCount = 0;     // dimensionless (printed alongside)
};

/// Run the full pipeline once on a copy of the Config and hash everything.
/// \param family 1/2/5
GoldenHashes runGolden(int family) {
  Config cfg = makeGoldenConfig(family);
  revmesh::topology::BlockSet blocks;
  Pipeline pipeline(cfg);
  auto sweep = std::make_unique<SweepStage>();
  const SweepStage* sweepPtr = sweep.get();
  auto quality = std::make_unique<QualityStage>();
  const QualityStage* qualityPtr = quality.get();
  pipeline.addStage(std::move(sweep));
  pipeline.addStage(std::move(quality));
  const revmesh::orchestration::Status st = pipeline.run(blocks);
  RM_EXPECT_STRICT(st == revmesh::orchestration::Status::kOk);

  GoldenHashes g;

  // ---- block2d layout hash: rNodes then zStations, fixed field order ----
  const revmesh::stages::Block2dResult& layout = sweepPtr->layout();
  std::uint64_t h = kFnvOffsetBasis;
  fnvUpdate(h, "rNodes:");
  for (double r : layout.rNodes) { hashScalar(h, r); } // [m]
  fnvUpdate(h, "zStations:");
  for (double z : layout.zStations) { hashScalar(h, z); } // [m]
  g.layout = h;

  // ---- block hash: x, y, z per node in Block flat order (§3.2) -----------
  const revmesh::block::Block& blk = blocks.block(0);
  const std::vector<double>& xs = blk.coordsX(); // [m] SoA
  const std::vector<double>& ys = blk.coordsY(); // [m] SoA
  const std::vector<double>& zs = blk.coordsZ(); // [m] SoA
  h = kFnvOffsetBasis;
  fnvUpdate(h, "block:");
  fnvUpdateInt(h, static_cast<long long>(blk.nodeCount()));
  const std::size_t n = static_cast<std::size_t>(blk.nodeCount());
  for (std::size_t idx = 0; idx < n; ++idx) {
    hashScalar(h, xs[idx]);
    hashScalar(h, ys[idx]);
    hashScalar(h, zs[idx]);
  }
  g.block = h;

  // ---- quality hash: key metrics, fixed field order ---------------------
  const revmesh::quality::QualityReport& q = qualityPtr->report();
  h = kFnvOffsetBasis;
  fnvUpdate(h, "quality:");
  fnvUpdateInt(h, static_cast<long long>(q.cellCount));      // dimensionless
  fnvUpdateInt(h, static_cast<long long>(q.failedCellCount)); // dimensionless
  hashScalar(h, q.jacobianMin);                    // dimensionless
  hashScalar(h, q.skewnessMax);                    // dimensionless
  hashScalar(h, q.orthogonalityMin);               // dimensionless
  hashScalar(h, q.totalVolume);                    // [m^3]
  hashScalar(h, q.firstLayerThicknessMin);         // [m]
  hashScalar(h, q.firstLayerThicknessMedian);      // [m]
  hashScalar(h, q.volumeSmoothnessMax);            // dimensionless
  g.quality = h;

  g.nodeCount = blk.nodeCount();
  g.cellCount = blk.cellCount();
  return g;
}

/// Baseline hashes generated on NCS (aarch64, gcc 10.3.1) — see
/// tests/golden/README.md for the generation command and commit.
/// Filled in by TP-9; values are 64-bit FNV-1a over quantized text.
/// Generation: ./build-test/test_golden --print-hashes (NCS, 2026-12-01,
/// repo commit 0aa0983, 1584 nodes / 1280 cells per family).
constexpr std::uint64_t kExpectedLayout[3] = {
    0x158bc130a301e650ULL, // F1
    0x158bc130a301e650ULL, // F2 (same uniform layout parameters)
    0x158bc130a301e650ULL, // F5
};
constexpr std::uint64_t kExpectedBlock[3] = {
    0x58e46899de9547efULL, // F1
    0x3bb3bc3f310f7e31ULL, // F2
    0x299c5de49da56d6fULL, // F5
};
constexpr std::uint64_t kExpectedQuality[3] = {
    0x752a64ab458ec631ULL, // F1
    0x02f198dad88c7710ULL, // F2
    0xa69a311d9c8b7e43ULL, // F5
};

/// Family label by slot (slot 0/1/2 = F1/F2/F5).
const char* kFamilyNames[3] = {"F1", "F2", "F5"};

} // namespace

int main(int argc, char** argv) {
  // Baseline generation mode: print computed hashes (run on NCS, paste into
  // the kExpected* tables above, see tests/golden/README.md).
  const bool printMode =
      argc > 1 && std::strcmp(argv[1], "--print-hashes") == 0;

  for (int slot = 0; slot < 3; ++slot) {
    const int family = slot == 0 ? 1 : (slot == 1 ? 2 : 5);
    const GoldenHashes first = runGolden(family);
    // Determinism (DoD ①): same input twice -> identical hashes.
    const GoldenHashes second = runGolden(family);
    RM_EXPECT(first.layout == second.layout);
    RM_EXPECT(first.block == second.block);
    RM_EXPECT(first.quality == second.quality);

    std::printf("%s: nodes=%lld cells=%lld layout=%016llx block=%016llx "
                "quality=%016llx\n",
                kFamilyNames[slot], static_cast<long long>(first.nodeCount),
                static_cast<long long>(first.cellCount),
                static_cast<unsigned long long>(first.layout),
                static_cast<unsigned long long>(first.block),
                static_cast<unsigned long long>(first.quality));
    if (printMode) {
      continue; // print-only mode: no expectation check
    }
    RM_EXPECT(first.layout == kExpectedLayout[slot]);
    RM_EXPECT(first.block == kExpectedBlock[slot]);
    RM_EXPECT(first.quality == kExpectedQuality[slot]);
  }
  if (!printMode) {
    std::printf("test_golden: all families matched the NCS baselines\n");
  }
  return 0;
}
