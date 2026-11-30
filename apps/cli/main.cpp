// RevMesh CLI (TP-4): runs the minimal pipeline (cylinder generation ->
// quality) with the default Config or command-line overrides, then prints
// the six-metric QualityReport and stage timings.
//
// No third-party TOML reader is pulled in (TP-4 scope): configuration
// comes from the built-in S7 defaults plus simple CLI overrides.
#include <chrono>
#include <cstdio>
#include <cstring>
#include <memory>

#include "core/orchestration/cylinder_stage.hpp"
#include "core/orchestration/mesh_view.hpp"
#include "core/orchestration/pipeline.hpp"
#include "core/orchestration/quality_stage.hpp"
#include "core/orchestration/status.hpp"
#include "core/io/writer.hpp"

namespace {

using revmesh::orchestration::Config;
using revmesh::orchestration::CylinderStage;
using revmesh::orchestration::Pipeline;
using revmesh::orchestration::QualityStage;
using revmesh::orchestration::Status;
using revmesh::orchestration::statusName;

/// Print one QualityReport (six metrics + counts) to stdout.
void printReport(const revmesh::quality::QualityReport& q,
                  double analyticVolume) {
  std::printf("QualityReport (six metrics, SPEC S5):\n");
  std::printf("  cellCount              = %d\n", q.cellCount);
  std::printf("  failedCellCount        = %d\n", q.failedCellCount);
  std::printf("  min-Jacobian           = %.9f\n", q.jacobianMin);
  std::printf("  max-skewness           = %.9f\n", q.skewnessMax);
  std::printf("  min-orthogonality      = %.9f\n", q.orthogonalityMin);
  std::printf("  totalVolume            = %.12f [m^3]\n", q.totalVolume);
  std::printf("  firstLayerThicknessMin    = %.9f [m]\n",
              q.firstLayerThicknessMin);
  std::printf("  firstLayerThicknessMedian = %.9f [m]\n",
              q.firstLayerThicknessMedian);
  std::printf("  volumeSmoothnessMax    = %.9f\n", q.volumeSmoothnessMax);
  std::printf("  allPassed              = %d\n",
              q.allPassed() ? 1 : 0);
  // Analytic annulus volume for cross-check: pi*(rOut^2 - rIn^2)*zLen [m^3]
  const double relErr = analyticVolume > 0.0
                            ? (q.totalVolume - analyticVolume) / analyticVolume
                            : 0.0;
  std::printf("  analyticVolume         = %.12f [m^3]\n", analyticVolume);
  std::printf("  volumeRelErr           = %.3e (vs analytic)\n", relErr);
}

/// Apply one "<section>.<field>=<value>" override to cfg. Returns false on
/// unknown field (explicit failure, no silent ignore).
bool applyOverride(Config& cfg, const char* kv) {
  const char* eq = std::strchr(kv, '=');
  if (eq == nullptr) {
    return false;
  }
  const std::ptrdiff_t keyLen = eq - kv;
  char key[64];
  if (keyLen <= 0 || static_cast<std::size_t>(keyLen) >= sizeof(key)) {
    return false;
  }
  std::memcpy(key, kv, static_cast<std::size_t>(keyLen));
  key[keyLen] = '\0';
  const char* value = eq + 1;

  if (std::strcmp(key, "geometry.rIn") == 0) {
    cfg.geometry.rIn = std::atof(value);       // [m]
  } else if (std::strcmp(key, "geometry.rOut") == 0) {
    cfg.geometry.rOut = std::atof(value);     // [m]
  } else if (std::strcmp(key, "geometry.zLen") == 0) {
    cfg.geometry.zLen = std::atof(value);     // [m]
  } else if (std::strcmp(key, "resolution.nTheta") == 0) {
    cfg.resolution.nTheta = std::atoi(value); // dimensionless
  } else if (std::strcmp(key, "resolution.nRadial") == 0) {
    cfg.resolution.nRadial = std::atoi(value); // dimensionless
  } else if (std::strcmp(key, "resolution.nAxial") == 0) {
    cfg.resolution.nAxial = std::atoi(value);  // dimensionless
  } else {
    return false;
  }
  return true;
}

} // namespace

int main(int argc, char** argv) {
  Config cfg; // S7 defaults (nTheta=64, nRadial=32, nAxial=16, SPEC S7)

  // Optional --out <format> (msh|vtu): write the generated mesh via the
  // L0 writer registry (TP-5). The output path comes from Config
  // (output.path + format extension).
  const char* outFormat = nullptr;
  int firstArg = 1;
  if (argc >= 3 && std::strcmp(argv[1], "--out") == 0) {
    outFormat = argv[2];
    firstArg = 3;
  }

  for (int a = firstArg; a < argc; ++a) {
    if (!applyOverride(cfg, argv[a])) {
      std::printf("error: unknown or malformed override '%s'\n", argv[a]);
      std::printf("usage: %s [--out msh|vtu] [section.field=value ...]\n",
                  argv[0]);
      return 2;
    }
  }

  const char* badField = nullptr;
  if (cfg.validate(&badField) != Status::kOk) {
    std::printf("error: invalid config: %s\n", badField);
    return 2;
  }

  std::printf("revmesh CLI (TP-4): cylinder O-grid pipeline\n");
  std::printf(
      "config: rIn=%.3f rOut=%.3f zLen=%.3f nTheta=%d nRadial=%d nAxial=%d\n",
      cfg.geometry.rIn, cfg.geometry.rOut, cfg.geometry.zLen,
      cfg.resolution.nTheta, cfg.resolution.nRadial, cfg.resolution.nAxial);

  revmesh::topology::BlockSet blocks;
  Pipeline pipeline(cfg);
  auto cylinder = std::make_unique<CylinderStage>();
  auto quality = std::make_unique<QualityStage>();
  QualityStage* qualityPtr = quality.get(); // observer for report access
  pipeline.addStage(std::move(cylinder));
  pipeline.addStage(std::move(quality));

  std::vector<revmesh::orchestration::StageMetrics> perStage;
  const auto t0 = std::chrono::steady_clock::now();
  const Status st = pipeline.run(blocks, &perStage);
  const auto t1 = std::chrono::steady_clock::now();
  const double wallMs = std::chrono::duration<double, std::milli>(t1 - t0).count(); // [ms]

  std::printf("pipeline status = %s (%d)\n", statusName(st),
              static_cast<int>(st));
  for (const revmesh::orchestration::StageMetrics& m : perStage) {
    std::printf("stage metrics: elapsed=%.3f ms cells=%lld nodes=%lld\n",
                m.elapsedMs, static_cast<long long>(m.cellCount),
                static_cast<long long>(m.nodeCount));
  }
  std::printf("pipeline wall = %.3f ms total\n", wallMs);

  if (st != Status::kOk) {
    return 1;
  }

  const double analyticVolume = 3.14159265358979323846 *
      (cfg.geometry.rOut * cfg.geometry.rOut -
       cfg.geometry.rIn * cfg.geometry.rIn) * cfg.geometry.zLen; // [m^3]
  printReport(qualityPtr->report(), analyticVolume);

  // Optional mesh output (TP-5): write the first block through the L0
  // writer registry. M1 single-block; multi-block arrives with M2 sweep.
  if (outFormat != nullptr) {
    auto writer = revmesh::io::WriterRegistry::createWriter(outFormat);
    if (writer == nullptr) {
      std::printf("error: unknown output format '%s' (msh|vtu)\n", outFormat);
      return 2;
    }
    // default zone marking: i0/j0 = wall (upstream + body), i1/j1 = farfield
    revmesh::io::ZoneConfig zones;
    const revmesh::block::Block& blk = blocks.block(0);
    const revmesh::orchestration::MeshViewData mv(blk);
    // path: Config.output.path stem + "." + format
    char pathBuf[256];
    std::snprintf(pathBuf, sizeof(pathBuf), "%s.%s", cfg.output.path,
                  outFormat);
    revmesh::io::WriterStats writeStats{};
    const auto t2 = std::chrono::steady_clock::now();
    const revmesh::io::Status wst =
        writer->write(pathBuf, mv.view(), zones, &writeStats);
    const auto t3 = std::chrono::steady_clock::now();
    const double writeMs =
        std::chrono::duration<double, std::milli>(t3 - t2).count(); // [ms]
    if (wst != revmesh::io::Status::kOk) {
      std::printf("error: write %s failed: %s\n", pathBuf,
                  revmesh::io::statusName(wst));
      return 1;
    }
    std::printf("wrote %s: nodes=%lld cells=%lld faces=%lld in %.1f ms\n",
                pathBuf, static_cast<long long>(writeStats.nodeCount),
                static_cast<long long>(writeStats.cellCount),
                static_cast<long long>(writeStats.faceCount), writeMs);
  }

  return 0;
}
