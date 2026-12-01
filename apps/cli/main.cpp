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
#include <vector>

#include "core/orchestration/cylinder_stage.hpp"
#include "core/orchestration/mesh_view.hpp"
#include "core/orchestration/pipeline.hpp"
#include "core/orchestration/quality_stage.hpp"
#include "core/orchestration/status.hpp"
#include "core/orchestration/sweep_stage.hpp"
#include "core/io/writer.hpp"
#include "core/profile/profile.hpp"
#include "core/profile/segment.hpp"
#include "core/profile/volume.hpp"

namespace {

using revmesh::orchestration::Config;
using revmesh::orchestration::CylinderStage;
using revmesh::orchestration::Pipeline;
using revmesh::orchestration::QualityStage;
using revmesh::orchestration::Status;
using revmesh::orchestration::SweepStage;
using revmesh::orchestration::statusName;
using revmesh::profile::LineSegment;
using revmesh::profile::PointRZ;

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
/// Profile input (TP-8): "profile.line=r0,z0,r1,z1" appends one line
/// segment to the inner-boundary chain (repeatable, chain order = CLI
/// order); "profile.enabled=1" switches the pipeline to the block2d->sweep
/// path (rOut becomes the far-field radius; rIn/zLen are ignored).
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
  } else if (std::strcmp(key, "profile.enabled") == 0) {
    cfg.geometry.profile.enabled = std::atoi(value) != 0; // dimensionless
  } else if (std::strcmp(key, "profile.h1") == 0) {
    cfg.geometry.profile.h1 = std::atof(value); // [m]
  } else if (std::strcmp(key, "profile.hTarget") == 0) {
    cfg.geometry.profile.hTarget = std::atof(value); // [m]
  } else if (std::strcmp(key, "profile.hSurface") == 0) {
    cfg.geometry.profile.hSurface = std::atof(value); // [m]
  } else if (std::strcmp(key, "profile.line") == 0) {
    // "r0,z0,r1,z1": one line segment of the inner boundary chain.
    double v[4] = {0.0, 0.0, 0.0, 0.0}; // [m] r0, z0, r1, z1
    if (std::sscanf(value, "%lf,%lf,%lf,%lf", &v[0], &v[1], &v[2], &v[3]) != 4) {
      return false; // malformed segment (explicit, no silent ignore)
    }
    cfg.geometry.profile.lines.push_back(
        LineSegment(PointRZ{v[0], v[1]}, PointRZ{v[2], v[3]}));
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
      std::printf("usage: %s [--out msh|vtu] [section.field=value ...]\n"
                  "  profile path: profile.enabled=1 profile.line=r0,z0,r1,z1"
                  " (repeatable)\n"
                  "               profile.h1=... profile.hTarget=..."
                  " profile.hSurface=...\n",
                  argv[0]);
      return 2;
    }
  }

  const char* badField = nullptr;
  if (cfg.validate(&badField) != Status::kOk) {
    std::printf("error: invalid config: %s\n", badField);
    return 2;
  }

  std::printf("revmesh CLI (TP-4/TP-8): O-grid pipeline (%s path)\n",
              cfg.geometry.profile.enabled ? "profile block2d->sweep"
                                           : "cylinder");
  if (cfg.geometry.profile.enabled) {
    std::printf("config: profile lines=%zu arcs=%zu rOut=%.3f h1=%.5f "
                "hTarget=%.3f hSurface=%.4f nTheta=%d nRadial=%d\n",
                cfg.geometry.profile.lines.size(),
                cfg.geometry.profile.arcs.size(), cfg.geometry.rOut,
                cfg.geometry.profile.h1, cfg.geometry.profile.hTarget,
                cfg.geometry.profile.hSurface, cfg.resolution.nTheta,
                cfg.resolution.nRadial);
  } else {
    std::printf(
        "config: rIn=%.3f rOut=%.3f zLen=%.3f nTheta=%d nRadial=%d nAxial=%d\n",
        cfg.geometry.rIn, cfg.geometry.rOut, cfg.geometry.zLen,
        cfg.resolution.nTheta, cfg.resolution.nRadial, cfg.resolution.nAxial);
  }

  revmesh::topology::BlockSet blocks;
  Pipeline pipeline(cfg);
  // TP-8: profile path uses SweepStage (block2d -> sweep); the cylinder
  // path keeps the M1 CylinderStage (compatibility, tests unchanged).
  std::unique_ptr<revmesh::orchestration::PipelineStage> generation;
  if (cfg.geometry.profile.enabled) {
    generation = std::make_unique<SweepStage>();
  } else {
    generation = std::make_unique<CylinderStage>();
  }
  auto quality = std::make_unique<QualityStage>();
  QualityStage* qualityPtr = quality.get(); // observer for report access
  pipeline.addStage(std::move(generation));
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

  // Analytic cross-check volume: cylinder path = annulus closed form;
  // profile path = analytic volume of the profile-of-revolution (S1.3,
  // the smooth-geometry reference — the mesh volume differs from it by the
  // O(h^2) chord/polyline discretization, so this is a sanity scale, not
  // a 1e-6 assertion; see tests/test_sweep.cpp for the tight check).
  double analyticVolume = 0.0; // [m^3]
  if (cfg.geometry.profile.enabled) {
    const revmesh::profile::Profile prof(
        cfg.geometry.profile.lines, cfg.geometry.profile.arcs,
        cfg.geometry.profile.scale > 0.0 ? cfg.geometry.profile.scale
                                         : cfg.geometry.rOut);
    analyticVolume = revmesh::profile::profile_volume(prof); // [m^3]
  } else {
    analyticVolume = 3.14159265358979323846 *
        (cfg.geometry.rOut * cfg.geometry.rOut -
         cfg.geometry.rIn * cfg.geometry.rIn) * cfg.geometry.zLen; // [m^3]
  }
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
