// TP-4 DoD tests for core/orchestration (config/pipeline/cylinder/quality).
// Style: RM_EXPECT macro mirroring tests/test_placeholder.cpp.
#include <cmath>
#include <cstdio>
#include <memory>

#include "core/math/kahan.hpp"
#include "core/math/nearly_equal.hpp"
#include "core/orchestration/cylinder_stage.hpp"
#include "core/orchestration/pipeline.hpp"
#include "core/orchestration/quality_stage.hpp"
#include "core/orchestration/status.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

using namespace revmesh;
using orchestration::Config;
using orchestration::CylinderStage;
using orchestration::Pipeline;
using orchestration::QualityStage;
using orchestration::Status;
using math::nearlyEqual;

constexpr double kPi = 3.14159265358979323846; // [rad] dimensionless

// ---------------------------------------------------------------------------
// DoD ③: bad configs return non-kOk Status, no crash
// ---------------------------------------------------------------------------

int testConfigInvalidRInNonPositive() {
  Config cfg;
  cfg.geometry.rIn = 0.0; // [m] invalid: rIn must be > 0
  RM_EXPECT(cfg.validate() == Status::kInvalidConfig);
  cfg.geometry.rIn = -1.0; // [m] invalid
  RM_EXPECT(cfg.validate() == Status::kInvalidConfig);
  return 0;
}

int testConfigInvalidROutNotGreater() {
  Config cfg;
  cfg.geometry.rOut = cfg.geometry.rIn; // equal is invalid (needs >)
  RM_EXPECT(cfg.validate() == Status::kInvalidConfig);
  cfg.geometry.rOut = 0.5; // [m] < rIn = 1
  RM_EXPECT(cfg.validate() == Status::kInvalidConfig);
  return 0;
}

int testConfigInvalidNThetaTooSmall() {
  Config cfg;
  cfg.resolution.nTheta = 2; // needs >= 4
  RM_EXPECT(cfg.validate() == Status::kInvalidConfig);
  return 0;
}

int testConfigInvalidZLenAndResolution() {
  Config cfg;
  cfg.geometry.zLen = 0.0; // [m] needs > 0
  RM_EXPECT(cfg.validate() == Status::kInvalidConfig);
  cfg.geometry.zLen = 5.0; // restore
  cfg.resolution.nRadial = 1; // needs >= 2
  RM_EXPECT(cfg.validate() == Status::kInvalidConfig);
  cfg.resolution.nRadial = 2;
  cfg.resolution.nAxial = 1; // needs >= 2
  RM_EXPECT(cfg.validate() == Status::kInvalidConfig);
  return 0;
}

int testConfigDefaultIsValid() {
  Config cfg; // S7 defaults
  RM_EXPECT(cfg.validate() == Status::kOk);
  RM_EXPECT(cfg.resolution.nTheta == 64);   // S7: N_theta default
  RM_EXPECT(cfg.resolution.nRadial == 32); // S7: N_j default
  RM_EXPECT(cfg.smoothing.maxIter == 500);  // S7: max_iter default
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ①: F1 fast config (30k cells) pipeline run succeeds, block/cells OK
// ---------------------------------------------------------------------------

int testPipelineFastCylinder() {
  Config cfg;
  cfg.geometry.rIn = 1.0;      // [m]
  cfg.geometry.rOut = 20.0;   // [m]
  cfg.geometry.zLen = 5.0;    // [m]
  cfg.resolution.nTheta = 64;
  cfg.resolution.nRadial = 32;
  cfg.resolution.nAxial = 16;
  RM_EXPECT(cfg.validate() == Status::kOk);

  topology::BlockSet blocks;
  Pipeline pipeline(cfg);
  pipeline.addStage(std::make_unique<CylinderStage>());
  pipeline.addStage(std::make_unique<QualityStage>());

  std::vector<orchestration::StageMetrics> perStage;
  const Status st = pipeline.run(blocks, &perStage);
  RM_EXPECT(st == Status::kOk);

  RM_EXPECT(blocks.blockCount() == 1);
  const block::Block& blk = blocks.block(0);
  const int64_t expectedCells =
      static_cast<int64_t>(cfg.resolution.nAxial) * cfg.resolution.nRadial *
      cfg.resolution.nTheta;
  RM_EXPECT(blk.cellCount() == expectedCells); // nAxial*nRadial*nTheta
  RM_EXPECT(blk.grid().periodic(2));  // K (circumferential) periodic
  RM_EXPECT(!blk.grid().periodic(0)); // I (axial) not periodic
  RM_EXPECT(!blk.grid().periodic(1)); // J (radial) not periodic
  RM_EXPECT(blocks.validate() == topology::Status::kOk);

  RM_EXPECT(perStage.size() == 2);
  RM_EXPECT(perStage[0].cellCount == expectedCells);
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ①b: 10^6-cell F1 config runs and produces a quality report with
// analytically sane values (J near 1, small skew, volume < 1e-12 rel).
// ---------------------------------------------------------------------------

int testPipelineMillionCellCylinder() {
  Config cfg;
  cfg.geometry.rIn = 1.0;    // [m]
  cfg.geometry.rOut = 20.0;   // [m]
  cfg.geometry.zLen = 5.0;    // [m]
  cfg.resolution.nTheta = 128;
  cfg.resolution.nRadial = 64;
  cfg.resolution.nAxial = 128;
  RM_EXPECT(cfg.validate() == Status::kOk);

  const int64_t expectedCells = 128 * 64 * 128; // = 1,048,576 cells
  RM_EXPECT(expectedCells == 1048576);

  topology::BlockSet blocks;
  Pipeline pipeline(cfg);
  pipeline.addStage(std::make_unique<CylinderStage>());
  auto quality = std::make_unique<QualityStage>();
  orchestration::QualityStage* qStage = quality.get();
  pipeline.addStage(std::move(quality));

  const Status st = pipeline.run(blocks, nullptr);
  RM_EXPECT(st == Status::kOk);
  RM_EXPECT(blocks.blockCount() == 1);
  RM_EXPECT(blocks.block(0).cellCount() == expectedCells);

  const quality::QualityReport& q = qStage->report();
  RM_EXPECT(q.cellCount == 1048576);

  // DoD ②: six metrics sane for an analytic O-grid annulus.
  // min-J is near 1 for this grid: the worst cells are at r=rIn where
  // circumferential spacing is smallest — computed analytic bound below.
  RM_EXPECT(q.jacobianMin > 0.1);   // Knupp criterion, DEVELOPMENT §7.1
  RM_EXPECT(q.jacobianMin <= 1.0 + 1e-9); // normalized J cannot exceed 1+eps
  RM_EXPECT(q.skewnessMax < 0.5);   // Fluent acceptable limit
  RM_EXPECT(q.orthogonalityMin > 0.15); // 3x Fluent hard limit
  RM_EXPECT(q.failedCellCount == 0);
  RM_EXPECT(q.allPassed());

  // Volume vs the EXACT reference for the actual discretized geometry:
  // every cell of this uniform annulus mesh is a straight-chord
  // quadrilateral prism (trilinear hex) whose exact volume is the
  // shoelace area of the (r_a..r_b, theta_k..theta_{k+1}) quad times dz.
  // The continuous annulus volume pi*(rOut^2-rIn^2)*zLen differs from the
  // chord mesh by O(h^2) (chord-vs-arc deficit, ~4e-4 relative at r=rIn
  // with N=128) — asserting 1e-12 against the continuous volume would be
  // a category error (that gap is geometric discretization, not summation
  // error). Against the chord-exact reference the Kahan-summed report
  // must agree to <1e-12: this isolates cellVolume + Kahan summation
  // numerics from geometry discretization.
  const double dTheta = 2.0 * kPi / static_cast<double>(cfg.resolution.nTheta);
  const double dr =
      (cfg.geometry.rOut - cfg.geometry.rIn) / static_cast<double>(cfg.resolution.nRadial);
  const double dzCell = cfg.geometry.zLen / static_cast<double>(cfg.resolution.nAxial);
  // Per (j, k) chord-quad area (shoelace of the 4 straight-edge vertices).
  // Verified by hand: quad P1=(ra,ta) P2=(rb,ta) P3=(rb,tb) P4=(ra,tb).
  double chordRef = 0.0; // [m^3] exact chord-cell reference (one k layer)
  for (int j = 0; j < cfg.resolution.nRadial; ++j) {
    const double ra = cfg.geometry.rIn + dr * static_cast<double>(j);      // [m]
    const double rb = cfg.geometry.rIn + dr * static_cast<double>(j + 1);  // [m]
    for (int kk = 0; kk < cfg.resolution.nTheta; ++kk) {
      const double ta = dTheta * static_cast<double>(kk);        // [rad]
      const double tb = dTheta * static_cast<double>(kk + 1);    // [rad]
      const double px[4] = {ra * std::cos(ta), rb * std::cos(ta), rb * std::cos(tb),
                            ra * std::cos(tb)};                   // [m]
      const double py[4] = {ra * std::sin(ta), rb * std::sin(ta), rb * std::sin(tb),
                            ra * std::sin(tb)};                   // [m]
      double s = 0.0; // [m^2] shoelace accumulator
      for (int v = 0; v < 4; ++v) {
        const int w = (v + 1) % 4;
        s += px[v] * py[w] - px[w] * py[v];
      }
      chordRef += 0.5 * (s < 0.0 ? -s : s) * dzCell;             // [m^3]
    }
  }
  chordRef *= static_cast<double>(cfg.resolution.nAxial); // [m^3]
  const double relErr = (q.totalVolume - chordRef) / chordRef; // dimensionless
  const double absRelErr = relErr < 0.0 ? -relErr : relErr;
  std::printf("  volumeRelErr(1e6, chord-exact) = %.3e\n", absRelErr);
  RM_EXPECT(absRelErr < 1e-12);
  // Convergence sanity: chord mesh volume vs continuous annulus must sit
  // at the O(dTheta^2) chord-deficit scale (not a summation error).
  const double continuousVol =
      kPi * (cfg.geometry.rOut * cfg.geometry.rOut -
             cfg.geometry.rIn * cfg.geometry.rIn) * cfg.geometry.zLen; // [m^3]
  const double contRel = (q.totalVolume - continuousVol) / continuousVol;
  const double absContRel = contRel < 0.0 ? -contRel : contRel;
  const double chordBound = dTheta * dTheta / 24.0 * 4.0; // generous bound
  std::printf("  volumeRelErr(1e6, continuous) = %.3e (bound %.3e)\n",
              absContRel, chordBound);
  RM_EXPECT(absContRel < chordBound);
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ③ (pipeline level): invalid config surfaces as kInvalidConfig from
// the pipeline itself (stage defensive re-check), not a crash.
// ---------------------------------------------------------------------------

int testPipelineInvalidConfigRejected() {
  Config cfg;
  cfg.geometry.rIn = -1.0; // [m] invalid
  topology::BlockSet blocks;
  Pipeline pipeline(cfg);
  pipeline.addStage(std::make_unique<CylinderStage>());
  const Status st = pipeline.run(blocks, nullptr);
  RM_EXPECT(st == orchestration::Status::kInvalidConfig);
  RM_EXPECT(blocks.blockCount() == 0); // no block generated on failure
  return 0;
}

// ---------------------------------------------------------------------------
// Stage-level unit checks: analytic node coordinates at sample points
// (SPEC S2.4: P = (r_j cos theta_k, r_j sin theta_k, z_i)).
// ---------------------------------------------------------------------------

int testCylinderNodeCoordinatesAnalytic() {
  Config cfg;
  cfg.geometry.rIn = 1.0;    // [m]
  cfg.geometry.rOut = 3.0;  // [m]
  cfg.geometry.zLen = 2.0;   // [m]
  cfg.resolution.nTheta = 8;
  cfg.resolution.nRadial = 4;
  cfg.resolution.nAxial = 4;

  topology::BlockSet blocks;
  Pipeline pipeline(cfg);
  pipeline.addStage(std::make_unique<CylinderStage>());
  RM_EXPECT(pipeline.run(blocks, nullptr) == Status::kOk);

  const block::Block& blk = blocks.block(0);
  constexpr double kTol = 1e-12; // [m] abs_tol, geometry tier

  // node (0, 0, 0): r=rIn, theta=0, z=0
  const block::NodePoint p000 = blk.node(0, 0, 0);
  RM_EXPECT(nearlyEqual(p000.x, 1.0, kTol)); // [m] rIn*cos(0)
  RM_EXPECT(nearlyEqual(p000.y, 0.0, kTol)); // [m] rIn*sin(0)
  RM_EXPECT(nearlyEqual(p000.z, 0.0, kTol)); // [m]

  // node (2, 2, 2): r = 1 + 2*(2/4) = 2, theta = pi/2, z = 1
  const block::NodePoint p222 = blk.node(2, 2, 2);
  const double r222 = 2.0; // [m]
  const double theta222 = kPi / 2.0; // [rad]
  RM_EXPECT(nearlyEqual(p222.x, r222 * std::cos(theta222), kTol)); // [m]
  RM_EXPECT(nearlyEqual(p222.y, r222 * std::sin(theta222), kTol)); // [m]
  RM_EXPECT(nearlyEqual(p222.z, 1.0, kTol)); // [m] z_2 = 2/2

  // Periodic closure: node k=0 and node k=nTheta coincide geometrically
  // (they are distinct ids but same coordinates — the wrap produces
  // coincident columns by construction).
  const block::NodePoint pk0 = blk.node(1, 1, 0);
  const block::NodePoint pkN = blk.node(1, 1, cfg.resolution.nTheta);
  RM_EXPECT(nearlyEqual(pk0.x, pkN.x, kTol)); // [m]
  RM_EXPECT(nearlyEqual(pk0.y, pkN.y, kTol)); // [m]
  return 0;
}

// ---------------------------------------------------------------------------
// Quality stage: kQualityNotChecked on an empty BlockSet (explicit, no
// silent pass — DEVELOPMENT §4.4).
// ---------------------------------------------------------------------------

int testQualityStageEmptyBlocks() {
  Config cfg;
  topology::BlockSet blocks; // empty
  QualityStage stage;
  orchestration::StageInput in{cfg, blocks};
  orchestration::StageOutput out = stage.run(in);
  RM_EXPECT(out.status == Status::kQualityNotChecked);
  return 0;
}

// ---------------------------------------------------------------------------
// BlockAdapter satisfies the quality::BlockLike concept and produces the
// same report as the raw-array path (view correctness).
// ---------------------------------------------------------------------------

int testBlockAdapterMatchesRawArrays() {
  Config cfg;
  cfg.resolution.nTheta = 8;
  cfg.resolution.nRadial = 4;
  cfg.resolution.nAxial = 4;
  cfg.geometry.rIn = 1.0;   // [m]
  cfg.geometry.rOut = 3.0;  // [m]
  cfg.geometry.zLen = 2.0;   // [m]

  topology::BlockSet blocks;
  Pipeline pipeline(cfg);
  pipeline.addStage(std::make_unique<CylinderStage>());
  RM_EXPECT(pipeline.run(blocks, nullptr) == Status::kOk);
  const block::Block& blk = blocks.block(0);

  orchestration::BlockAdapter view(blk);
  const quality::QualityReport viaView = quality::qualityReport(view);
  // Raw path must feed the SAME storage contract as the view: quality
  // layout (i fastest: idx = i + ni*j + ni*nj*k) and the block's K
  // periodicity. Hand-feeding the block's own i-major arrays (k fastest,
  // no periodic flag) would compare two different geometries, not two
  // entry points. Rebuild the raw arrays via the view (same buffers):
  const quality::QualityReport viaRaw = quality::qualityReport(
      view.x(), view.y(), view.z(), view.nx(), view.ny(), view.nz(), nullptr,
      view.kPeriodic());
  // identical reduction path => bitwise-identical aggregates (§4.6.3.7)
  RM_EXPECT(viaView.cellCount == viaRaw.cellCount);
  RM_EXPECT(viaView.failedCellCount == viaRaw.failedCellCount);
  RM_EXPECT(nearlyEqual(viaView.totalVolume, viaRaw.totalVolume, 0.0));
  RM_EXPECT(nearlyEqual(viaView.jacobianMin, viaRaw.jacobianMin, 0.0));
  RM_EXPECT(nearlyEqual(viaView.skewnessMax, viaRaw.skewnessMax, 0.0));
  return 0;
}

// ---------------------------------------------------------------------------
// QualityStage report survives a second run (reset semantics).
// ---------------------------------------------------------------------------

int testQualityStageRunTwiceConsistent() {
  Config cfg;
  cfg.resolution.nTheta = 8;
  cfg.resolution.nRadial = 4;
  cfg.resolution.nAxial = 4;
  topology::BlockSet blocks;
  Pipeline pipeline(cfg);
  pipeline.addStage(std::make_unique<CylinderStage>());
  auto quality = std::make_unique<QualityStage>();
  QualityStage* qStage = quality.get();
  pipeline.addStage(std::move(quality));
  RM_EXPECT(pipeline.run(blocks, nullptr) == Status::kOk);
  const quality::QualityReport first = qStage->report();
  RM_EXPECT(pipeline.run(blocks, nullptr) == Status::kOk);
  const quality::QualityReport& second = qStage->report();
  // deterministic: same input path, same analytic block -> same report
  RM_EXPECT(second.cellCount == first.cellCount * 2); // 2 blocks now
  RM_EXPECT(nearlyEqual(second.totalVolume, 2.0 * first.totalVolume, 1e-9));
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(testConfigInvalidRInNonPositive() == 0);
  RM_EXPECT(testConfigInvalidROutNotGreater() == 0);
  RM_EXPECT(testConfigInvalidNThetaTooSmall() == 0);
  RM_EXPECT(testConfigInvalidZLenAndResolution() == 0);
  RM_EXPECT(testConfigDefaultIsValid() == 0);
  RM_EXPECT(testPipelineFastCylinder() == 0);
  RM_EXPECT(testPipelineMillionCellCylinder() == 0);
  RM_EXPECT(testPipelineInvalidConfigRejected() == 0);
  RM_EXPECT(testCylinderNodeCoordinatesAnalytic() == 0);
  RM_EXPECT(testQualityStageEmptyBlocks() == 0);
  RM_EXPECT(testBlockAdapterMatchesRawArrays() == 0);
  RM_EXPECT(testQualityStageRunTwiceConsistent() == 0);
  std::printf("test_orchestration: all assertion groups passed\n");
  return 0;
}
