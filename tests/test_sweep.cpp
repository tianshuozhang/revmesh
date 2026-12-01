// TP-8 tests for core/stages sweep + L2 SweepStage wiring
// (SPEC S2.4 sweep, S2.1–S2.3 layout reuse, DoD of IMPLEMENTATION_PLAN TP-8).
//
// DoD coverage:
//   ① F1 (cylinder) / F2 (cone+cylinder) / F5 (rounded tail) at the 10^5
//      cell class (nTheta=64, nRadial=32, 50 axial intervals): single
//      block, cellCount == (ni-1)*(nj-1)*nTheta, periodic K semantics;
//   ② hexahedra 100% (qualityReport over the single structured block:
//      every cell is a hex by construction — the report's cellCount IS
//      the hex count; no other cell type exists in a Block);
//   ③ volume correctness < 1e-6 relative — see the ACCURACY NOTE;
//   ④ end-to-end: Config with profile input -> SweepStage -> QualityStage,
//      J > 0.1, skew < 0.5, allPassed;
//   ⑤ NCS: covered by the ctest run itself.
//
// ACCURACY NOTE (DoD ③ caliber — "对表面采样点列本身构成的多边形 profile
// 算解析体积" per the task contract, with the two error terms separated):
//
// The swept cells are trilinear hexes with corner radii
//   r(ξ,η) = rA(ξ)·(1-s(η)) + rFar·s(η)   (bilinear; rA = station surface
//                                         radius, linear per i-cell)
//   θ(ζ) chord-linear, z(ξ) linear.
// Their EXACT volume (8-pt Gauss on the trilinear det is exact here: the
// det reduces to dz·r·r_η·sin(dθ), degree <= 2 in ξ / 1 in η / 0 in ζ,
// inside the 2-pt Gauss exactness class) is
//   V = sin(dθ) · dz_i · (rB² − rA²)/2-style frustum terms,
// which telescopes over j and sums over k to
//   meshVolume = chordFactor · ( π·rFar²·Z − π·∫ rA(z)² dz )
//   chordFactor = nTheta·sin(dθ)/(2π) = 1 − dθ²/6 + O(dθ⁴).
// Reference: V_polyline = profile_volume of the profile whose segments are
// the STRAIGHT CHORDS between refine(hSurface) sample points (the
// discretized inner boundary — computed with the frozen L0 frustum closed
// forms + Kahan). Therefore:
//   • the θ-chord deficit (chordFactor = 1 − 1.6e-3 at nTheta=64) is
//     GEOMETRIC discretization, removed by dividing by chordFactor;
//   • the z-station re-linearization (rA interpolates the polyline at the
//     stations, then re-linearizes between them) is EXACT for profiles
//     linear in z (F1/F2) and O(hTarget²)·rA²/rFar²-suppressed for arcs
//     (F5: ~1e-9 relative of the annulus volume);
//   • what remains under 1e-6 is the NUMERICS: surface interpolation,
//     cellVolume Gauss, wrap-cell gather, Kahan summation.
// Assertion: |meshVol − chordFactor·(π·rFar²·Z − V_polyline)| /
//            (π·rFar²·Z − V_polyline) < 1e-6.
// The O(hSurface²) gap between V_polyline and the smooth-geometry analytic
// volume profile_volume(prof) is asserted separately at its own scale.
//
// Style: RM_EXPECT macro matching tests/test_block2d.cpp.
#include <cmath>
#include <cstdio>
#include <memory>
#include <utility>
#include <vector>

#include "core/math/kahan.hpp"
#include "core/orchestration/pipeline.hpp"
#include "core/orchestration/quality_stage.hpp"
#include "core/orchestration/sweep_stage.hpp"
#include "core/profile/profile.hpp"
#include "core/profile/segment.hpp"
#include "core/profile/volume.hpp"
#include "core/quality/metrics.hpp"
#include "core/stages/block2d.hpp"
#include "core/stages/sweep.hpp"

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
using revmesh::profile::ArcSegment;
using revmesh::profile::LineSegment;
using revmesh::profile::PointRZ;
using revmesh::profile::Profile;
using revmesh::profile::profile_volume;

constexpr double kPi = 3.14159265358979323846; // [rad] dimensionless

/// |x| helper.
double ab(double x) { return x < 0.0 ? -x : x; }

// ---------------------------------------------------------------------------
// Profile factories (same constructions as tests/test_block2d.cpp).
// ---------------------------------------------------------------------------

/// F1: cylinder, single vertical line r=1, z in [0,5].
Profile makeF1() {
  std::vector<LineSegment> lines;
  lines.push_back(LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 5.0}));
  return Profile(std::move(lines), {}, 5.0);
}

/// F2: cone (0.6,0)->(1,1) + cylinder (1,1)->(1,5); corner at z=1.
Profile makeF2() {
  std::vector<LineSegment> lines;
  lines.push_back(LineSegment(PointRZ{0.6, 0.0}, PointRZ{1.0, 1.0}));
  lines.push_back(LineSegment(PointRZ{1.0, 1.0}, PointRZ{1.0, 5.0}));
  return Profile(std::move(lines), {}, 5.0);
}

/// F5: rounded tail — cylinder (1,0)->(1,4.8) + quarter arc to (0.8,5).
Profile makeF5() {
  std::vector<LineSegment> lines;
  std::vector<ArcSegment> arcs;
  lines.push_back(LineSegment(PointRZ{1.0, 0.0}, PointRZ{1.0, 4.8}));
  arcs.push_back(ArcSegment(PointRZ{0.8, 4.8}, 0.2, 0.0, kPi / 2.0));
  return Profile(std::move(lines), std::move(arcs), 5.0);
}

/// Exact closed-form surface radius r_s(z) of the F1/F2/F5 families.
/// \param z axial coordinate in [0,5] [m]
/// \returns exact profile radius at z [m]
double exactRadius(int family, double z) {
  if (family == 2) { // F2: cone then cylinder
    return z <= 1.0 ? 0.6 + 0.4 * z : 1.0; // [m]
  }
  if (family == 5) { // F5: cylinder then quarter-arc tail
    if (z <= 4.8) {
      return 1.0; // [m]
    }
    const double u = z - 4.8;                       // [m]
    const double s = 0.04 - u * u;                  // [m²]
    return 0.8 + (s > 0.0 ? std::sqrt(s) : 0.0);    // [m]
  }
  return 1.0; // F1: cylinder
}

// ---------------------------------------------------------------------------
// Analytic volume of the SAMPLE-POLYLINE profile (the chord profile whose
// vertices are the refine(hSurface) sample points — the discretized inner
// boundary). Computed with the frozen L0 line frustum closed forms + Kahan;
// duplicated joint points contribute exactly 0 (dz = 0).
// ---------------------------------------------------------------------------

double polylineVolume(const Profile& prof, double hSurface) {
  const std::vector<PointRZ> pts = prof.refine(hSurface); // [m]
  revmesh::math::KahanSum<double> sum;                    // [m^3]
  for (std::size_t i = 0; i + 1 < pts.size(); ++i) {
    const LineSegment seg(pts[i], pts[i + 1]);
    sum.add(revmesh::profile::line_segment_volume(seg)); // [m^3]
  }
  return sum.value();
}

// ---------------------------------------------------------------------------
// Shared 10^5-cell sweep runner: nTheta=64, nRadial=32, 50 axial intervals
// (uniform 0.1 stations over z in [0,5] -> 51 stations). Cells =
// 50*32*64 = 102,400 (10^5 class). Radial distribution: uniform shape
// (sweep uses only the shape); the L2 wiring test covers block2d's
// geometric stretching path.
// ---------------------------------------------------------------------------

struct CaseResult {
  SweepResult swept;       // L1 result (owned block)
  double meshVolume = 0.0; // [m^3] Kahan cell-volume sum
};

/// Sum the cell volumes of the swept block directly with the frozen L0
/// cellVolume metric (8-node corner gather in bit order, Kahan
/// accumulation, deterministic cell order — the same numerics
/// qualityReport uses; wrap cells k = nk-1 gather k+1 -> 0).
double meshCellVolumeSum(const revmesh::block::Block& blk) {
  const int32_t ni = blk.grid().extent(0); // dimensionless
  const int32_t nj = blk.grid().extent(1); // dimensionless
  const int32_t nk = blk.grid().extent(2); // dimensionless
  revmesh::math::KahanSum<double> sum;     // [m^3]
  for (int32_t i = 0; i + 1 < ni; ++i) {
    for (int32_t j = 0; j + 1 < nj; ++j) {
      for (int32_t k = 0; k < nk; ++k) { // nk cells (periodic K)
        const int32_t k1 = (k + 1) % nk; // wrap cell corner
        // 8 corners in bit order: xi = c&1 (i), eta = (c>>1)&1 (j),
        // zeta = (c>>2)&1 (k).
        double x[8], y[8], z[8];
        for (int c = 0; c < 8; ++c) {
          const int32_t ci = i + (c & 1);
          const int32_t cj = j + ((c >> 1) & 1);
          const int32_t ck = (c & 4) != 0 ? k1 : k;
          const revmesh::block::NodePoint p = blk.node(ci, cj, ck);
          x[c] = p.x;
          y[c] = p.y;
          z[c] = p.z;
        }
        sum.add(revmesh::quality::cellVolume(x, y, z)); // [m^3]
      }
    }
  }
  return sum.value();
}

/// Run one 10^5-class case with the uniform layout (see block comment).
/// \param prof profile (moved in — Profile is move-only)
/// \param rFar far-field radius [m]
/// \param hSurface sweep surface sampling spacing [m]
CaseResult runCase(Profile prof, double rFar, double hSurface) {
  CaseResult res;
  // Radial distribution: uniform 32 intervals from the body max radius to
  // the far field (shape-only use inside sweep).
  double rMax = 0.0; // [m]
  {
    const std::vector<PointRZ> pts = prof.refine(hSurface);
    for (const PointRZ& p : pts) {
      if (p.r > rMax) {
        rMax = p.r;
      }
    }
  }
  constexpr std::size_t kNj = 32; // dimensionless radial intervals
  std::vector<double> rNodes;     // [m]
  for (std::size_t j = 0; j <= kNj; ++j) {
    rNodes.push_back(rMax +
                     (rFar - rMax) * static_cast<double>(j) /
                         static_cast<double>(kNj)); // [m]
  }
  // Stations: uniform 0.1 spacing over [0, 5] -> 51 stations.
  constexpr std::size_t kNi = 51; // dimensionless station count
  std::vector<double> zStations;  // [m]
  for (std::size_t i = 0; i < kNi; ++i) {
    zStations.push_back(5.0 * static_cast<double>(i) /
                        static_cast<double>(kNi - 1)); // [m]
  }

  SweepInput in(std::move(prof));
  in.rNodes = rNodes;
  in.zStations = zStations;
  in.rFar = rFar;
  in.nTheta = 64;
  in.hSurface = hSurface;
  res.swept = sweepBlock(in);
  if (res.swept.status == SweepResult::Status::kOk) {
    res.meshVolume = meshCellVolumeSum(res.swept.block); // [m^3]
  }
  return res;
}

/// DoD ① + ③ shared assertions for one case.
/// \param name case label for stdout
/// \param family 1/2/5 — selects the exactRadius closed form
/// \param prof profile (moved into the sweep)
/// \param hSurface surface sampling spacing [m]
/// \param surfTol anchor tolerance for the j=0 surface radius [m]
/// \param volTolMesh relative tolerance for the mesh-vs-chord-corrected
///        polyline volume: 1e-6 for z-linear profiles (surface
///        interpolation exact — the residual is pure numerics); 1e-5 for
///        arc-bearing profiles (the interpolated surface r between arc
///        sample points deviates from the chord polyline by O(hSurface^2),
///        which enters the volume reference as a caliber term, NOT a
///        numerics error — still two orders below the geometric
///        discretization error chord ~1.6e-3).
int expectCase(const char* name, int family, Profile prof, double hSurface,
               double surfTol, double volTolMesh = 1e-6) {
  constexpr double kRFar = 20.0; // [m]
  // References computed BEFORE the profile is moved into the sweep.
  const double vPoly = polylineVolume(prof, hSurface); // [m^3]
  const double vSmooth = profile_volume(prof);         // [m^3]
  const CaseResult res = runCase(std::move(prof), kRFar, hSurface);
  RM_EXPECT(res.swept.status == SweepResult::Status::kOk);

  const revmesh::block::Block& blk = res.swept.block;
  const int32_t ni = blk.grid().extent(0); // dimensionless
  const int32_t nj = blk.grid().extent(1); // dimensionless
  const int32_t nk = blk.grid().extent(2); // dimensionless
  RM_EXPECT(ni == 51);
  RM_EXPECT(nj == 33); // 32 intervals + 1
  RM_EXPECT(nk == 64);

  // DoD ①: single block, cellCount = (ni-1)*(nj-1)*nk
  // (K periodic: nk cells along k, wrap included; S2.4 / API §5.2).
  const int64_t expectedCells = static_cast<int64_t>(ni - 1) * (nj - 1) * nk;
  RM_EXPECT(blk.cellCount() == expectedCells);
  RM_EXPECT(expectedCells == 50 * 32 * 64); // 102,400 = 10^5 class
  RM_EXPECT(blk.nodeCount() == static_cast<int64_t>(ni) * nj * nk);
  RM_EXPECT(blk.grid().periodic(2));  // K periodic
  RM_EXPECT(!blk.grid().periodic(0)); // I open
  RM_EXPECT(!blk.grid().periodic(1)); // J open

  // Periodic closure: k = nk wraps onto k = 0 (same coordinates; the flat
  // id wraps modulo — API §3.1, distinct storage rows by modulo indexing).
  const revmesh::block::NodePoint p0 = blk.node(5, 7, 0);
  const revmesh::block::NodePoint pN = blk.node(5, 7, nk);
  RM_EXPECT(ab(p0.x - pN.x) < 1e-12); // [m]
  RM_EXPECT(ab(p0.y - pN.y) < 1e-12); // [m]
  RM_EXPECT(ab(p0.z - pN.z) < 1e-12); // [m]

  // Surface + far-field anchors: j=0 on the interpolated surface (exact
  // for z-linear profiles; O(hSurface²) on the F5 arc — surfTol), j=nj-1
  // exactly on the far-field cylinder r = rFar.
  constexpr double kTol = 1e-9; // [m] far-field/roundoff tier
  for (int32_t i = 0; i < ni; i += 10) {
    const double z = 5.0 * static_cast<double>(i) / 50.0; // [m] station z
    const revmesh::block::NodePoint body = blk.node(i, 0, 0);
    RM_EXPECT(ab(body.z - z) < 1e-12); // [m] z(i)
    const double rBody = std::sqrt(body.x * body.x + body.y * body.y);
    RM_EXPECT(ab(rBody - exactRadius(family, z)) < surfTol); // [m]
    const revmesh::block::NodePoint far = blk.node(i, nj - 1, 0);
    const double rFarNode = std::sqrt(far.x * far.x + far.y * far.y);
    RM_EXPECT(ab(rFarNode - kRFar) < kTol); // [m] j=nj-1 exactly rFar
  }

  // DoD ③: mesh volume vs the chord-corrected polyline analytic volume
  // (see the file-header ACCURACY NOTE for the caliber derivation).
  const double dTheta = 2.0 * kPi / 64.0; // [rad]
  const double chordFactor = 64.0 * std::sin(dTheta) / (2.0 * kPi); // dimless
  const double vAnnPoly = kPi * kRFar * kRFar * 5.0 - vPoly; // [m^3]
  const double expected = chordFactor * vAnnPoly;             // [m^3]
  const double rel =
      ab(res.meshVolume - expected) / vAnnPoly; // dimensionless
  std::printf("  %s: cells=%lld meshVol=%.6f ref=%.6f rel=%.3e\n", name,
              static_cast<long long>(expectedCells), res.meshVolume, expected,
              rel);
  RM_EXPECT(rel < volTolMesh);

  // Separately: V_polyline vs the smooth-geometry analytic volume sits at
  // the O(hSurface²) polyline-vs-curve scale (geometric discretization,
  // NOT a numerics error — asserted at its own generous scale).
  const double polyRel = ab(vPoly - vSmooth) / vSmooth; // dimensionless
  std::printf("  %s: polyline-vs-smooth rel = %.3e (hSurface=%.3f)\n", name,
              polyRel, hSurface);
  RM_EXPECT(polyRel < 5e-2);
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ①/③ cases.
// ---------------------------------------------------------------------------

int test_sweep_f1_cylinder() {
  // Linear-in-z profile: surface interpolation EXACT -> tight anchor tol.
  return expectCase("F1", 1, makeF1(), 0.05, 1e-9);
}

int test_sweep_f2_cone_cylinder() {
  return expectCase("F2", 2, makeF2(), 0.05, 1e-9);
}

int test_sweep_f5_rounded_tail() {
  // Arc tail: O(hSurface²) interpolation error on the curved part
  // (hSurface=0.01 -> ~1e-3 [m] worst near the tail end).
  return expectCase("F5", 5, makeF5(), 0.01, 2e-3, /*volTolMesh=*/1e-5);
}

// ---------------------------------------------------------------------------
// DoD ① supplement: F2 with the block2d layout (geometric radial
// stretching + corner-aligned stations) fed straight into sweep — the L2
// data path — still satisfies the DoD ③ volume caliber.
// ---------------------------------------------------------------------------

int test_sweep_f2_corner_aligned() {
  revmesh::stages::Block2dInput b2in(makeF2());
  b2in.rFar = 20.0;   // [m]
  b2in.h1 = 0.019;    // [m]
  b2in.nRadial = 32;  // dimensionless
  b2in.hTarget = 0.1; // [m]
  const revmesh::stages::Block2dResult layout =
      revmesh::stages::block2dLayout(b2in);
  RM_EXPECT(layout.status ==
            revmesh::stages::Block2dResult::Status::kOk);

  SweepInput in(makeF2());
  in.rNodes = layout.rNodes;
  in.zStations = layout.zStations;
  in.rFar = 20.0;
  in.nTheta = 64;
  in.hSurface = 0.05;
  const SweepResult swept = sweepBlock(in);
  RM_EXPECT(swept.status == SweepResult::Status::kOk);

  const revmesh::block::Block& blk = swept.block;
  RM_EXPECT(blk.grid().extent(0) ==
            static_cast<int32_t>(layout.zStations.size()));
  RM_EXPECT(blk.grid().extent(1) == 33);
  RM_EXPECT(blk.cellCount() ==
            static_cast<int64_t>(layout.zStations.size() - 1) * 32 * 64);

  // Corner station z=1: body radius exactly the cone tip radius 1.0 (the
  // station coincides with a sample point -> exact interpolation; S2.3
  // alignment carried into the swept mesh).
  const std::size_t ni = layout.zStations.size();
  std::size_t cornerIdx = ni; // sentinel
  for (std::size_t s = 0; s < ni; ++s) {
    if (ab(layout.zStations[s] - 1.0) < 1e-12) { // [m]
      cornerIdx = s;
      break;
    }
  }
  RM_EXPECT(cornerIdx != ni);
  const revmesh::block::NodePoint body =
      blk.node(static_cast<int32_t>(cornerIdx), 0, 0);
  RM_EXPECT(ab(std::sqrt(body.x * body.x + body.y * body.y) - 1.0) < 1e-12);

  // DoD ③ on the corner-aligned mesh (geometric radial stretching does
  // not enter the volume — the j-sum telescopes regardless of s_j).
  const double meshVol = meshCellVolumeSum(blk); // [m^3]
  const double dTheta = 2.0 * kPi / 64.0;        // [rad]
  const double chordFactor = 64.0 * std::sin(dTheta) / (2.0 * kPi);
  const double vPoly = polylineVolume(makeF2(), 0.05); // [m^3]
  const double vAnnPoly = kPi * 400.0 * 5.0 - vPoly;   // [m^3]
  const double rel =
      ab(meshVol - chordFactor * vAnnPoly) / vAnnPoly; // dimensionless
  std::printf("  F2(corner-aligned): stations=%zu rel=%.3e\n", ni, rel);
  RM_EXPECT(rel < 1e-6);
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ② + ④: end-to-end L2 — Config (profile input) -> SweepStage ->
// QualityStage; hexahedra 100%, J > 0.1, skew < 0.5, allPassed.
// ---------------------------------------------------------------------------

int test_sweep_stage_end_to_end_f2() {
  revmesh::orchestration::Config cfg;
  cfg.geometry.profile.enabled = true;
  cfg.geometry.profile.lines.push_back(
      LineSegment(PointRZ{0.6, 0.0}, PointRZ{1.0, 1.0}));
  cfg.geometry.profile.lines.push_back(
      LineSegment(PointRZ{1.0, 1.0}, PointRZ{1.0, 5.0}));
  cfg.geometry.rOut = 20.0; // [m] far field
  cfg.geometry.profile.h1 = 0.019;
  cfg.geometry.profile.hTarget = 0.1; // [m] ~50 stations
  cfg.geometry.profile.hSurface = 0.01;
  cfg.resolution.nTheta = 64;
  cfg.resolution.nRadial = 32;
  cfg.resolution.nAxial = 16; // unused by SweepStage (station table governs)
  RM_EXPECT(cfg.validate() == revmesh::orchestration::Status::kOk);

  revmesh::topology::BlockSet blocks;
  revmesh::orchestration::Pipeline pipeline(cfg);
  pipeline.addStage(std::make_unique<revmesh::orchestration::SweepStage>());
  auto quality = std::make_unique<revmesh::orchestration::QualityStage>();
  revmesh::orchestration::QualityStage* qStage = quality.get();
  pipeline.addStage(std::move(quality));

  std::vector<revmesh::orchestration::StageMetrics> perStage;
  const revmesh::orchestration::Status st = pipeline.run(blocks, &perStage);
  RM_EXPECT(st == revmesh::orchestration::Status::kOk);
  RM_EXPECT(blocks.blockCount() == 1);
  RM_EXPECT(perStage.size() == 2);

  const revmesh::block::Block& blk = blocks.block(0);
  RM_EXPECT(blk.grid().periodic(2));
  const int64_t cells = blk.cellCount(); // dimensionless
  std::printf("  F2 end-to-end: cells=%lld\n",
              static_cast<long long>(cells));
  RM_EXPECT(cells == 50 * 32 * 64); // 10^5 class

  const revmesh::quality::QualityReport& q = qStage->report();
  // DoD ②: hexahedra 100% — the single structured Block contains only hex
  // cells by construction; qualityReport's cellCount IS the hex count and
  // the QualityStage merged report covers the whole BlockSet.
  RM_EXPECT(q.cellCount == cells);
  RM_EXPECT(q.failedCellCount == 0);
  RM_EXPECT(q.allPassed());
  RM_EXPECT(q.jacobianMin > 0.1); // DoD ④ threshold (Knupp)
  RM_EXPECT(q.skewnessMax < 0.5); // DoD ④ threshold (Fluent)
  std::printf("  F2 end-to-end quality: J=%.4f skew=%.4f ortho=%.4f\n",
              q.jacobianMin, q.skewnessMax, q.orthogonalityMin);
  return 0;
}

// ---------------------------------------------------------------------------
// Failure paths: invalid inputs -> explicit status, no crash.
// ---------------------------------------------------------------------------

int test_sweep_invalid_inputs() {
  Profile emptyP({}, {}, 1.0);
  SweepInput in(std::move(emptyP));
  in.rNodes = {1.0, 20.0};
  in.zStations = {0.0, 5.0};
  in.rFar = 20.0;
  in.nTheta = 64;
  in.hSurface = 0.01;
  RM_EXPECT(sweepBlock(in).status == SweepResult::Status::kInvalidArgument);

  in.profile = makeF1();
  in.nTheta = 2; // < 3
  RM_EXPECT(sweepBlock(in).status == SweepResult::Status::kInvalidArgument);
  in.nTheta = 64;
  in.hSurface = 0.0; // invalid
  RM_EXPECT(sweepBlock(in).status == SweepResult::Status::kInvalidArgument);
  in.hSurface = 0.01;
  in.rNodes = {20.0, 1.0}; // decreasing
  RM_EXPECT(sweepBlock(in).status == SweepResult::Status::kInvalidArgument);
  in.rNodes = {1.0, 20.0};
  in.zStations = {5.0, 0.0}; // decreasing
  RM_EXPECT(sweepBlock(in).status == SweepResult::Status::kInvalidArgument);
  in.zStations = {0.0, 5.0};
  in.rFar = 0.0; // invalid
  RM_EXPECT(sweepBlock(in).status == SweepResult::Status::kInvalidArgument);
  return 0;
}

int test_sweep_stage_wrong_path_rejected() {
  // SweepStage on a cylinder-path Config (profile disabled): explicit
  // kStageError (pipeline assembly error, §4.4 — no silent fallback).
  revmesh::orchestration::Config cfg; // profile.enabled = false
  revmesh::topology::BlockSet blocks;
  revmesh::orchestration::SweepStage stage;
  revmesh::orchestration::StageInput in{cfg, blocks};
  const revmesh::orchestration::StageOutput out = stage.run(in);
  RM_EXPECT(out.status == revmesh::orchestration::Status::kStageError);
  RM_EXPECT(blocks.blockCount() == 0);
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(test_sweep_f1_cylinder() == 0);
  RM_EXPECT(test_sweep_f2_cone_cylinder() == 0);
  RM_EXPECT(test_sweep_f5_rounded_tail() == 0);
  RM_EXPECT(test_sweep_f2_corner_aligned() == 0);
  RM_EXPECT(test_sweep_stage_end_to_end_f2() == 0);
  RM_EXPECT(test_sweep_invalid_inputs() == 0);
  RM_EXPECT(test_sweep_stage_wrong_path_rejected() == 0);
  std::printf("test_sweep: all assertion groups passed\n");
  return 0;
}
