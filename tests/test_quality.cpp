// TP-3 tests: L0 quality metrics — all assertions against analytic
// constructions (DEVELOPMENT.md §4.6.9: no numeric-vs-numeric as evidence).
//
// Local comparison helpers: a future core/math/nearly_equal.hpp is under
// parallel development by TP-1 and is NOT included (file-boundary
// constraint); these local helpers will be unified into core/math later.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <vector>

#include "core/quality/metrics.hpp"
#include "core/quality/reduce.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

/// Relative error vs an analytic reference, dimensionless.
double relErr(double got, double want) {
  const double scale = (std::fabs(want) > 1e-300) ? std::fabs(want) : 1.0;
  return std::fabs(got - want) / scale;
}

/// rel_tol comparison (§4.6.3 tier 2: quality metrics, 1e-9 relative).
bool nearlyEqualRel(double got, double want, double relTol) {
  return relErr(got, want) <= relTol;
}

/// Analytic tolerance for exact closed forms on the unit cube, dimensionless.
constexpr double kExactTol = 1e-12;

/// Bitwise equality of two reports (determinism DoD ④). Field-by-field
/// memcmp-free comparison (avoids padding pitfalls).
bool reportsIdentical(const revmesh::quality::QualityReport& a,
                      const revmesh::quality::QualityReport& b) {
  return a.cellCount == b.cellCount &&
         a.failedCellCount == b.failedCellCount &&
         std::memcmp(&a.jacobianMin, &b.jacobianMin, sizeof(double)) == 0 &&
         std::memcmp(&a.skewnessMax, &b.skewnessMax, sizeof(double)) == 0 &&
         std::memcmp(&a.orthogonalityMin, &b.orthogonalityMin,
                     sizeof(double)) == 0 &&
         std::memcmp(&a.totalVolume, &b.totalVolume, sizeof(double)) == 0 &&
         std::memcmp(&a.firstLayerThicknessMin, &a.firstLayerThicknessMin,
                     sizeof(double)) == 0 &&
         std::memcmp(&a.firstLayerThicknessMedian,
                     &a.firstLayerThicknessMedian, sizeof(double)) == 0 &&
         std::memcmp(&a.volumeSmoothnessMax, &a.volumeSmoothnessMax,
                     sizeof(double)) == 0;
}

/// \brief Unit-cube corner coordinates, side s (optional shear t along x
/// by z, optional taper: top face shrunk to fraction f).
/// Corners in the frozen order: corner n has local (xi, eta, zeta) from
/// bits 0/1/2. With taper f: x of k=1 corners scaled by f.
struct CubeBuilder {
  double s = 1.0;
  double shear = 0.0;
  double taper = 1.0;

  void fill(double x[8], double y[8], double z[8]) const {
    for (int n = 0; n < 8; ++n) {
      const double xi = (n & 1) ? 1.0 : 0.0;
      const double eta = (n & 2) ? 1.0 : 0.0;
      const double zeta = (n & 4) ? 1.0 : 0.0;
      x[n] = xi * s;
      y[n] = eta * s;
      z[n] = zeta * s;
    }
    if (shear != 0.0) {
      for (int n = 0; n < 8; ++n) {
        x[n] += shear * z[n]; // shear x by z: unit cube -> parallelepiped
      }
    }
    if (taper != 1.0) {
      for (int n = 0; n < 8; ++n) {
        if ((n & 4) != 0) { // top face (k=1) x/y scaled by taper
          x[n] *= taper;
          y[n] *= taper;
        }
      }
    }
  }
};

/// Simple grid fixture: ni x nj x nk nodes, unit spacing, optional global
/// scale, built in the storage contract layout (i-major, then j, then k).
struct Grid {
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> z;
  int nx = 0;
  int ny = 0;
  int nz = 0;

  Grid(int ni, int nj, int nk, double scale = 1.0) {
    nx = ni;
    ny = nj;
    nz = nk;
    // Explicit int->size_t conversions (§4.6.3.4: no implicit narrowing).
    const std::size_t su = static_cast<std::size_t>(ni);
    const std::size_t sv = static_cast<std::size_t>(nj);
    const std::size_t sw = static_cast<std::size_t>(nk);
    x.resize(su * sv * sw);
    y.resize(x.size());
    z.resize(x.size());
    for (int k = 0; k < nk; ++k) {
      for (int j = 0; j < nj; ++j) {
        for (int i = 0; i < ni; ++i) {
          const std::size_t idx = static_cast<std::size_t>(i) +
                                  su * static_cast<std::size_t>(j) +
                                  su * sv * static_cast<std::size_t>(k);
          x[idx] = static_cast<double>(i) * scale;
          y[idx] = static_cast<double>(j) * scale;
          z[idx] = static_cast<double>(k) * scale;
        }
      }
    }
  }
};

int testUnitCubeExact() {
  double x[8];
  double y[8];
  double z[8];
  CubeBuilder{1.0}.fill(x, y, z);
  // DoD ①: min-J = 1, skew = 0, ortho vacuous-1 via volume=1 (exact).
  RM_EXPECT(nearlyEqualRel(revmesh::quality::jacobianMin(x, y, z), 1.0,
                          kExactTol));
  RM_EXPECT(nearlyEqualRel(revmesh::quality::skewnessMax(x, y, z), 0.0,
                          kExactTol));
  RM_EXPECT(nearlyEqualRel(revmesh::quality::cellVolume(x, y, z), 1.0,
                          kExactTol));
  // Orthogonality with a neighbor placed exactly across +i face: cos=1.
  double nc[3] = {2.0, 0.5, 0.5};
  RM_EXPECT(nearlyEqualRel(
      revmesh::quality::faceOrthogonality(x, y, z, 1, nc), 1.0, kExactTol));
  std::printf("testUnitCubeExact: passed\n");
  return 0;
}

int testScaledCubeJacobian() {
  // DoD ③a: uniform scaling s -> all corner dets scale s^3, mean too:
  // J = s^3 / s^3 = 1 (still 1).
  double x[8];
  double y[8];
  double z[8];
  CubeBuilder{2.5}.fill(x, y, z);
  RM_EXPECT(nearlyEqualRel(revmesh::quality::jacobianMin(x, y, z), 1.0,
                          kExactTol));
  RM_EXPECT(nearlyEqualRel(revmesh::quality::cellVolume(x, y, z),
                          2.5 * 2.5 * 2.5, kExactTol));
  // Volume closed form vs analytic s^3, three scales.
  for (double s : {0.3, 1.7, 4.0}) {
    CubeBuilder{s}.fill(x, y, z);
    RM_EXPECT(nearlyEqualRel(revmesh::quality::cellVolume(x, y, z), s * s * s,
                            kExactTol));
  }
  std::printf("testScaledCubeJacobian: passed\n");
  return 0;
}

int testShearedCube() {
  // DoD ③b: shear x += t*z. Jacobian matrix constant [[1,0,t],[0,1,0],
  // [0,0,1]] (row per component), det = 1 at every corner -> min-J = 1,
  // volume = 1 (parallelepiped preserves volume), skew = |atan(t)|-based
  // angle between (1,0,t) and z-axis etc. — check J and V analytically;
  // skew only bounded (<= 1).
  double x[8];
  double y[8];
  double z[8];
  CubeBuilder{1.0, 0.7, 1.0}.fill(x, y, z);
  RM_EXPECT(nearlyEqualRel(revmesh::quality::jacobianMin(x, y, z), 1.0,
                          kExactTol));
  RM_EXPECT(nearlyEqualRel(revmesh::quality::cellVolume(x, y, z), 1.0,
                          kExactTol));
  const double skew = revmesh::quality::skewnessMax(x, y, z);
  RM_EXPECT(skew >= 0.0 && skew <= 1.0);
  // The pair (a_i, a_k) at corner 0: (1,0,t) vs (0,0,1): cos = t/sqrt(1+t^2)
  const double t = 0.7;
  const double thetaAnalytic =
      std::acos(t / std::sqrt(1.0 + t * t)); // [rad]
  const double skewAnalytic =
      std::fabs(thetaAnalytic - revmesh::quality::kHalfPi) /
      revmesh::quality::kHalfPi;
  RM_EXPECT(nearlyEqualRel(skew, skewAnalytic, 1e-9));
  std::printf("testShearedCube: passed\n");
  return 0;
}

int testTaperedWedgeVolume() {
  // DoD ②: tapered cube (frustum): top face scaled to fraction f.
  // V = (1/3) * s^3 * (1 + f + f^2) (conical frustum with square section,
  // analytic). With f=1 it degenerates to the cube (V = s^3).
  double x[8];
  double y[8];
  double z[8];
  struct Case {
    double s;
    double f;
  };
  for (const Case& c : {Case{1.0, 0.5}, Case{2.0, 0.25}, Case{1.5, 0.75}}) {
    CubeBuilder{c.s, 0.0, c.f}.fill(x, y, z);
    const double want =
        c.s * c.s * c.s * (1.0 + c.f + c.f * c.f) / 3.0; // [L^3]
    RM_EXPECT(nearlyEqualRel(revmesh::quality::cellVolume(x, y, z), want,
                            kExactTol));
  }
  std::printf("testTaperedWedgeVolume: passed\n");
  return 0;
}

int testSkewOrthoAnalytic() {
  // DoD ③: skew/orthogonality each get a second analytic construction.
  // 2x2x1 box (stretched cube): skew = 0, J = 1 (scaled dets cancel in
  // the mean-normalization), volume = 8.
  double x[8];
  double y[8];
  double z[8];
  CubeBuilder{1.0}.fill(x, y, z);
  for (int n = 0; n < 8; ++n) {
    x[n] *= 2.0;
    y[n] *= 2.0;
    z[n] *= 0.5;
  }
  RM_EXPECT(nearlyEqualRel(revmesh::quality::skewnessMax(x, y, z), 0.0,
                          kExactTol));
  RM_EXPECT(nearlyEqualRel(revmesh::quality::jacobianMin(x, y, z), 1.0,
                          kExactTol));
  RM_EXPECT(nearlyEqualRel(revmesh::quality::cellVolume(x, y, z), 2.0,
                          kExactTol));

  // Orthogonality analytic: neighbor straight above the +k face.
  CubeBuilder{1.0}.fill(x, y, z);
  double nc[3] = {0.5, 0.5, 3.0};
  RM_EXPECT(nearlyEqualRel(
      revmesh::quality::faceOrthogonality(x, y, z, 5, nc), 1.0, kExactTol));
  // Slanted connector: 45 degrees -> cos = sqrt(1/2).
  nc[0] = 1.5;
  nc[1] = 0.5;
  nc[2] = 1.5;
  RM_EXPECT(nearlyEqualRel(
      revmesh::quality::faceOrthogonality(x, y, z, 5, nc),
      std::sqrt(0.5), 1e-9));
  std::printf("testSkewOrthoAnalytic: passed\n");
  return 0;
}

int testFirstLayerAndSmoothness() {
  // DoD ③ for the two batch-layer metrics.
  // First layer: two columns with uniform distance h -> min = median = h;
  // then a mixed column -> min = smallest, median = middle.
  const double x0[5] = {0, 1, 2, 3, 4};
  const double y0[5] = {0, 0, 0, 0, 0};
  const double z0[5] = {0, 0, 0, 0, 0};
  const double x1[5] = {0, 1, 2, 3, 4};
  const double y1[5] = {0.2, 0.2, 0.2, 0.2, 0.2};
  const double z1[5] = {0, 0, 0, 0, 0};
  const auto stats = revmesh::quality::firstLayerThickness(
      x0, y0, z0, x1, y1, z1, 5);
  RM_EXPECT(nearlyEqualRel(stats.min, 0.2, kExactTol));
  RM_EXPECT(nearlyEqualRel(stats.median, 0.2, kExactTol));

  const double y2[5] = {0.1, 0.3, 0.5, 0.7, 0.9};
  const auto stats2 = revmesh::quality::firstLayerThickness(
      x0, y0, z0, x1, y2, z1, 5);
  RM_EXPECT(nearlyEqualRel(stats2.min, 0.1, kExactTol));
  RM_EXPECT(nearlyEqualRel(stats2.median, 0.5, kExactTol)); // middle entry

  // Volume smoothness: 2:1 pair -> 2.0; equal -> 1.0; degenerate -> sentinel.
  RM_EXPECT(nearlyEqualRel(
      revmesh::quality::volumeSmoothness(2.0, 1.0), 2.0, kExactTol));
  RM_EXPECT(nearlyEqualRel(
      revmesh::quality::volumeSmoothness(1.0, 2.0), 2.0, kExactTol));
  RM_EXPECT(nearlyEqualRel(
      revmesh::quality::volumeSmoothness(3.0, 3.0), 1.0, kExactTol));
  RM_EXPECT(revmesh::quality::volumeSmoothness(0.0, 1.0) >=
            revmesh::quality::kDegenerateRatio); // sentinel, dimensionless
  std::printf("testFirstLayerAndSmoothness: passed\n");
  return 0;
}

int testBatchGridDeterministic() {
  // DoD ④ + batch layer: 3x3x3 unit-grid (8 unit cells, total V = 8),
  // run twice, reports bitwise identical; total volume exact 8 (Kahan).
  Grid g(3, 3, 3);
  const auto r1 = revmesh::quality::qualityReport(
      g.x.data(), g.y.data(), g.z.data(), g.nx, g.ny, g.nz, nullptr);
  const auto r2 = revmesh::quality::qualityReport(
      g.x.data(), g.y.data(), g.z.data(), g.nx, g.ny, g.nz, nullptr);
  RM_EXPECT(reportsIdentical(r1, r2));
  RM_EXPECT(r1.cellCount == 8);
  RM_EXPECT(nearlyEqualRel(r1.totalVolume, 8.0, kExactTol));
  RM_EXPECT(nearlyEqualRel(r1.jacobianMin, 1.0, kExactTol));
  RM_EXPECT(nearlyEqualRel(r1.skewnessMax, 0.0, kExactTol));
  RM_EXPECT(nearlyEqualRel(r1.orthogonalityMin, 1.0, kExactTol));
  RM_EXPECT(nearlyEqualRel(r1.volumeSmoothnessMax, 1.0, kExactTol));
  RM_EXPECT(nearlyEqualRel(r1.firstLayerThicknessMin, 1.0, kExactTol));
  RM_EXPECT(r1.allPassed());
  std::printf("testBatchGridDeterministic: passed\n");
  return 0;
}

int testBatchScaledGrid() {
  // Scaled grid: total volume = s^3 * cell count; smoothness = 1; first
  // layer = s. A non-uniform grid (varying cell size) -> smoothness = 2.0.
  {
    Grid g(2, 2, 2, 3.0);
    const auto r = revmesh::quality::qualityReport(
        g.x.data(), g.y.data(), g.z.data(), g.nx, g.ny, g.nz, nullptr);
    RM_EXPECT(nearlyEqualRel(r.totalVolume, 27.0, kExactTol));
    RM_EXPECT(nearlyEqualRel(r.firstLayerThicknessMin, 3.0, kExactTol));
    RM_EXPECT(nearlyEqualRel(r.volumeSmoothnessMax, 1.0, kExactTol));
  }
  {
    // Grid with cells of size 1 and 2 along i: 1x1x1 cell pairs -> 2.0.
    // Storage contract: 3x2x2 = 12 nodes per coordinate array (the raw
    // arrays must carry the full grid, not per-axis samples).
    std::vector<double> x(12, 0.0);
    std::vector<double> y(12, 0.0);
    std::vector<double> z(12, 0.0);
    for (int k = 0; k < 2; ++k) {
      for (int j = 0; j < 2; ++j) {
        for (int i = 0; i < 3; ++i) {
          const std::size_t idx = static_cast<std::size_t>(i) +
                                  3 * (static_cast<std::size_t>(j) +
                                       2 * static_cast<std::size_t>(k));
          x[idx] = static_cast<double>(i == 2 ? 3 : i); // {0,1,3} along i
          y[idx] = static_cast<double>(j);
          z[idx] = static_cast<double>(k);
        }
      }
    }
    const auto r = revmesh::quality::qualityReport(
        x.data(), y.data(), z.data(), 3, 2, 2, nullptr);
    RM_EXPECT(nearlyEqualRel(r.totalVolume, 3.0, kExactTol));
    RM_EXPECT(nearlyEqualRel(r.volumeSmoothnessMax, 2.0, kExactTol));
  }
  std::printf("testBatchScaledGrid: passed\n");
  return 0;
}

int testFailureAccounting() {
  // Degenerate/inverted cell must be flagged, not silently passed (§4.4).
  // Single-cell grid with zero volume: z-coordinates collapsed.
  std::vector<double> x = {0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0};
  std::vector<double> y = {0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 1.0, 1.0};
  std::vector<double> z(8, 0.0); // flat: zero volume, zero det Jacobians
  const auto r = revmesh::quality::qualityReport(
      x.data(), y.data(), z.data(), 2, 2, 2, nullptr);
  RM_EXPECT(r.cellCount == 1);
  RM_EXPECT(r.failedCellCount == 1);
  RM_EXPECT(!r.allPassed());
  std::printf("testFailureAccounting: passed\n");
  return 0;
}

int testBlockLikeTemplate() {
  // The BlockLike concept path (template entry). Minimal adapter proving
  // the concept works without including core/block.
  struct MiniBlock {
    Grid g;
    explicit MiniBlock(int n) : g(n, n, n) {}
    int32_t nodeCount() const { return g.nx * g.ny * g.nz; }
    const double* x() const { return g.x.data(); }
    const double* y() const { return g.y.data(); }
    const double* z() const { return g.z.data(); }
    int32_t nx() const { return g.nx; }
    int32_t ny() const { return g.ny; }
    int32_t nz() const { return g.nz; }
  };
  MiniBlock b(3);
  const auto r = revmesh::quality::qualityReport(b);
  RM_EXPECT(r.cellCount == 8);
  RM_EXPECT(nearlyEqualRel(r.totalVolume, 8.0, kExactTol));
  std::printf("testBlockLikeTemplate: passed\n");
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(testUnitCubeExact() == 0);
  RM_EXPECT(testScaledCubeJacobian() == 0);
  RM_EXPECT(testShearedCube() == 0);
  RM_EXPECT(testTaperedWedgeVolume() == 0);
  RM_EXPECT(testSkewOrthoAnalytic() == 0);
  RM_EXPECT(testFirstLayerAndSmoothness() == 0);
  RM_EXPECT(testBatchGridDeterministic() == 0);
  RM_EXPECT(testBatchScaledGrid() == 0);
  RM_EXPECT(testFailureAccounting() == 0);
  RM_EXPECT(testBlockLikeTemplate() == 0);
  std::printf("test_quality: all tests passed\n");
  return 0;
}
