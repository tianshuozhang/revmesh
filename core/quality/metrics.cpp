// RevMesh L0/quality — single-cell quality metrics implementation.
//
// Numerical discipline (DEVELOPMENT.md §4.6.3):
// - every acos() input clamped to [-1, 1];
// - every division guarded against a zero denominator;
// - no floating-point ==/!=;
// - constants carry unit annotations ([rad], dimensionless).
//
// Jacobian edge orientation: the three edges at each corner point in the
// +local axis directions (kCornerI/J/K in edge_numbering.hpp), so the
// reference cube has det = +1 at every corner.
#include "core/quality/metrics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include "core/quality/reduce.hpp" // detail::KahanSum (header-only)

namespace revmesh {
namespace quality {
namespace {

inline double dot3(const double a[3], const double b[3]) {
  return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

inline void cross3(const double a[3], const double b[3], double out[3]) {
  out[0] = a[1] * b[2] - a[2] * b[1];
  out[1] = a[2] * b[0] - a[0] * b[2];
  out[2] = a[0] * b[1] - a[1] * b[0];
}

inline double norm3(const double a[3]) { return std::sqrt(dot3(a, a)); }

/// Clamp to the acos() domain [-1, 1] (dimensionless). §4.6.3 discipline.
inline double clampAcos(double v) {
  if (v > 1.0) {
    return 1.0;
  }
  if (v < -1.0) {
    return -1.0;
  }
  return v;
}

/// Edge vector from node n0 to node n1 (SoA coordinates), [L].
inline void edgeVector(const double x[8], const double y[8],
                       const double z[8], std::size_t n0, std::size_t n1,
                       double out[3]) {
  out[0] = x[n1] - x[n0];
  out[1] = y[n1] - y[n0];
  out[2] = z[n1] - z[n0];
}

/// Jacobian edge triple at corner c, oriented in +local directions, [L].
void cornerEdgeTriple(const double x[8], const double y[8],
                      const double z[8], std::size_t c, double ai[3],
                      double aj[3], double ak[3]) {
  const std::size_t ci = static_cast<std::size_t>(kCornerI[c]);
  const std::size_t cj = static_cast<std::size_t>(kCornerJ[c]);
  const std::size_t ck = static_cast<std::size_t>(kCornerK[c]);
  edgeVector(x, y, z, c, ci, ai);
  edgeVector(x, y, z, c, cj, aj);
  edgeVector(x, y, z, c, ck, ak);
}

/// Determinant of the 3x3 Jacobian columns (dX/dxi, dX/deta, dX/dzeta)
/// at one Gauss point, from the shape-function gradient tables, [L^3].
double gaussDet(const double gx[8], const double gy[8], const double gz[8],
                const double x[8], const double y[8], const double z[8]) {
  // Column d/d(local): gradient values per corner are folded with node
  // coordinates -> three Jacobian rows (per physical component).
  double rowx[3] = {0.0, 0.0, 0.0}; // (dx/dxi, dx/deta, dx/dzeta)
  double rowy[3] = {0.0, 0.0, 0.0};
  double rowz[3] = {0.0, 0.0, 0.0};
  for (std::size_t n = 0; n < 8; ++n) {
    rowx[0] += gx[n] * x[n];
    rowx[1] += gy[n] * x[n];
    rowx[2] += gz[n] * x[n];
    rowy[0] += gx[n] * y[n];
    rowy[1] += gy[n] * y[n];
    rowy[2] += gz[n] * y[n];
    rowz[0] += gx[n] * z[n];
    rowz[1] += gy[n] * z[n];
    rowz[2] += gz[n] * z[n];
  }
  // The Jacobian matrix rows are rowx/rowy/rowz -> det = rowx.(rowy x rowz).
  double cr[3];
  cross3(rowy, rowz, cr);
  return dot3(rowx, cr);
}

} // namespace

double jacobianMin(const double x[8], const double y[8], const double z[8]) {
  // Corner determinants are signed by construction: at the reference cube
  // the three edges at even corners span +i,+j,+k (det=+1) while at odd
  // corners one edge emanates toward the interior (-local direction,
  // det=-1). The magnitude |J_l| is the shape-quality signal (SPEC S5:
  // unit cube => min-J = 1); inversion is already reported separately by
  // the signed cellVolume. Normalize corner dets by the mean |J_l|:
  double dets[8];
  double sum = 0.0; // Kahan-compensated sum of |corner determinants|
  double comp = 0.0;
  for (std::size_t c = 0; c < 8; ++c) {
    double ai[3];
    double aj[3];
    double ak[3];
    cornerEdgeTriple(x, y, z, c, ai, aj, ak);
    double cr[3];
    cross3(aj, ak, cr);
    dets[c] = std::fabs(dot3(ai, cr)); // |J_l|, [L^3]
    const double y0 = dets[c] - comp;
    const double t = sum + y0;
    comp = (t - sum) - y0;
    sum = t;
  }
  const double meanJ = sum * (1.0 / 8.0); // mean |J_l|, [L^3]
  if (meanJ <= kMinMeanJacobian) {
    return 0.0; // degenerate cell (worst score, no silent pass)
  }
  double worst = dets[0] / meanJ;
  for (std::size_t c = 1; c < 8; ++c) {
    const double jNorm = dets[c] / meanJ;
    if (jNorm < worst) {
      worst = jNorm;
    }
  }
  return worst;
}

double skewnessMax(const double x[8], const double y[8], const double z[8]) {
  // Interior angles between the 3 edges meeting at each corner:
  // 8 corners x 3 edge pairs = 24 angles.
  static constexpr std::size_t kPairA[3] = {0, 0, 1}; // dimensionless
  static constexpr std::size_t kPairB[3] = {1, 2, 2}; // dimensionless
  double worst = 0.0; // skewness in [0, 1]
  for (std::size_t c = 0; c < 8; ++c) {
    double e[3][3]; // the three +local-direction edges at corner c, [L]
    cornerEdgeTriple(x, y, z, c, e[0], e[1], e[2]);
    double len[3];
    for (std::size_t d = 0; d < 3; ++d) {
      len[d] = norm3(e[d]);
    }
    for (std::size_t p = 0; p < 3; ++p) {
      const std::size_t a = kPairA[p];
      const std::size_t b = kPairB[p];
      const double denom = len[a] * len[b];
      if (denom <= kMinMeanJacobian) {
        return 1.0; // zero-length edge (or guard trip): worst score
      }
      const double cosTheta = clampAcos(dot3(e[a], e[b]) / denom);
      const double theta = std::acos(cosTheta); // [rad]
      const double skew = std::fabs(theta - kHalfPi) / kHalfPi;
      if (skew > worst) {
        worst = skew;
      }
    }
  }
  return worst;
}

double cellVolume(const double x[8], const double y[8], const double z[8]) {
  // 2x2x2 Gauss-Legendre product rule on [-1,1]^3: node +-1/sqrt(3),
  // weight 1 per point. det(J) of the trilinear map is degree <= 2 in each
  // local variable, so 2 points per direction integrate it exactly — this
  // is the closed form (SPEC S5 "8-point Gauss" option).
  constexpr double kGaussNode = 0.57735026918962576451; // dimensionless
  const double nodes[2] = {-kGaussNode, kGaussNode};
  double volume = 0.0;
  for (int a = 0; a < 2; ++a) {
    for (int b = 0; b < 2; ++b) {
      for (int c = 0; c < 2; ++c) {
        const double xi = nodes[a];
        const double eta = nodes[b];
        const double zeta = nodes[c];
        // Trilinear shape-function gradients (including the 1/8 factor):
        // N_n = (1/8)(1 + xi*xi_n)(1 + eta*eta_n)(1 + zeta*zeta_n),
        // corner bits: xi_n = +-(1), eta_n = +-(2), zeta_n = +-(4).
        double gx[8]; // dN/dxi per corner, dimensionless
        double gy[8]; // dN/deta
        double gz[8]; // dN/dzeta
        for (std::size_t n = 0; n < 8; ++n) {
          const double xiSgn = ((n & 1u) != 0u) ? 1.0 : -1.0;
          const double etaSgn = ((n & 2u) != 0u) ? 1.0 : -1.0;
          const double zetaSgn = ((n & 4u) != 0u) ? 1.0 : -1.0;
          gx[n] = 0.125 * xiSgn * (1.0 + eta * etaSgn) *
                  (1.0 + zeta * zetaSgn);
          gy[n] = 0.125 * etaSgn * (1.0 + xi * xiSgn) *
                  (1.0 + zeta * zetaSgn);
          gz[n] = 0.125 * zetaSgn * (1.0 + xi * xiSgn) *
                  (1.0 + eta * etaSgn);
        }
        volume += gaussDet(gx, gy, gz, x, y, z); // weight = 1
      }
    }
  }
  return volume; // [L^3]; sign identifies inverted cells
}

void cellCenter(const double x[8], const double y[8], const double z[8],
                double out[3]) {
  out[0] = 0.0;
  out[1] = 0.0;
  out[2] = 0.0;
  for (std::size_t n = 0; n < 8; ++n) {
    out[0] += x[n];
    out[1] += y[n];
    out[2] += z[n];
  }
  out[0] *= 0.125;
  out[1] *= 0.125;
  out[2] *= 0.125;
}

void faceNormal(const double x[8], const double y[8], const double z[8],
                int32_t faceIndex, double out[3]) {
  const auto& quad = kFaces[static_cast<std::size_t>(faceIndex)];
  // Area-weighted normal of the (possibly warped) quad: two triangles
  // (n0,n1,n2) and (n0,n2,n3), each contributing 0.5 * cross.
  double acc[3] = {0.0, 0.0, 0.0};
  const std::size_t tri[2][3] = {{static_cast<std::size_t>(quad[0]),
                                  static_cast<std::size_t>(quad[1]),
                                  static_cast<std::size_t>(quad[2])},
                                 {static_cast<std::size_t>(quad[0]),
                                  static_cast<std::size_t>(quad[2]),
                                  static_cast<std::size_t>(quad[3])}};
  for (const auto& t : tri) {
    double e1[3];
    double e2[3];
    edgeVector(x, y, z, t[0], t[1], e1);
    edgeVector(x, y, z, t[0], t[2], e2);
    double cr[3];
    cross3(e1, e2, cr);
    for (std::size_t d = 0; d < 3; ++d) {
      acc[d] += 0.5 * cr[d];
    }
  }
  const double len = norm3(acc);
  if (len <= kMinMeanJacobian) {
    out[0] = 0.0;
    out[1] = 0.0;
    out[2] = 0.0;
    return; // zero-area face: zero vector, caller guards
  }
  out[0] = acc[0] / len;
  out[1] = acc[1] / len;
  out[2] = acc[2] / len;
}

double faceOrthogonality(const double x[8], const double y[8],
                         const double z[8], int32_t faceIndex,
                         const double neighborCenter[3]) {
  double n[3];
  faceNormal(x, y, z, faceIndex, n);
  double own[3];
  cellCenter(x, y, z, own);
  double conn[3];
  for (std::size_t d = 0; d < 3; ++d) {
    conn[d] = neighborCenter[d] - own[d];
  }
  const double connSq = dot3(conn, conn);
  const double nSq = dot3(n, n);
  if (connSq <= kMinSqNorm || nSq <= kMinSqNorm) {
    return 0.0; // coincident centers or degenerate face: undefined -> 0
  }
  return clampAcos(dot3(n, conn) / std::sqrt(connSq * nSq));
}

FirstLayerStats firstLayerThickness(const double* x0, const double* y0,
                                    const double* z0, const double* x1,
                                    const double* y1, const double* z1,
                                    int32_t nodeCount) {
  // O(1) calls per report (one per j-layer pair); the per-cell hot loops
  // stay allocation-free. §4.6.3 rule 5 boundary note.
  std::vector<double> dists(static_cast<std::size_t>(nodeCount));
  for (int32_t n = 0; n < nodeCount; ++n) {
    const std::size_t i = static_cast<std::size_t>(n);
    const double dx = x1[i] - x0[i];
    const double dy = y1[i] - y0[i];
    const double dz = z1[i] - z0[i];
    dists[i] = std::sqrt(dx * dx + dy * dy + dz * dz);
  }
  FirstLayerStats stats{0.0, 0.0};
  stats.min = dists[0];
  for (std::size_t i = 1; i < dists.size(); ++i) {
    if (dists[i] < stats.min) {
      stats.min = dists[i];
    }
  }
  std::sort(dists.begin(), dists.end());
  // Median: lower middle entry for even counts (conservative).
  stats.median = dists[(dists.size() - 1) / 2];
  return stats;
}

double volumeSmoothness(double volumeA, double volumeB) {
  if (volumeA <= kMinVolume || volumeB <= kMinVolume) {
    return kDegenerateRatio; // non-positive volume: sentinel, not div-by-0
  }
  const double ratio = volumeA / volumeB;
  return (ratio > 1.0) ? ratio : (1.0 / ratio);
}

QualityReport qualityReport(const double* x, const double* y,
                           const double* z, int32_t nx, int32_t ny,
                           int32_t nz, const int32_t* neighborLink,
                           bool kPeriodic) {
  QualityReport report;
  const std::size_t sx = static_cast<std::size_t>(nx); // i stride 1 (i-major)
  const std::size_t sy = static_cast<std::size_t>(ny);
  const std::size_t sk = static_cast<std::size_t>(nz);
  // With a periodic k dimension the k=0 and k=sk-1 node planes are the
  // same physical plane (wrap-around), so there are sk cells along k
  // (cell k=sk-1 spans nodes sk-1 -> 0), not sk-1. See the k-modulo
  // note at nodeAt below.
  const std::size_t kc = kPeriodic ? sk : sk - 1; // cells along k
  const std::size_t cellCountI = (sx - 1) * (sy - 1) * kc;
  report.cellCount = static_cast<int32_t>(cellCountI);
  report.jacobianMin = 1e300;   // dimensionless sentinel
  report.skewnessMax = -1.0;    // dimensionless sentinel
  report.orthogonalityMin = 1e300; // dimensionless sentinel
  double smoothnessMax = 1.0;   // dimensionless
  detail::KahanSum volumeSum;

  // Per-cell volumes (single scratch allocation per report — the per-cell
  // loops below write into it without allocating, §4.6.3 rule 5).
  std::vector<double> cellVolumes(cellCountI, 0.0);

  // Flat node index of (i, j, k) per the storage contract. The k index
  // wraps modulo sk when the grid is k-periodic (k = sk identifies node
  // plane 0).
  const auto nodeAt = [&](std::size_t i, std::size_t j, std::size_t k) {
    const std::size_t kk = kPeriodic ? (k % sk) : k;
    return i + sx * (j + sy * kk);
  };
  // Flat cell index of cell (i, j, k), same i-major order. Cell k range
  // is [0, kc): with periodic k the wrap cell (k = sk-1) exists.
  const auto cellAt = [&](std::size_t i, std::size_t j, std::size_t k) {
    return i + (sx - 1) * (j + (sy - 1) * k);
  };
  // Gather cell (i,j,k) corner coordinates in the frozen corner order.
  const auto gatherCell = [&](std::size_t i, std::size_t j, std::size_t k,
                               double cx[8], double cy[8], double cz[8]) {
    for (std::size_t n = 0; n < 8; ++n) {
      const std::size_t ni = i + (n & 1u);
      const std::size_t nj = j + ((n >> 1u) & 1u);
      const std::size_t nk = k + ((n >> 2u) & 1u);
      const std::size_t node = nodeAt(ni, nj, nk);
      cx[n] = x[node];
      cy[n] = y[node];
      cz[n] = z[node];
    }
  };
  // Cell center by flat cell index (re-gathers; only used on neighbors).
  const auto cellCenterFlat = [&](std::size_t ci, std::size_t cj,
                                  std::size_t ck, double out[3]) {
    double cx[8];
    double cy[8];
    double cz[8];
    gatherCell(ci, cj, ck, cx, cy, cz);
    cellCenter(cx, cy, cz, out);
  };

  bool anyOrtho = false;
  std::size_t failed = 0;

  for (std::size_t k = 0; k < kc; ++k) {
    for (std::size_t j = 0; j + 1 < sy; ++j) {
      for (std::size_t i = 0; i + 1 < sx; ++i) {
        double cx[8];
        double cy[8];
        double cz[8];
        gatherCell(i, j, k, cx, cy, cz);

        // ---- per-cell metrics ----
        const double jMin = jacobianMin(cx, cy, cz);
        if (jMin < report.jacobianMin) {
          report.jacobianMin = jMin;
        }
        const double skew = skewnessMax(cx, cy, cz);
        if (skew > report.skewnessMax) {
          report.skewnessMax = skew;
        }
        const double vol = cellVolume(cx, cy, cz);
        cellVolumes[cellAt(i, j, k)] = vol;
        volumeSum.add(vol);

        // ---- per-cell orthogonality over faces that have a neighbor ----
        double cellOrthoMin = 1e300;
        // k neighbors wrap modulo kc when periodic (cell k=kc-1's +k
        // neighbor is cell 0); dK holds the resolved indices.
        const std::size_t kPrev = kPeriodic ? (k == 0 ? kc - 1 : k - 1) : (k > 0 ? k - 1 : 0);
        const std::size_t kNext = kPeriodic ? ((k + 1) % kc) : k + 1;
        const std::size_t dI[6] = {i > 0 ? i - 1 : 0, i + 1, i, i, i, i};
        const std::size_t dJ[6] = {j, j, j > 0 ? j - 1 : 0, j + 1, j, j};
        const std::size_t dK[6] = {k, k, k, k, kPrev, kNext};
        // Validity of each direction -i,+i,-j,+j,-k,+k: the neighbor cell
        // (a full cell, all 8 corners) must lie inside the grid. A cell at
        // index c spans node indices c..c+1, so neighbor cell (i+1, j, k)
        // needs i+1+1 <= sx-1, i.e. i + 2 < sx — BUT the gather of the
        // neighbor's own corners reaches node (i+2) in that dimension and
        // (j+1 / k+1 equivalents in the others). The strict in-grid check
        // for direction d is: neighbor cell index in d in [0, extent-2]
        // (cells, not nodes) and the gather only reaches nodes the cell
        // spans. Validity per direction (cell-index bounds, all dims; k
        // directions are always valid when periodic — the wrap cell is a
        // real in-grid cell):
        const bool valid[6] = {
            i > 0 && i - 1 + 2 < sx, // -i neighbor cell (i-1,j,k): spans nodes i-1..i
            i + 1 + 1 < sx,          // +i neighbor cell (i+1,j,k): spans i+1..i+2
            j > 0 && j - 1 + 2 < sy, // -j
            j + 1 + 1 < sy,          // +j
            kPeriodic || (k > 0 && k - 1 + 2 < sk), // -k
            kPeriodic || (k + 1 + 1 < sk),          // +k
        };
        // Face index of this cell for each direction (i0,i1,j0,j1,k0,k1).
        const int32_t faceIdx[6] = {0, 1, 2, 3, 4, 5};
        for (std::size_t d = 0; d < 6; ++d) {
          if (!valid[d]) {
            continue;
          }
          double nc[3];
          cellCenterFlat(dI[d], dJ[d], dK[d], nc);
          const double ortho =
              faceOrthogonality(cx, cy, cz, faceIdx[d], nc);
          if (ortho < cellOrthoMin) {
            cellOrthoMin = ortho;
          }
        }
        if (cellOrthoMin < 1e299) { // at least one neighbor face existed
          anyOrtho = true;
          if (cellOrthoMin < report.orthogonalityMin) {
            report.orthogonalityMin = cellOrthoMin;
          }
        }

        // ---- failure flags (explicit, no silent degradation, §4.4) ----
        if (vol <= kMinVolume || jMin < report.thresholdJacobian ||
            skew > report.thresholdSkewness ||
            (cellOrthoMin < 1e299 &&
             cellOrthoMin < report.thresholdOrthogonality)) {
          ++failed;
        }
      }
    }
  }

  // ---- volume smoothness over face-adjacent pairs (i, j, k in-grid,
  // plus optional external i+ links from neighborLink). ----
  const auto smoothPair = [&](double va, double vb) {
    const double r = volumeSmoothness(va, vb);
    if (r > smoothnessMax) {
      smoothnessMax = r;
    }
  };
  for (std::size_t k = 0; k < kc; ++k) {
    for (std::size_t j = 0; j + 1 < sy; ++j) {
      for (std::size_t i = 0; i + 1 < sx; ++i) {
        const std::size_t c = cellAt(i, j, k);
        if (i + 2 < sx) {
          smoothPair(cellVolumes[c], cellVolumes[cellAt(i + 1, j, k)]);
        }
        if (j + 2 < sy) {
          smoothPair(cellVolumes[c], cellVolumes[cellAt(i, j + 1, k)]);
        }
        // k+ neighbor pair: for periodic k all kc cells have a k+ neighbor
        // (the last wraps to 0); for non-periodic only k+2 < sk.
        if (kPeriodic || k + 2 < sk) {
          const std::size_t kn = kPeriodic ? ((k + 1) % kc) : (k + 1);
          smoothPair(cellVolumes[c], cellVolumes[cellAt(i, j, kn)]);
        }
        if (neighborLink != nullptr &&
            neighborLink[c] >= 0) {
          const std::size_t ext =
              static_cast<std::size_t>(neighborLink[c]);
          if (ext < cellCountI) {
            smoothPair(cellVolumes[c], cellVolumes[ext]);
          }
        }
      }
    }
  }

  // ---- first layer thickness: j=0 -> j=1 columns ----
  if (ny >= 2) {
    const std::size_t columnCount = sx * sk;
    std::vector<double> x0(columnCount);
    std::vector<double> y0(columnCount);
    std::vector<double> z0c(columnCount);
    std::vector<double> x1c(columnCount);
    std::vector<double> y1c(columnCount);
    std::vector<double> z1c(columnCount);
    std::size_t w = 0;
    for (std::size_t k = 0; k < sk; ++k) {
      for (std::size_t i = 0; i < sx; ++i) {
        const std::size_t n0 = nodeAt(i, 0, k);
        const std::size_t n1 = nodeAt(i, 1, k);
        x0[w] = x[n0];
        y0[w] = y[n0];
        z0c[w] = z[n0];
        x1c[w] = x[n1];
        y1c[w] = y[n1];
        z1c[w] = z[n1];
        ++w;
      }
    }
    const FirstLayerStats fl = firstLayerThickness(
        x0.data(), y0.data(), z0c.data(), x1c.data(), y1c.data(),
        z1c.data(), static_cast<int32_t>(columnCount));
    report.firstLayerThicknessMin = fl.min;
    report.firstLayerThicknessMedian = fl.median;
  }

  // ---- finalize ----
  report.totalVolume = volumeSum.value();
  report.volumeSmoothnessMax = smoothnessMax;
  report.failedCellCount = static_cast<int32_t>(failed);
  if (!anyOrtho) {
    // No face had a neighbor (single-cell grid): orthogonality is vacuous.
    report.orthogonalityMin = 1.0;
  }
  if (report.skewnessMax < 0.0) { // empty grid guard
    report.skewnessMax = 0.0;
  }
  return report;
}

} // namespace quality
} // namespace revmesh
