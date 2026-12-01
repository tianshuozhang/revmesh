// RevMesh L1 stage — smooth implementation (SPEC S3.1–S3.3, TP-10).
// See core/stages/smooth.hpp for the system, discretization and boundary
// rationale (cofactor combinations, multicolor separation proof).
#include "core/stages/smooth.hpp"

#include <algorithm>
#include <cstddef>
#include <vector>

namespace revmesh {
namespace stages {

namespace {

/// Minimum color count: the 18-point TTM stencil neighbor offsets have
/// weighted (i + 2j + 3k) values ±1..±5, so >= 6 colors are required to
/// separate every stencil-neighbor pair. [dimensionless]
constexpr int32_t kMinColors = 6;

/// Denominator guard for the Gauss-Seidel solve (§4.6.3.2: division only
/// after the denominator-lower-bound check). The sum of cofactors is the
/// trace of the cofactor matrix — strictly positive on a nondegenerate
/// mapping — so the guard only rejects degenerate metrics explicitly
/// (no silent pass-through of garbage). [dimensionless]
constexpr double kMinDenom = 1e-300;

/// Iteration bound (also bounds the history reservation). [dimensionless]
constexpr int32_t kMaxIterBound = 10000;

/// Largest axis extent of the all-node bounding box — the domain scale of
/// the S3.2 convergence criterion. [m]
double domainScaleOf(const block::Block& blk) {
  auto axisExtent = [](const std::vector<double>& v) {
    if (v.empty()) {
      return 0.0;
    }
    const auto mm = std::minmax_element(v.begin(), v.end());
    return *mm.second - *mm.first; // [m]
  };
  const double ex = axisExtent(blk.coordsX()); // [m]
  const double ey = axisExtent(blk.coordsY()); // [m]
  const double ez = axisExtent(blk.coordsZ()); // [m]
  return std::max(ex, std::max(ey, ez));       // [m]
}

/// One component of a node, c = 0/1/2 -> x/y/z. [m]
inline double comp(const block::NodePoint& p, int c) {
  return c == 0 ? p.x : (c == 1 ? p.y : p.z);
}

} // namespace

SmoothResult smoothBlock(const SmoothInput& in) {
  SmoothResult res;
  const block::Block& blk = in.block;
  const int32_t ni = blk.grid().extent(0); // dimensionless
  const int32_t nj = blk.grid().extent(1); // dimensionless
  const int32_t nk = blk.grid().extent(2); // dimensionless
  const bool perI = blk.grid().periodic(0); // I periodicity (unused by M2 blocks)
  const bool perJ = blk.grid().periodic(1); // J periodicity (unused by M2 blocks)
  const bool perK = blk.grid().periodic(2); // K periodic (sweep blocks)

  if (in.maxIter < 1 || in.maxIter > kMaxIterBound ||
      !(in.convergeTol > 0.0) || in.nColors < kMinColors || ni < 2 ||
      nj < 2 || nk < 2 || (perI && ni < 3) || (perJ && nj < 3) ||
      (perK && nk < 3)) {
    res.status = SmoothResult::Status::kInvalidArgument;
    return res;
  }

  res.domainScale = domainScaleOf(blk);
  if (!(res.domainScale > 0.0)) {
    res.status = SmoothResult::Status::kInvalidArgument;
    return res;
  }
  const double tol = in.convergeTol * res.domainScale; // [m]

  // ---- Preallocation (§4.6.3.5: no allocation inside the loop) ---------
  // Interior extents: non-periodic dims have faces at 0/n-1 (Dirichlet,
  // S3.3); periodic dims have no faces — every plane is interior and the
  // stencil wraps modulo through IndexGrid::flat().
  const int32_t iLo = perI ? 0 : 1;
  const int32_t iHi = perI ? ni - 1 : ni - 2;
  const int32_t jLo = perJ ? 0 : 1;
  const int32_t jHi = perJ ? nj - 1 : nj - 2;
  const int32_t kLo = perK ? 0 : 1;
  const int32_t kHi = perK ? nk - 1 : nk - 2;

  const std::size_t nn = static_cast<std::size_t>(blk.nodeCount());
  // Metric coefficient planes, one entry per node, recomputed each
  // iteration (TTM standard practice, S3.2).
  std::vector<double> axx(nn), ayy(nn), azz(nn);        // a_xi/a_eta/a_zeta
  std::vector<double> bxy(nn), bxz(nn), byz(nn);        // cross cofactors

  // Color-partitioned interior node lists (flat ids), built once.
  std::vector<std::vector<int64_t>> colorNodes(
      static_cast<std::size_t>(in.nColors));
  std::size_t interiorCount = 0;
  {
    const std::size_t perColor =
        nn / static_cast<std::size_t>(in.nColors) + 1u;
    for (auto& c : colorNodes) {
      c.reserve(perColor);
    }
    for (int32_t i = iLo; i <= iHi; ++i) {
      for (int32_t j = jLo; j <= jHi; ++j) {
        for (int32_t k = kLo; k <= kHi; ++k) {
          // Weighted coloring; int64 arithmetic avoids the (theoretical)
          // int32 overflow of 3*k; indices are non-negative.
          const int64_t weighted =
              static_cast<int64_t>(i) + 2 * static_cast<int64_t>(j) +
              3 * static_cast<int64_t>(k);
          const int64_t colorId = weighted % in.nColors;
          colorNodes[static_cast<std::size_t>(colorId)].push_back(
              blk.grid().flat(i, j, k));
          ++interiorCount;
        }
      }
    }
  }

  if (interiorCount == 0) {
    // Boundary-only block (ni or nj == 2): nothing to update.
    res.status = SmoothResult::Status::kOk;
    res.converged = true;
    res.iterations = 0;
    res.finalMaxDelta = 0.0;
    return res;
  }
  res.maxDeltaHistory.reserve(static_cast<std::size_t>(in.maxIter));

  // ---- Multicolor Gauss-Seidel iterations -----------------------------
  for (int32_t iter = 0; iter < in.maxIter; ++iter) {
    // 1. Metric coefficients: cofactor combinations of the covariant
    //    metrics g_ab = x_a · x_b, first differences of neighboring
    //    node coordinates (central in each computational direction).
    for (int32_t i = iLo; i <= iHi; ++i) {
      for (int32_t j = jLo; j <= jHi; ++j) {
        for (int32_t k = kLo; k <= kHi; ++k) {
          const std::size_t n0 =
              static_cast<std::size_t>(blk.grid().flat(i, j, k));
          // Central-difference base vectors (periodic K wraps in flat()).
          const block::NodePoint pIp = blk.node(i + 1, j, k);
          const block::NodePoint pIm = blk.node(i - 1, j, k);
          const block::NodePoint pJp = blk.node(i, j + 1, k);
          const block::NodePoint pJm = blk.node(i, j - 1, k);
          const block::NodePoint pKp = blk.node(i, j, k + 1);
          const block::NodePoint pKm = blk.node(i, j, k - 1);
          double xi[3], et[3], ze[3]; // [m] per component
          for (int c = 0; c < 3; ++c) {
            xi[c] = comp(pIp, c) - comp(pIm, c); // x_xi  [m]
            et[c] = comp(pJp, c) - comp(pJm, c); // x_eta [m]
            ze[c] = comp(pKp, c) - comp(pKm, c); // x_zeta [m]
          }
          // Covariant metrics g_ab = x_a · x_b. [m^2]
          const double gxx = xi[0]*xi[0] + xi[1]*xi[1] + xi[2]*xi[2];
          const double gyy = et[0]*et[0] + et[1]*et[1] + et[2]*et[2];
          const double gzz = ze[0]*ze[0] + ze[1]*ze[1] + ze[2]*ze[2];
          const double gxy = xi[0]*et[0] + xi[1]*et[1] + xi[2]*et[2];
          const double gxz = xi[0]*ze[0] + xi[1]*ze[1] + xi[2]*ze[2];
          const double gyz = et[0]*ze[0] + et[1]*ze[1] + et[2]*ze[2];
          // Cofactor combinations (contravariant metrics x det g).
          axx[n0] = gyy * gzz - gyz * gyz;   // a_xi   [m^4]
          ayy[n0] = gxx * gzz - gxz * gxz;   // a_eta  [m^4]
          azz[n0] = gxx * gyy - gxy * gxy;   // a_zeta [m^4]
          bxy[n0] = gxz * gyz - gxy * gzz;   // b_xi-eta  [m^4]
          bxz[n0] = gxy * gyz - gxz * gyy;   // b_xi-zeta [m^4]
          byz[n0] = gxy * gxz - gxx * gyz;   // b_eta-zeta [m^4]
        }
      }
    }

    // 2. One multicolor sweep: per color an in-place Jacobi-style pass
    //    (nodes of one color never read each other — stencil separation).
    double maxDelta = 0.0; // [m]
    for (int32_t color = 0; color < in.nColors; ++color) {
      for (const int64_t f : colorNodes[static_cast<std::size_t>(color)]) {
        // Recover (i,j,k) from flat = i*nj*nk + j*nk + k (k fastest).
        const int32_t k = static_cast<int32_t>(f % nk);
        const int64_t ijRow = f / nk;
        const int32_t j = static_cast<int32_t>(ijRow % nj);
        const int32_t i = static_cast<int32_t>(ijRow / nj);
        const std::size_t n0 = static_cast<std::size_t>(f);

        const double aXi = axx[n0];   // [m^4]
        const double aEta = ayy[n0];  // [m^4]
        const double aZeta = azz[n0]; // [m^4]
        const double bXy = bxy[n0];   // [m^4]
        const double bXz = bxz[n0];   // [m^4]
        const double bYz = byz[n0];   // [m^4]
        const double denom = 2.0 * (aXi + aEta + aZeta); // [m^4]
        if (!(denom > kMinDenom) || !(aXi > 0.0) || !(aEta > 0.0) ||
            !(aZeta > 0.0)) {
          // Degenerate metric triple: skip this node this pass (explicit
          // refusal, §4.6.3.2 — no silent divide-by-garbage).
          continue;
        }

        // Neighbor gathers (periodic K wraps inside flat()/node()).
        const block::NodePoint pC = blk.node(i, j, k);
        const block::NodePoint pIp = blk.node(i + 1, j, k);
        const block::NodePoint pIm = blk.node(i - 1, j, k);
        const block::NodePoint pJp = blk.node(i, j + 1, k);
        const block::NodePoint pJm = blk.node(i, j - 1, k);
        const block::NodePoint pKp = blk.node(i, j, k + 1);
        const block::NodePoint pKm = blk.node(i, j, k - 1);
        const block::NodePoint pIpJp = blk.node(i + 1, j + 1, k);
        const block::NodePoint pIpJm = blk.node(i + 1, j - 1, k);
        const block::NodePoint pImJp = blk.node(i - 1, j + 1, k);
        const block::NodePoint pImJm = blk.node(i - 1, j - 1, k);
        const block::NodePoint pIpKp = blk.node(i + 1, j, k + 1);
        const block::NodePoint pIpKm = blk.node(i + 1, j, k - 1);
        const block::NodePoint pImKp = blk.node(i - 1, j, k + 1);
        const block::NodePoint pImKm = blk.node(i - 1, j, k - 1);
        const block::NodePoint pJpKp = blk.node(i, j + 1, k + 1);
        const block::NodePoint pJpKm = blk.node(i, j + 1, k - 1);
        const block::NodePoint pJmKp = blk.node(i, j - 1, k + 1);
        const block::NodePoint pJmKm = blk.node(i, j - 1, k - 1);

        double newX = 0.0, newY = 0.0, newZ = 0.0; // [m]
        for (int c = 0; c < 3; ++c) {
          // Right-hand side: axis terms with neighbor sums, mixed terms
          // with the 4-point mixed second difference times b/2.
          const double num =
              aXi * (comp(pIp, c) + comp(pIm, c)) +
              aEta * (comp(pJp, c) + comp(pJm, c)) +
              aZeta * (comp(pKp, c) + comp(pKm, c)) +
              0.5 * bXy * (comp(pIpJp, c) - comp(pIpJm, c) -
                           comp(pImJp, c) + comp(pImJm, c)) +
              0.5 * bXz * (comp(pIpKp, c) - comp(pIpKm, c) -
                           comp(pImKp, c) + comp(pImKm, c)) +
              0.5 * bYz * (comp(pJpKp, c) - comp(pJpKm, c) -
                           comp(pJmKp, c) + comp(pJmKm, c)); // [m^5]
          const double nv = num / denom; // [m]
          if (c == 0) {
            newX = nv;
          } else if (c == 1) {
            newY = nv;
          } else {
            newZ = nv;
          }
        }

        // Convergence metric: max |new - old| over the three components.
        const double dx = std::abs(newX - pC.x); // [m]
        const double dy = std::abs(newY - pC.y); // [m]
        const double dz = std::abs(newZ - pC.z); // [m]
        maxDelta = std::max(maxDelta, std::max(dx, std::max(dy, dz)));

        // In-place update (Gauss-Seidel across colors).
        in.block.setNode(i, j, k, newX, newY, newZ);
      }
    }

    res.maxDeltaHistory.push_back(maxDelta); // [m]
    res.finalMaxDelta = maxDelta;           // [m]
    if (maxDelta <= tol) {
      res.converged = true;
      break;
    }
  }

  res.status = SmoothResult::Status::kOk;
  res.iterations = static_cast<int32_t>(res.maxDeltaHistory.size());
  return res;
}

} // namespace stages
} // namespace revmesh
