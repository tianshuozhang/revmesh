// RevMesh L1 stage — pole_core implementation (§3.2a option A prototype).
// See core/stages/pole_core.hpp for the scheme and the phase-2 input
// contract (z-indexed surface polyline instead of a Profile: the L0
// Profile class enforces the phase-1 r > 0 constraint).
#include "core/stages/pole_core.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace revmesh {
namespace stages {

namespace {

/// Two-pi constant (theta_k = 2*pi*k/N_theta, S2.4). [rad]
constexpr double kTwoPi = 6.283185307179586476925286766559;

/// Minimum circumferential node count (a closed ring needs >= 3 nodes
/// to bound a nonzero cell angle). [dimensionless]
constexpr int32_t kMinNTheta = 3;

/// Minimum radial cell layer count per block. [dimensionless]
constexpr int32_t kMinLayers = 1;

/// Degeneracy tolerance: a face is "collapsed" when both of its
/// triangulations have (squared) cross-product norm below this. Pole
/// faces are EXACTLY zero-area by construction (nodes coincident at
/// the pole point, or collinear on the axis), so this only needs to
/// separate exact-zero from real geometry. [m^4] (squared area norm)
constexpr double kCollapsedAreaSqTol = 1e-24;

/// Interpolate the surface radius at z over the strictly-increasing
/// zSurf table (linear; exact for piecewise-linear profiles F1/F2).
/// \param zSurf Strictly increasing z-coordinates [m]
/// \param rSurf Surface radii at those z [m]
/// \param z Query z, clamped to the table range [m]
/// \returns Linearly interpolated r_s(z) [m]
/// \pre zSurf.size() == rSurf.size() >= 2
double surfaceRadiusAt(const std::vector<double>& zSurf,
                       const std::vector<double>& rSurf, double z) {
  if (z <= zSurf.front()) {
    return rSurf.front();
  }
  if (z >= zSurf.back()) {
    return rSurf.back();
  }
  const auto it = std::lower_bound(zSurf.begin(), zSurf.end(), z);
  const std::size_t hi =
      static_cast<std::size_t>(it - zSurf.begin()); // >= 1 here
  const std::size_t lo = hi - 1;
  const double z0 = zSurf[lo]; // [m]
  const double z1 = zSurf[hi]; // [m]
  const double denom = z1 - z0; // [m], > 0
  const double t = (z - z0) / denom; // dimensionless in [0,1)
  return rSurf[lo] + t * (rSurf[hi] - rSurf[lo]); // [m]
}

/// Validate a strictly-increasing table (NaN fails the > test too).
/// \param table coordinate table [m]
/// \param minCount minimum entry count
/// \returns true iff the table is usable (true predicate, §4.6.5)
bool validIncreasing(const std::vector<double>& table,
                     std::size_t minCount) {
  if (table.size() < minCount) {
    return false;
  }
  for (std::size_t s = 1; s < table.size(); ++s) {
    if (!(table[s] > table[s - 1])) {
      return false;
    }
  }
  return true;
}

/// Whether a quad face (n0,n1,n2,n3, in face order) has zero area:
/// BOTH triangles (n0,n1,n2) and (n0,n2,n3) must have (squared)
/// cross-product norm below the tolerance. This catches both
/// degeneracy flavors exactly: all-coincident nodes (pole point) and
/// collinear nodes along the axis (the j-min wedge face is a line
/// segment on the axis — zero area, NONZERO span, so a span test
/// would miss it; the area test is the correct invariant).
/// \param x face node x-coordinates, 4 entries [m]
/// \param y face node y-coordinates, 4 entries [m]
/// \param z face node z-coordinates, 4 entries [m]
/// \returns true iff the face is collapsed (true predicate, §4.6.5)
bool faceCollapsed(const double x[4], const double y[4],
                   const double z[4]) {
  for (int t = 0; t < 2; ++t) {
    // triangle (n0, n1+t, n2+t): n0=0, then (1,2) or (2,3)
    const int b = 1 + t;
    const int c = 2 + t;
    const double e1[3] = {x[b] - x[0], y[b] - y[0], z[b] - z[0]}; // [m]
    const double e2[3] = {x[c] - x[0], y[c] - y[0], z[c] - z[0]}; // [m]
    const double cr[3] = {e1[1] * e2[2] - e1[2] * e2[1],
                          e1[2] * e2[0] - e1[0] * e2[2],
                          e1[0] * e2[1] - e1[1] * e2[0]}; // [m^2]
    const double crSq = cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2];
    if (crSq > kCollapsedAreaSqTol) {
      return false; // real area in this triangle -> not collapsed
    }
  }
  return true;
}

/// Classify the degenerate cells of a filled pole block: a cell is an
/// axis wedge iff its j-min face is collapsed (all four j-min nodes
/// coincident on the axis), a pole point iff its i-min or i-max face
/// is collapsed (whole cross-section shrunk to the axis point).
/// \param blk filled block (j-min layer possibly on the axis)
/// \param jMinOnAxis whether j=0 is the collapsed pole layer
/// \returns explicit degenerate accounting (§3.2a)
PoleCoreCounts countDegenerates(const block::Block& blk, bool jMinOnAxis) {
  PoleCoreCounts c;
  c.totalCells = blk.cellCount();
  const int32_t ni = blk.grid().extent(0);
  const int32_t nj = blk.grid().extent(1);
  const int32_t nk = blk.grid().extent(2);
  const int32_t cellNk = blk.grid().cellExtent(2); // == nk (periodic K)
  for (int32_t i = 0; i + 1 < ni; ++i) {
    for (int32_t j = 0; j + 1 < nj; ++j) {
      for (int32_t k = 0; k < cellNk; ++k) {
        const int32_t kp = (k + 1) % nk;
        bool axisWedge = false;
        if (jMinOnAxis && j == 0) {
          // j-min face = nodes (i,0,k),(i,0,kp),(i+1,0,kp),(i+1,0,k):
          // collapsed iff all coincide (pole layer is exactly on the
          // axis, so this is an exact-zero test guarded by tolerance).
          double fx[4];
          double fy[4];
          double fz[4];
          const block::NodePoint a = blk.node(i, 0, k);
          const block::NodePoint b = blk.node(i, 0, kp);
          const block::NodePoint cc = blk.node(i + 1, 0, kp);
          const block::NodePoint d = blk.node(i + 1, 0, k);
          fx[0] = a.x;
          fy[0] = a.y;
          fz[0] = a.z;
          fx[1] = b.x;
          fy[1] = b.y;
          fz[1] = b.z;
          fx[2] = cc.x;
          fy[2] = cc.y;
          fz[2] = cc.z;
          fx[3] = d.x;
          fy[3] = d.y;
          fz[3] = d.z;
          axisWedge = faceCollapsed(fx, fy, fz);
        }
        bool polePoint = false;
        if (i == 0 || i + 2 == ni) {
          // i-min face = (i,j,k),(i,j,kp),(i,j+1,kp),(i,j+1,k) etc.
          const int32_t ii = (i == 0) ? 0 : i + 1;
          double fx[4];
          double fy[4];
          double fz[4];
          const block::NodePoint a = blk.node(ii, j, k);
          const block::NodePoint b = blk.node(ii, j, kp);
          const block::NodePoint cc = blk.node(ii, j + 1, kp);
          const block::NodePoint d = blk.node(ii, j + 1, k);
          fx[0] = a.x;
          fy[0] = a.y;
          fz[0] = a.z;
          fx[1] = b.x;
          fy[1] = b.y;
          fz[1] = b.z;
          fx[2] = cc.x;
          fy[2] = cc.y;
          fz[2] = cc.z;
          fx[3] = d.x;
          fy[3] = d.y;
          fz[3] = d.z;
          polePoint = faceCollapsed(fx, fy, fz);
        }
        if (axisWedge) {
          ++c.axisWedgeCount;
        }
        if (polePoint) {
          ++c.polePointCount;
        }
        if (!axisWedge && !polePoint) {
          ++c.hexCount;
        }
      }
    }
  }
  return c;
}

/// Fill one pole block: j = 0 collapsed onto the axis (if jMinOnAxis)
/// or j = 0 at rInner, j = nj-1 at rOuter; radius linear in j.
/// \param blk destination block (already sized, periodic K)
/// \param rInner inner radius per station (0 for the core pole layer)
/// \param rOuter outer radius per station [m]
/// \param zStations station z-coordinates [m]
/// \param cosT precomputed cos(theta_k) table [dimensionless]
/// \param sinT precomputed sin(theta_k) table [dimensionless]
/// \param jMinOnAxis whether the j=0 layer collapses to the axis
void fillBlock(block::Block& blk, const std::vector<double>& rInner,
               const std::vector<double>& rOuter,
               const std::vector<double>& zStations,
               const std::vector<double>& cosT,
               const std::vector<double>& sinT, bool jMinOnAxis) {
  const int32_t ni = blk.grid().extent(0);
  const int32_t nj = blk.grid().extent(1);
  const int32_t nk = blk.grid().extent(2);
  for (int32_t i = 0; i < ni; ++i) {
    const std::size_t iu = static_cast<std::size_t>(i);
    const double z = zStations[iu];            // [m]
    const double ri = rInner[iu];              // [m]
    const double ro = rOuter[iu];              // [m]
    for (int32_t j = 0; j < nj; ++j) {
      // dimensionless j-fraction in [0, 1]
      const double s =
          static_cast<double>(j) / static_cast<double>(nj - 1);
      const double rad = ri + (ro - ri) * s; // [m]
      if (jMinOnAxis && j == 0) {
        // pole collapse: the whole j=0 layer sits exactly on the axis
        // (0, 0, z) for every k — the §3.2a "允许楔形单元并显式计数"
        // construction. All k nodes are COINCIDENT (degenerate nodes),
        // which the K-periodic modulo indexing supports natively.
        for (int32_t k = 0; k < nk; ++k) {
          blk.setNode(i, j, k, 0.0, 0.0, z);
        }
      } else {
        for (int32_t k = 0; k < nk; ++k) {
          const std::size_t ku = static_cast<std::size_t>(k);
          blk.setNode(i, j, k, rad * cosT[ku], rad * sinT[ku], z);
        }
      }
    }
  }
}

} // namespace

PoleCoreResult poleCoreMesh(const PoleCoreInput& in) {
  PoleCoreResult out;
  if (!validIncreasing(in.zSurf, 2) ||
      in.rSurf.size() != in.zSurf.size() || in.nTheta < kMinNTheta ||
      !(in.coreFraction > 0.0) || !(in.coreFraction < 1.0) ||
      in.nCoreLayers < kMinLayers || in.nOuterLayers < kMinLayers ||
      !validIncreasing(in.zStations, 2)) {
    out.status = PoleCoreResult::Status::kInvalidArgument;
    return out;
  }
  // rSurf: finite, non-negative, at least one strictly positive
  // (NaN fails the comparisons).
  bool anyPositive = false;
  for (double r : in.rSurf) {
    if (!(r >= 0.0)) {
      out.status = PoleCoreResult::Status::kInvalidArgument;
      return out;
    }
    if (r > 0.0) {
      anyPositive = true;
    }
  }
  if (!anyPositive) {
    out.status = PoleCoreResult::Status::kInvalidArgument;
    return out;
  }
  // zStations inside the surface z-range.
  if (in.zStations.front() < in.zSurf.front() ||
      in.zStations.back() > in.zSurf.back()) {
    out.status = PoleCoreResult::Status::kInvalidArgument;
    return out;
  }

  // ---- Extents + block allocation (one-time, §4.6.3.5) --------------------
  const int32_t ni = static_cast<int32_t>(in.zStations.size());
  const int32_t nk = in.nTheta;
  const int32_t njCore = in.nCoreLayers + 1;
  const int32_t njOuter = in.nOuterLayers + 1;
  out.core = block::Block(ni, njCore, nk, /*perI=*/false, /*perJ=*/false,
                          /*perK=*/true);
  out.outer = block::Block(ni, njOuter, nk, /*perI=*/false, /*perJ=*/false,
                           /*perK=*/true);

  // ---- Precomputed tables (allocation outside the fill loops) ------------
  std::vector<double> cosT(static_cast<std::size_t>(nk)); // dimensionless
  std::vector<double> sinT(static_cast<std::size_t>(nk)); // dimensionless
  const double dTheta = kTwoPi / static_cast<double>(nk); // [rad]
  for (int32_t k = 0; k < nk; ++k) {
    const double theta = dTheta * static_cast<double>(k); // [rad]
    const std::size_t ku = static_cast<std::size_t>(k);
    cosT[ku] = std::cos(theta);
    sinT[ku] = std::sin(theta);
  }
  // Per-station radii (r_s and the core split) — one pass, no in-loop
  // allocation afterwards.
  const std::size_t niu = in.zStations.size();
  std::vector<double> rSurfAt(niu);  // [m] body surface radius r_s(z_i)
  std::vector<double> rCoreAt(niu);  // [m] core edge f * r_s(z_i)
  for (std::size_t i = 0; i < niu; ++i) {
    rSurfAt[i] = surfaceRadiusAt(in.zSurf, in.rSurf, in.zStations[i]);
    rCoreAt[i] = in.coreFraction * rSurfAt[i];
  }

  // ---- Node fills --------------------------------------------------------
  // ① core: j=0 on the axis (pole collapse), j=njCore-1 at rCoreAt.
  fillBlock(out.core, std::vector<double>(niu, 0.0), rCoreAt,
            in.zStations, cosT, sinT, /*jMinOnAxis=*/true);
  // ② outer: j=0 at rCoreAt (shared interface, same coordinates),
  // j=njOuter-1 on the body surface.
  fillBlock(out.outer, rCoreAt, rSurfAt, in.zStations, cosT, sinT,
            /*jMinOnAxis=*/false);

  // ---- Explicit degenerate accounting (§3.2a / P3) -----------------------
  out.coreCounts = countDegenerates(out.core, /*jMinOnAxis=*/true);
  out.outerCounts = countDegenerates(out.outer, /*jMinOnAxis=*/false);
  out.totalCounts.totalCells =
      out.coreCounts.totalCells + out.outerCounts.totalCells;
  out.totalCounts.hexCount =
      out.coreCounts.hexCount + out.outerCounts.hexCount;
  out.totalCounts.axisWedgeCount =
      out.coreCounts.axisWedgeCount + out.outerCounts.axisWedgeCount;
  out.totalCounts.polePointCount =
      out.coreCounts.polePointCount + out.outerCounts.polePointCount;

  out.status = PoleCoreResult::Status::kOk;
  return out;
}

} // namespace stages
} // namespace revmesh
