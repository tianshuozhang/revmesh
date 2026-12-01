// RevMesh L1 stage — sweep implementation (SPEC S2.4).
// See core/stages/sweep.hpp for the layering rationale and the r_s(z)
// interpolation design (the refine() (segment,t) friction point).
#include "core/stages/sweep.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

namespace revmesh {
namespace stages {

namespace {

/// Two-pi constant (S2.4: theta_k = 2*pi*k/N_theta). [rad]
constexpr double kTwoPi = 6.283185307179586476925286766559;

/// Minimum circumferential node count (a closed ring needs >= 3 nodes to
/// bound a nonzero cell angle). [dimensionless]
constexpr int32_t kMinNTheta = 3;

/// Monotonicity tolerance for the z-indexed sample polyline: z must be
/// non-decreasing along the chain for r_s(z) to be well defined by
/// interpolation (block2d already rejects non-monotone paths; this is the
/// defensive re-check at the sweep boundary). [dimensionless relative]
constexpr double kZMonotoneTol = 1e-12;

/// Interpolate the surface radius at axial coordinate z over the z-sorted
/// sample polyline (zSamples strictly increasing, rSamples the radii).
/// \param zSamples Strictly increasing z-coordinates [m]
/// \param rSamples Surface radii at those z [m]
/// \param z Query z, clamped to [zSamples[0], zSamples.back()] [m]
/// \returns Linearly interpolated r_s(z) [m]
/// \pre zSamples.size() == rSamples.size() >= 2
double surfaceRadiusAt(const std::vector<double>& zSamples,
                       const std::vector<double>& rSamples, double z) {
  if (z <= zSamples.front()) {
    return rSamples.front();
  }
  if (z >= zSamples.back()) {
    return rSamples.back();
  }
  const auto it = std::lower_bound(zSamples.begin(), zSamples.end(), z);
  const std::size_t hi =
      static_cast<std::size_t>(it - zSamples.begin()); // >= 1 here
  const std::size_t lo = hi - 1;
  const double z0 = zSamples[lo];                     // [m]
  const double z1 = zSamples[hi];                     // [m]
  const double denom = z1 - z0;                       // [m], > 0
  const double t = (z - z0) / denom;                  // dimensionless in [0,1)
  return rSamples[lo] + t * (rSamples[hi] - rSamples[lo]); // [m]
}

/// Validate the strictly-increasing + count preconditions of a table.
/// \param table coordinate table [m]
/// \param minCount minimum entry count
/// \param strictlyIncreasingEnds also require back() > front()
/// \returns true iff the table is usable (true predicate, §4.6.5)
bool validTable(const std::vector<double>& table, std::size_t minCount,
                bool strictlyIncreasingEnds) {
  if (table.size() < minCount) {
    return false;
  }
  for (std::size_t s = 1; s < table.size(); ++s) {
    if (!(table[s] > table[s - 1])) {
      return false; // non-increasing (NaN also fails this) [m]
    }
  }
  if (strictlyIncreasingEnds) {
    return table.back() > table.front();
  }
  return true;
}

} // namespace

SweepResult sweepBlock(const SweepInput& in) {
  SweepResult out;
  if (in.profile.empty() || !(in.hSurface > 0.0) || !(in.rFar > 0.0) ||
      in.nTheta < kMinNTheta || !validTable(in.rNodes, 2, true) ||
      !validTable(in.zStations, 2, false)) {
    out.status = SweepResult::Status::kInvalidArgument;
    return out;
  }

  // ---- Surface sample polyline (the refine() friction resolution) -------
  // refine() walks the chain in order and emits each segment's interior
  // samples plus BOTH endpoints, so consecutive segments contribute their
  // shared joint point twice (refine of S segments = sum(n_s + 1) points
  // with S-1 duplicated joints). For the z-indexed interpolation we need a
  // strictly increasing z polyline: sort by z and drop duplicates.
  std::vector<profile::PointRZ> raw = in.profile.refine(in.hSurface);
  if (raw.size() < 2) {
    out.status = SweepResult::Status::kInvalidArgument;
    return out;
  }
  std::sort(raw.begin(), raw.end(), [](const profile::PointRZ& a,
                                       const profile::PointRZ& b) {
    return a.z < b.z;
  });
  std::vector<double> zSamples; // [m] strictly increasing
  std::vector<double> rSamples; // [m] surface radii at zSamples
  zSamples.reserve(raw.size());
  rSamples.reserve(raw.size());
  const double zTol = kZMonotoneTol * in.profile.scale(); // [m]
  for (const profile::PointRZ& p : raw) {
    if (!zSamples.empty() && p.z - zSamples.back() <= zTol) {
      continue; // duplicated joint (or degenerate z): keep the first sample
    }
    zSamples.push_back(p.z); // [m]
    rSamples.push_back(p.r); // [m]
  }
  if (zSamples.size() < 2) {
    out.status = SweepResult::Status::kInvalidArgument;
    return out;
  }

  // ---- Extents + block allocation (one-time, §4.6.3.5) ------------------
  const int32_t ni = static_cast<int32_t>(in.zStations.size()); // dimensionless
  const int32_t nj = static_cast<int32_t>(in.rNodes.size());    // dimensionless
  const int32_t nk = in.nTheta;                                 // dimensionless
  out.block = block::Block(ni, nj, nk, /*perI=*/false, /*perJ=*/false,
                           /*perK=*/true);
  block::Block& blk = out.block;

  // ---- Normalized radial distribution s_j -------------------------------
  // rNodes are absolute radii from the block2d layout (anchored at the body
  // max radius); sweep re-anchors them per station between r_s(z_i) and
  // rFar. s_0 = 0, s_{nj-1} = 1 exactly (rNodes.back() == rFar is NOT
  // required here — the normalization is shape-only).
  const double rNodeFirst = in.rNodes.front(); // [m]
  const double rNodeSpan = in.rNodes.back() - rNodeFirst; // [m], > 0
  // Precomputed s_j and theta_k tables (allocation outside the fill loop).
  std::vector<double> s(static_cast<std::size_t>(nj));    // dimensionless
  for (int32_t j = 0; j < nj; ++j) {
    const std::size_t ju = static_cast<std::size_t>(j);
    s[ju] = (in.rNodes[ju] - rNodeFirst) / rNodeSpan; // dimensionless
  }
  s[static_cast<std::size_t>(nj) - 1] = 1.0; // exact far-field endpoint
  std::vector<double> cosT(static_cast<std::size_t>(nk)); // dimensionless
  std::vector<double> sinT(static_cast<std::size_t>(nk)); // dimensionless
  const double dTheta = kTwoPi / static_cast<double>(nk); // [rad]
  for (int32_t k = 0; k < nk; ++k) {
    const double theta = dTheta * static_cast<double>(k); // [rad]
    const std::size_t ku = static_cast<std::size_t>(k);
    cosT[ku] = std::cos(theta);
    sinT[ku] = std::sin(theta);
  }

  // ---- Node fill (S2.4: zero allocation, pure writes) --------------------
  for (int32_t i = 0; i < ni; ++i) {
    const double z = in.zStations[static_cast<std::size_t>(i)]; // [m]
    const double rSurf =
        surfaceRadiusAt(zSamples, rSamples, z); // [m] r_s(z_i)
    const double span = in.rFar - rSurf;        // [m] radial extent at i
    for (int32_t j = 0; j < nj; ++j) {
      const double rad = rSurf + span * s[static_cast<std::size_t>(j)]; // [m]
      for (int32_t k = 0; k < nk; ++k) {
        blk.setNode(i, j, k, rad * cosT[static_cast<std::size_t>(k)],
                    rad * sinT[static_cast<std::size_t>(k)], z);
      }
    }
  }

  out.status = SweepResult::Status::kOk;
  return out;
}

} // namespace stages
} // namespace revmesh
