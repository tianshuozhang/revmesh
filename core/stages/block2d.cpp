// RevMesh L1 stage — block2d implementation (SPEC S2.1–S2.3).
// See core/stages/block2d.hpp for the layering rationale.
#include "core/stages/block2d.hpp"

#include <algorithm>
#include <cmath>

namespace revmesh {
namespace stages {

namespace {

/// Absolute tolerance for corner/station coincidence, scaled per
/// DEVELOPMENT §4.6.3.1 (abs_tol = 1e-12 * domain scale). [dimensionless
/// per unit scale]
constexpr double kStationTolPerScale = 1e-12;

/// Minimum station spacing (two stations closer than this are treated as
/// duplicates and merged; guards zero-thickness i-cells). [m]
constexpr double kMinStationGap = 1e-9;

/// Insert a station z into the (strictly increasing) table if it is not
/// already present within tol; duplicates within tol are dropped.
/// \param stations Strictly increasing station table [m]
/// \param z Candidate station [m]
/// \param tol Coincidence tolerance [m]
void insertStation(std::vector<double>& stations, double z, double tol) {
  const auto it = std::lower_bound(stations.begin(), stations.end(), z);
  const std::size_t idx = static_cast<std::size_t>(it - stations.begin());
  if (idx > 0) {
    const double prev = stations[idx - 1]; // [m]
    if (z - prev <= tol) {
      return; // coincides with the previous station
    }
  }
  if (idx < stations.size()) {
    const double next = stations[idx]; // [m]
    if (next - z <= tol) {
      return; // coincides with the following station
    }
  }
  stations.insert(it, z);
}

} // namespace

Block2dResult block2dLayout(const Block2dInput& in) {
  Block2dResult out;
  if (in.profile.empty() || !(in.rFar > 0.0) || !(in.h1 > 0.0) ||
      in.nRadial < 1 || !(in.hTarget > 0.0)) {
    out.status = Block2dResult::Status::kInvalidArgument;
    return out;
  }

  // ---- Z-extent and monotonicity of the profile path --------------------
  // The station table needs a z-monotone inner boundary (S2.3); sample the
  // profile discretization to verify it and to collect the exact corner
  // z-coordinates. refine() yields one PointRZ per sample; samples are
  // ordered along the chain (S1.1).
  const std::vector<profile::PointRZ> samples = in.profile.refine(in.hTarget);
  if (samples.empty() || samples.size() < 2) {
    out.status = Block2dResult::Status::kInvalidArgument;
    return out;
  }
  const double zFirst = samples.front().z; // [m]
  const double zLast = samples.back().z;    // [m]
  const bool zIncreasing = zLast > zFirst; // dimensionless
  if (!zIncreasing) {
    out.status = Block2dResult::Status::kGeometryUnsupported;
    return out;
  }
  // Monotonicity check along the sampled path (strictly, with tolerance).
  const double zTol = kStationTolPerScale * in.profile.scale(); // [m]
  for (std::size_t s = 1; s < samples.size(); ++s) {
    if (samples[s].z < samples[s - 1].z - zTol) {
      out.status = Block2dResult::Status::kGeometryUnsupported;
      return out;
    }
  }

  // ---- S2.3: corner z-coordinates (forced station alignment) -----------
  // corners() returns the index of the LATER segment of each corner joint;
  // the corner z-coordinate is the joint point == that segment's start().
  const std::vector<std::size_t> corners = in.profile.corners();
  for (const std::size_t c : corners) {
    const profile::PointRZ p = in.profile.segment(c).start(); // [m]
    out.cornerZ.push_back(p.z);                               // [m]
  }

  // ---- S2.2: radial distribution -----------------------------------------
  // Radial extent: from the body surface to the far field. The inner
  // radius of the O-grid annulus is the maximum profile radius (the
  // surface at its widest); the near-wall first layer h1 is measured from
  // there (S2.1 "j=0 贴体（表面曲线）", single-block simplification).
  double rMax = samples.front().r; // [m]
  for (const profile::PointRZ& p : samples) {
    if (p.r > rMax) {
      rMax = p.r;
    }
  }
  if (!(in.rFar > rMax)) {
    out.status = Block2dResult::Status::kInvalidArgument;
    return out;
  }
  const double H = in.rFar - rMax; // [m] total radial thickness
  const math::RadialLayout radial = math::radialDistribution(in.h1, H, in.nRadial);
  if (radial.d.empty()) {
    out.status = Block2dResult::Status::kInvalidArgument;
    return out;
  }
  out.rNodes.reserve(radial.d.size());
  for (const double dj : radial.d) { // [m]
    out.rNodes.push_back(rMax + dj);
  }
  out.rNodes.back() = in.rFar; // exact endpoint (writer/wrap exactness)
  out.growthRate = radial.growthRate;
  out.radialUniform = radial.uniform;

  // ---- S2.3 + S2.1: axial station table ---------------------------------
  // Stations = uniform hTarget grid over [zFirst, zLast] PLUS the exact
  // corner z-coordinates (forced). Corners take precedence over roundoff
  // in the uniform grid: insert corners first, then the uniform stations
  // skip any position that would coincide within kMinStationGap.
  std::vector<double>& stations = out.zStations;
  stations.push_back(zFirst); // [m]
  stations.push_back(zLast);  // [m]
  for (const double zc : out.cornerZ) { // [m]
    insertStation(stations, zc, kMinStationGap);
  }
  const double zSpan = zLast - zFirst; // [m]
  const double nD = std::ceil(zSpan / in.hTarget); // dimensionless
  if (nD > 1.0) {
    const double dz = zSpan / nD; // [m]
    for (double k = 1.0; k < nD; k += 1.0) { // dimensionless k
      const double z = zFirst + k * dz;       // [m]
      // skip if it duplicates an existing station (incl. corner-aligned)
      const auto it = std::lower_bound(stations.begin(), stations.end(), z);
      const std::size_t idx = static_cast<std::size_t>(it - stations.begin());
      const bool nearPrev = idx > 0 && z - stations[idx - 1] < kMinStationGap;
      const bool nearNext = idx < stations.size() && stations[idx] - z < kMinStationGap;
      if (nearPrev || nearNext) {
        continue;
      }
      stations.insert(it, z);
    }
  }
  std::sort(stations.begin(), stations.end());

  // Postcondition checks (fail loud, not silent — DEVELOPMENT §4.4):
  // strictly increasing z, valid radial size, first-layer exactness.
  bool valid = stations.size() >= 2;
  for (std::size_t s = 1; valid && s < stations.size(); ++s) {
    valid = stations[s] - stations[s - 1] > 0.0;
  }
  valid = valid && out.rNodes.size() == in.nRadial + 1;
  if (!valid) {
    out.status = Block2dResult::Status::kGeometryUnsupported;
    out.rNodes.clear();
    out.zStations.clear();
    out.cornerZ.clear();
    return out;
  }
  out.status = Block2dResult::Status::kOk;
  return out;
}

} // namespace stages
} // namespace revmesh
