// RevMesh L1 stage — march implementation (SPEC S4.1–S4.3).
#include "core/stages/march.hpp"

#include <algorithm>
#include <cmath>

namespace revmesh {
namespace stages {
namespace {

/// 2D cross product (scalar z-component) in the (r, z) plane: r0*z1 - r1*z0.
/// \note Currently unused (the normal computation uses the rotated-tangent
///       form directly); kept as the documented 2D primitive. The original
///       `r0*z1 - r1*z1` was a typo (L1 contract review finding) — fixed
///       to the correct cross-product form; still no callers, dead code
///       removal deferred to a stage-layer cleanup pass.
inline double cross2d(double r0, double z0, double r1, double z1) {
  return r0 * z1 - r1 * z0; // [m^2] (r,z components)
}

/// Compute the outward normal direction at axial station i from the (r,z)
/// surface polyline. Returns (nr, nz) unit vector pointing AWAY from the
/// body axis (outward = increasing r for a convex body).
/// \param rPrev, zPrev  station i-1 [m]
/// \param rNext, zNext  station i+1 [m]
/// \param nr, nz  output unit normal [dimensionless]
void surfaceNormal(double rPrev, double zPrev,
                   double rCur, double zCur,
                   double rNext, double zNext,
                   double& nr, double& nz) {
  (void)rCur; // [m] (station i coordinates kept for API symmetry; central
  (void)zCur; //      difference uses only i±1, matching S1.2 surface normal)
  // Tangent along the surface polyline (central difference):
  double tr = rNext - rPrev; // [m]
  double tz = zNext - zPrev; // [m]
  // Normal = perpendicular to tangent, rotated -90° to point outward:
  //   (tr, tz) rotated -90° → (tz, -tr)
  // For a body of revolution with r increasing outward, the outward normal
  // should have nr > 0 (pointing away from axis). Check and flip if needed.
  nr = tz;   // [m]
  nz = -tr;  // [m]
  // Flip if pointing inward (toward axis):
  if (nr < 0.0) {
    nr = -nr;
    nz = -nz;
  }
  // Normalize:
  const double len = std::sqrt(nr * nr + nz * nz); // [m]
  if (len > 1e-30) {
    nr /= len;
    nz /= len;
  } else {
    nr = 1.0; // degenerate: point radially outward
    nz = 0.0;
  }
}

/// Compute the min-Jacobian of the cells formed between layer s and s+1
/// at all (i, k) positions. Returns the minimum over all cells.
/// Uses the same |det| metric as quality::jacobianMin (normalized by mean).
/// \param blk  the block being built (layers 0..s filled, s+1 just computed)
/// \param s    the layer index just completed (0-based: layer s+1 was just written)
/// \return minimum |Jacobian corner det| over all cells in the new layer
double minLayerJacobian(const block::Block& blk, int32_t s) {
  const int32_t ni = blk.grid().extent(0);
  const int32_t nj = blk.grid().extent(1);
  const int32_t nk = blk.grid().extent(2);
  if (s < 0 || s + 1 >= nj) return 1e300; // no layer to check

  double minDet = 1e300;
  double sumDet = 0.0;
  int count = 0;
  for (int32_t i = 0; i + 1 < ni; ++i) {
    for (int32_t k = 0; k < nk; ++k) {
      const int32_t k1 = (k + 1) % nk; // periodic wrap
      // 8 corners of cell (i, s..s+1, k..k+1) in bit order
      double x[8], y[8], z[8];
      const int32_t js = s;
      const int32_t js1 = s + 1;
      const int32_t corners[8][3] = {
        {i, js, k}, {i+1, js, k}, {i, js1, k}, {i+1, js1, k},
        {i, js, k1}, {i+1, js, k1}, {i, js1, k1}, {i+1, js1, k1},
      };
      for (int c = 0; c < 8; ++c) {
        auto p = blk.node(corners[c][0], corners[c][1], corners[c][2]);
        x[c] = p.x; y[c] = p.y; z[c] = p.z;
      }
      // Corner 0 Jacobian: edges (0→1), (0→2), (0→4)
      double a1[3] = {x[1]-x[0], y[1]-y[0], z[1]-z[0]};
      double a2[3] = {x[2]-x[0], y[2]-y[0], z[2]-z[0]};
      double a3[3] = {x[4]-x[0], y[4]-y[0], z[4]-z[0]};
      double det = std::fabs(a1[0]*(a2[1]*a3[2]-a2[2]*a3[1])
                           - a1[1]*(a2[0]*a3[2]-a2[2]*a3[0])
                           + a1[2]*(a2[0]*a3[1]-a2[1]*a3[0]));
      if (det < minDet) minDet = det;
      sumDet += det;
      ++count;
    }
  }
  // Return NORMALIZED min det: min / mean (dimensionless, §4.6.3 style —
  // the raw det scales with cell volume, so a fixed threshold like 0.05
  // would reject small-but-well-shaped cells. The normalized ratio is 1.0
  // for a perfectly uniform layer and →0 for a degenerate cell).
  if (count == 0 || sumDet <= 0.0) return 0.0;
  return minDet / (sumDet / static_cast<double>(count));
}

} // namespace

MarchResult marchBlock(const MarchInput& in) {
  MarchResult res;

  // ---- Validate input (§4.4: no silent pass on bad data) ---------------
  if (in.surfX == nullptr || in.surfY == nullptr || in.surfZ == nullptr ||
      in.ni < 2 || in.nk < 3 || in.h1 <= 0.0 ||
      in.growthRate <= 0.0 || in.nLayers < 1) {
    res.status = MarchResult::Status::kInvalidArgument;
    return res;
  }

  const int32_t ni = in.ni;
  const int32_t nk = in.nk;
  const int32_t nj = in.nLayers + 1; // nodes = layers + 1 (layer 0 = surface)

  // ---- Allocate the output block (one-time, §4.6.3.5) -------------------
  res.block = block::Block(ni, nj, nk, false, false, true);
  block::Block& blk = res.block;

  // ---- Copy surface (j=0) from the source block's j=0 plane -------------
  // Source layout: i*nj_src*nk + j*nk + k; we read j=0 only.
  const int32_t njSrc = in.nj;
  for (int32_t i = 0; i < ni; ++i) {
    for (int32_t k = 0; k < nk; ++k) {
      const int64_t srcFlat = static_cast<int64_t>(i) * njSrc * nk + k;
      blk.setNode(i, 0, k,
                  in.surfX[srcFlat], in.surfY[srcFlat], in.surfZ[srcFlat]);
    }
  }

  // ---- Extract surface (r, z) polyline from j=0 plane -------------------
  // r_i = sqrt(x^2 + y^2) at k=0 (theta=0 → y=0, r=x for a body of revolution)
  const std::size_t niU = static_cast<std::size_t>(ni);
  std::vector<double> surfR(niU), surfZ(niU); // [m]
  for (int32_t i = 0; i < ni; ++i) {
    const int64_t f = static_cast<int64_t>(i) * njSrc * nk; // k=0, j=0
    surfR[static_cast<std::size_t>(i)] =
        std::sqrt(in.surfX[f] * in.surfX[f] +
                  in.surfY[f] * in.surfY[f]); // [m]
    surfZ[static_cast<std::size_t>(i)] = in.surfZ[f]; // [m]
  }

  // ---- Marching loop (S4.1–S4.3) -----------------------------------------
  double ds = in.h1; // [m] current step length (starts at h1)
  for (int32_t s = 0; s < in.nLayers; ++s) {
    // Step length for this layer (S4.2): geometric growth + cap
    if (s > 0) {
      ds *= in.growthRate; // [m]
    }
    // Cap at 0.5 * local surface spacing (S4.2)
    double dsCap = 1e300; // [m]
    for (int32_t i = 1; i < ni; ++i) {
      const std::size_t iu = static_cast<std::size_t>(i);
      const double dr = surfR[iu] - surfR[iu - 1]; // [m]
      const double dz = surfZ[iu] - surfZ[iu - 1]; // [m]
      const double spacing = std::sqrt(dr * dr + dz * dz); // [m]
      if (spacing * 0.5 < dsCap) dsCap = spacing * 0.5;
    }
    if (in.maxStepCap > 0.0 && in.maxStepCap < dsCap) dsCap = in.maxStepCap;
    double dsEff = std::min(ds, dsCap); // [m]

    // Retry loop for Jacobian degeneracy (S4.2: ≤3 retries)
    bool success = false;
    for (int retry = 0; retry < 3; ++retry) {
      // Compute layer s+1 nodes
      for (int32_t i = 0; i < ni; ++i) {
        // Surface normal at station i (2D r-z, central difference)
        double nr, nz;
        const int32_t ip = (i < ni - 1) ? i + 1 : i;
        const int32_t im = (i > 0) ? i - 1 : 0;
        surfaceNormal(surfR[static_cast<std::size_t>(im)],
                      surfZ[static_cast<std::size_t>(im)],
                      surfR[static_cast<std::size_t>(i)],
                      surfZ[static_cast<std::size_t>(i)],
                      surfR[static_cast<std::size_t>(ip)],
                      surfZ[static_cast<std::size_t>(ip)],
                      nr, nz);

        // March each circumferential node k:
        for (int32_t k = 0; k < nk; ++k) {
          // Current layer-s node (the "source" of this step)
          auto p = blk.node(i, s, k);
          // March along normal direction:
          const double oldR = std::sqrt(p.x * p.x + p.y * p.y); // [m]
          const double newR = oldR + dsEff * nr; // [m]
          const double newZ = p.z + dsEff * nz;  // [m]
          // Preserve theta:
          const double cosT = (oldR > 1e-30) ? p.x / oldR : 1.0;
          const double sinT = (oldR > 1e-30) ? p.y / oldR : 0.0;
          blk.setNode(i, s + 1, k, newR * cosT, newR * sinT, newZ);
        }
      }

      // Volume smoothing filter (S4.1): explicit trapezoidal
      // x_i^{s+1} += ε * (x_{i+1} - 2*x_i + x_{i-1}) along i (axial)
      if (in.smoothEps > 0.0 && ni > 2) {
        const std::size_t niS = static_cast<std::size_t>(ni);
        std::vector<double> tmpX(niS), tmpY(niS), tmpZ(niS);
        for (int32_t k = 0; k < nk; ++k) {
          // Read layer s+1 into temp
          for (int32_t i = 0; i < ni; ++i) {
            auto p = blk.node(i, s + 1, k);
            const std::size_t iu = static_cast<std::size_t>(i);
            tmpX[iu] = p.x; tmpY[iu] = p.y; tmpZ[iu] = p.z;
          }
          // Apply filter (interior only, boundaries fixed)
          for (int32_t i = 1; i < ni - 1; ++i) {
            const std::size_t iu = static_cast<std::size_t>(i);
            const double fx = tmpX[iu + 1] - 2.0 * tmpX[iu] + tmpX[iu - 1];
            const double fy = tmpY[iu + 1] - 2.0 * tmpY[iu] + tmpY[iu - 1];
            const double fz = tmpZ[iu + 1] - 2.0 * tmpZ[iu] + tmpZ[iu - 1];
            blk.setNode(i, s + 1, k,
                        tmpX[iu] + in.smoothEps * fx,
                        tmpY[iu] + in.smoothEps * fy,
                        tmpZ[iu] + in.smoothEps * fz);
          }
        }
      }

      // Jacobian check (S4.2)
      const double minJ = minLayerJacobian(blk, s);
      if (minJ >= in.jacobianThreshold) {
        success = true;
        break;
      }
      // Degenerate: halve step and retry
      dsEff *= 0.5;
    }

    if (!success) {
      // S4.2: fallback after 3 retries — §9 DAG trigger
      res.status = MarchResult::Status::kMarchFallback;
      res.stepsCompleted = s;
      // Fill remaining layers with the last good layer (avoid garbage)
      for (int32_t j = s + 1; j < nj; ++j) {
        for (int32_t i = 0; i < ni; ++i) {
          for (int32_t k = 0; k < nk; ++k) {
            auto p = blk.node(i, s, k);
            blk.setNode(i, j, k, p.x, p.y, p.z);
          }
        }
      }
      return res;
    }

    res.stepsCompleted = s + 1;
  }

  res.status = MarchResult::Status::kOk;
  return res;
}

} // namespace stages
} // namespace revmesh
