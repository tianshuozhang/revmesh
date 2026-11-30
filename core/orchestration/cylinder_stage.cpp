// RevMesh L2/orchestration — cylinder O-grid generation stage implementation
// (SPEC S2.1 M1 hand-written version; S2.4 sweep formulas).
#include "core/orchestration/cylinder_stage.hpp"

#include <cmath>

namespace revmesh {
namespace orchestration {

StageOutput CylinderStage::run(StageInput& in) {
  const Config& cfg = in.cfg;
  const ResolutionConfig& r = cfg.resolution;

  // Config is normally validated before the pipeline runs; re-check
  // defensively so a stage can never abort on bad user data (§4.6.5).
  if (cfg.validate() != Status::kOk) {
    StageOutput out;
    out.status = Status::kInvalidConfig;
    return out;
  }

  // int32 range guard for (I,J,K) indices: node products must stay inside
  // int32 per-dimension extents AND total nodes must stay inside int64
  // (Block's flat() already uses int64; here extents themselves fit int32).
  constexpr int64_t kMaxExtent = 2147483647; // dimensionless: int32 max
  if (static_cast<int64_t>(r.nAxial) > kMaxExtent ||
      static_cast<int64_t>(r.nRadial) > kMaxExtent ||
      static_cast<int64_t>(r.nTheta) > kMaxExtent) {
    StageOutput out;
    out.status = Status::kGenerationFailed;
    return out;
  }

  // Node extents: ni = nAxial + 1 etc.; K dimension periodic so the nk
  // nodes wrap modulo — nk itself IS the circumferential node count.
  const int32_t ni = r.nAxial + 1;   // dimensionless
  const int32_t nj = r.nRadial + 1;  // dimensionless
  const int32_t nk = r.nTheta;       // dimensionless (periodic)

  // Block constructor pre-allocates all SoA arrays once; the fill loop
  // below only writes (§4.6.3.5).
  block::Block blk(ni, nj, nk, /*perI=*/false, /*perJ=*/false, /*perK=*/true);

  const double rIn = cfg.geometry.rIn;  // [m]
  const double rOut = cfg.geometry.rOut; // [m]
  const double zLen = cfg.geometry.zLen; // [m]

  // Uniform distributions (S2.1 M1 version: uniform r_j and z_i).
  // rSteps/nSteps are > 0 because validate() guarantees extents >= 2
  // (j in [0, nj-1] spans nRadial intervals, not nj-1).
  const double dr = (rOut - rIn) / static_cast<double>(r.nRadial); // [m]
  const double dz = zLen / static_cast<double>(r.nAxial);          // [m]
  const double dTheta = 6.283185307179586476925286766559 / static_cast<double>(r.nTheta); // [rad]

  // Hot node-fill loop: closed-form analytic coordinates, zero allocation
  // (S2.4: P(i,j,k) = (r_j cos theta_k, r_j sin theta_k, z_i)).
  for (int32_t i = 0; i < ni; ++i) {
    const double z = dz * static_cast<double>(i); // [m]
    for (int32_t j = 0; j < nj; ++j) {
      const double rad = rIn + dr * static_cast<double>(j); // [m]
      for (int32_t k = 0; k < nk; ++k) {
        const double theta = dTheta * static_cast<double>(k); // [rad]
        blk.setNode(i, j, k, rad * std::cos(theta), rad * std::sin(theta), z);
      }
    }
  }

  StageOutput out;
  out.metrics.nodeCount = blk.nodeCount();
  out.metrics.cellCount = blk.cellCount();
  // single-block annulus: axial*radial*circumferential cells
  // cellCount == nAxial * nRadial * nTheta by the periodic-K closure

  in.blocks.addBlock(std::move(blk));
  out.status = Status::kOk;
  return out;
}

} // namespace orchestration
} // namespace revmesh
