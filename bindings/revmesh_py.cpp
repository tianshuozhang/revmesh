// RevMesh L3 bindings — plain-C API surface for Python ctypes (TP-12).
//
// Route decision (documented per task mandate): pybind11 is NOT available on
// NCS — `python3 -c "import pybind11"` -> ModuleNotFoundError; the intranet
// pip mirror (mirrors.tools.huawei.com) exposes pybind11 wheels only for
// versions requiring a newer pip than the Python 3.9.9 box ships (plain
// `pip3 install --user pybind11` -> "No matching distribution found"), and
// repeated install attempts were blocked by the host permission system.
// Fallback per the task brief: hand-written C API + Python ctypes — zero
// third-party dependencies, pure standard library on both sides.
//
// Layering (DEVELOPMENT §4.1): L3 depends ONLY on the L2 public API —
// Config/Pipeline/stages (core/orchestration/*), MeshViewData
// (core/orchestration/mesh_view.hpp) and the L0 io writer registry through
// the L2 adapter. No L0/L1 internals are touched directly.
//
// C API shape (all returns are explicit status codes, §4.4/§4.6.5; these
// wrappers never throw — L2/L0 are no-throw and the boundary stays no-throw):
//   rm_config_new / rm_config_free / rm_config_set
//   rm_mesh_free / rm_mesh_node_count / rm_mesh_cell_count
//   rm_generate           -> runs CylinderStage|SweepStage + QualityStage
//   rm_mesh_write          -> msh|vtu through the writer registry
//   rm_mesh_quality        -> full QualityReport dict fields
#include <cstdint>
#include <cstring>
#include <memory>
#include <new>
#include <vector>

#include "core/orchestration/cylinder_stage.hpp"
#include "core/orchestration/mesh_view.hpp"
#include "core/orchestration/pipeline.hpp"
#include "core/orchestration/quality_stage.hpp"
#include "core/orchestration/sweep_stage.hpp"
#include "core/io/writer.hpp"
#include "core/profile/segment.hpp"

namespace {

using revmesh::orchestration::Config;
using revmesh::orchestration::CylinderStage;
using revmesh::orchestration::Pipeline;
using revmesh::orchestration::QualityStage;
using revmesh::orchestration::SweepStage;
using revmesh::topology::BlockSet;
using ProfileP = revmesh::profile::Profile;
using PointRZP = revmesh::profile::PointRZ;
using LineSegmentP = revmesh::profile::LineSegment;
using ArcSegmentP = revmesh::profile::ArcSegment;

/// Opaque mesh handle: the pipeline result (blocks + quality report).
struct RmMesh {
  BlockSet blocks;                             // pipeline currency
  revmesh::quality::QualityReport quality;     // merged report (six metrics)
};

/// Opaque config handle: thin owner of a Config value.
struct RmConfig {
  Config cfg;
};

/// Translate orchestration Status to a small C-facing code (0 = OK).
int statusToCode(revmesh::orchestration::Status s) noexcept {
  return static_cast<int>(s); // 0 == kOk; Python side names the rest
}

} // namespace

extern "C" {

// ---------------------------------------------------------------------------
// Config lifecycle
// ---------------------------------------------------------------------------

/// Create a Config with S7 defaults. Caller owns it; rm_config_free it.
RmConfig* rm_config_new() { return new (std::nothrow) RmConfig(); }

void rm_config_free(RmConfig* c) { delete c; }

/// Set one scalar field: "geometry.rIn" | "geometry.rOut" | "geometry.zLen"
/// | "resolution.nTheta" | "resolution.nRadial" | "resolution.nAxial"
/// | "profile.enabled" | "profile.h1" | "profile.hTarget" |
/// "profile.hSurface" | "profile.scale"
/// \returns 0 on success, 2 on unknown field (explicit, no silent ignore)
int rm_config_set(RmConfig* c, const char* field, double value) {
  if (c == nullptr || field == nullptr) {
    return 2;
  }
  Config& cfg = c->cfg;
  if (std::strcmp(field, "geometry.rIn") == 0) {
    cfg.geometry.rIn = value; // [m]
  } else if (std::strcmp(field, "geometry.rOut") == 0) {
    cfg.geometry.rOut = value; // [m]
  } else if (std::strcmp(field, "geometry.zLen") == 0) {
    cfg.geometry.zLen = value; // [m]
  } else if (std::strcmp(field, "resolution.nTheta") == 0) {
    cfg.resolution.nTheta = static_cast<int32_t>(value); // dimensionless
  } else if (std::strcmp(field, "resolution.nRadial") == 0) {
    cfg.resolution.nRadial = static_cast<int32_t>(value); // dimensionless
  } else if (std::strcmp(field, "resolution.nAxial") == 0) {
    cfg.resolution.nAxial = static_cast<int32_t>(value); // dimensionless
  } else if (std::strcmp(field, "profile.enabled") == 0) {
    cfg.geometry.profile.enabled = value != 0.0; // dimensionless flag
  } else if (std::strcmp(field, "profile.h1") == 0) {
    cfg.geometry.profile.h1 = value; // [m]
  } else if (std::strcmp(field, "profile.hTarget") == 0) {
    cfg.geometry.profile.hTarget = value; // [m]
  } else if (std::strcmp(field, "profile.hSurface") == 0) {
    cfg.geometry.profile.hSurface = value; // [m]
  } else if (std::strcmp(field, "profile.scale") == 0) {
    cfg.geometry.profile.scale = value; // [m] (0 = derive from rOut)
  } else {
    return 2; // unknown field — explicit failure (§4.4)
  }
  return 0;
}

/// Append one line segment to the profile chain: (r0, z0, r1, z1) [m].
int rm_config_add_line(RmConfig* c, double r0, double z0, double r1,
                       double z1) {
  if (c == nullptr) {
    return 2;
  }
  c->cfg.geometry.profile.lines.push_back(
      LineSegmentP(PointRZP{r0, z0}, PointRZP{r1, z1}));
  return 0;
}

/// Append one arc segment: (cR, cZ, radius, a0, a1) [m][m][m][rad][rad].
int rm_config_add_arc(RmConfig* c, double cR, double cZ, double radius,
                      double a0, double a1) {
  if (c == nullptr) {
    return 2;
  }
  c->cfg.geometry.profile.arcs.push_back(
      ArcSegmentP(PointRZP{cR, cZ}, radius, a0, a1));
  return 0;
}

/// Validate the config (Config::validate). 0 = kOk, 1 = kInvalidConfig
/// (the failing field name is copied into fieldOut when non-null).
int rm_config_validate(const RmConfig* c, char* fieldOut, int fieldCap) {
  if (c == nullptr) {
    return 1;
  }
  const char* bad = nullptr;
  const auto st = c->cfg.validate(&bad);
  if (fieldOut != nullptr && fieldCap > 0) {
    std::snprintf(fieldOut, static_cast<std::size_t>(fieldCap), "%s",
                  bad != nullptr ? bad : "");
  }
  return statusToCode(st);
}

// ---------------------------------------------------------------------------
// Generation (Pipeline: CylinderStage|SweepStage + QualityStage)
// ---------------------------------------------------------------------------

/// Run the L2 pipeline for this config and return a mesh handle.
/// \returns a new RmMesh (caller frees with rm_mesh_free) or null on
///          allocation failure / non-kOk pipeline status
RmMesh* rm_generate(const RmConfig* c) {
  if (c == nullptr) {
    return nullptr;
  }
  auto mesh = new (std::nothrow) RmMesh();
  if (mesh == nullptr) {
    return nullptr;
  }
  Pipeline pipeline(c->cfg);
  std::unique_ptr<revmesh::orchestration::PipelineStage> generation;
  if (c->cfg.geometry.profile.enabled) {
    generation = std::make_unique<SweepStage>();
  } else {
    generation = std::make_unique<CylinderStage>();
  }
  auto quality = std::make_unique<QualityStage>();
  QualityStage* qualityPtr = quality.get(); // observer for report access
  pipeline.addStage(std::move(generation));
  pipeline.addStage(std::move(quality));
  const auto st = pipeline.run(mesh->blocks);
  if (st != revmesh::orchestration::Status::kOk) {
    delete mesh; // explicit failure, no half-generated handle escapes
    return nullptr;
  }
  mesh->quality = qualityPtr->report();
  return mesh;
}

void rm_mesh_free(RmMesh* m) { delete m; }

/// Node count of the mesh (all blocks). [dimensionless]
int64_t rm_mesh_node_count(const RmMesh* m) {
  return m != nullptr ? m->blocks.totalNodeCount() : 0;
}

/// Cell count of the mesh (all blocks). [dimensionless]
int64_t rm_mesh_cell_count(const RmMesh* m) {
  return m != nullptr ? m->blocks.totalCellCount() : 0;
}

// ---------------------------------------------------------------------------
// Output (L2 MeshViewData -> L0 writer registry)
// ---------------------------------------------------------------------------

/// Write the first block of the mesh as .msh ("msh") or .vtu ("vtu").
/// \returns 0 on success; io::Status values +1 otherwise (kCannotOpen->2,
///          kWriteFailed->3, kInvalidMeshView->4); 5 = no blocks / unknown
///          format / bad arguments
int rm_mesh_write(const RmMesh* m, const char* path, const char* format) {
  if (m == nullptr || path == nullptr || format == nullptr ||
      m->blocks.blockCount() == 0) {
    return 5;
  }
  auto writer = revmesh::io::WriterRegistry::createWriter(format);
  if (writer == nullptr) {
    return 5; // unknown format — explicit, no silent ignore
  }
  const revmesh::block::Block& blk = m->blocks.block(0);
  const revmesh::orchestration::MeshViewData mv(blk);
  revmesh::io::ZoneConfig zones; // default zone marking (same as the CLI)
  revmesh::io::WriterStats stats{};
  const auto st = writer->write(path, mv.view(), zones, &stats);
  switch (st) {
  case revmesh::io::Status::kOk:
    return 0;
  case revmesh::io::Status::kCannotOpen:
    return 2;
  case revmesh::io::Status::kWriteFailed:
    return 3;
  case revmesh::io::Status::kInvalidMeshView:
    return 4;
  }
  return 5;
}

// ---------------------------------------------------------------------------
// Quality report (full QualityReport field mirror)
// ---------------------------------------------------------------------------

/// Field-by-field mirror of quality::QualityReport (all six metrics +
/// counts + thresholds). Layout documented in python/revmesh/__init__.py.
void rm_mesh_quality(const RmMesh* m, double* out) {
  if (m == nullptr || out == nullptr) {
    return;
  }
  const auto& q = m->quality;
  out[0] = static_cast<double>(q.cellCount);          // dimensionless
  out[1] = static_cast<double>(q.failedCellCount);     // dimensionless
  out[2] = q.jacobianMin;                             // dimensionless
  out[3] = q.skewnessMax;                             // dimensionless
  out[4] = q.orthogonalityMin;                        // dimensionless
  out[5] = q.totalVolume;                             // [m^3]
  out[6] = q.firstLayerThicknessMin;                  // [m]
  out[7] = q.firstLayerThicknessMedian;               // [m]
  out[8] = q.volumeSmoothnessMax;                     // dimensionless
  out[9] = q.thresholdJacobian;                      // dimensionless
  out[10] = q.thresholdSkewness;                     // dimensionless
  out[11] = q.thresholdOrthogonality;                // dimensionless
  out[12] = q.allPassed() ? 1.0 : 0.0;                // dimensionless flag
}

} // extern "C"
