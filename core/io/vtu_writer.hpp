// RevMesh L0/io — VTU (VTK UnstructuredGrid, ASCII inline XML) writer
// (SPEC_ALGORITHMS.md S6.2: UnstructuredGrid + HEXAHEDRON cells, VTK
// XML format; appended/compressed-binary mode explicitly out of scope
// for M1 — ASCII inline only).
//
// Hex corner order follows the VTK_HEXAHEDRON convention (points 0-3 the
// -z face counterclockwise viewed from -z, 4-7 the +z face matching
// 0-3 respectively), which the io MeshView contract expresses via
// corner bits (xi, eta, zeta) — see writer.hpp.
#pragma once

#include "core/io/writer.hpp"

namespace revmesh {
namespace io {

/// VTK .vtu ASCII inline writer (registry name: "vtu"). Pure/streamed
/// like the .msh writer; no state carried between write() calls.
class VtuWriter final : public Writer {
public:
  /// @brief write the mesh as VTK XML UnstructuredGrid (.vtu), ASCII
  ///        inline DataArrays, HEXAHEDRON cells.
  /// @param path output .vtu file path
  /// @param mesh hexahedral mesh view (io layout contract, writer.hpp)
  /// @param zones boundary zone marking (accepted for interface parity;
  ///        boundary kinds are not encoded in VTU M1 output — no CellData
  ///        arrays are emitted; zone marks arrive with M2 field output)
  /// @param stats optional write accounting sink (may be null)
  /// @returns io::Status; kInvalidMeshView/kCannotOpen/kWriteFailed
  ///          semantics as in MshWriter
  Status write(const char* path, const MeshView& mesh,
               const ZoneConfig& zones, WriterStats* stats) override;

  /// @returns registry name [dimensionless]
  const char* name() const noexcept override { return "vtu"; }
};

} // namespace io
} // namespace revmesh
