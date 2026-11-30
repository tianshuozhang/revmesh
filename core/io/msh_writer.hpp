// RevMesh L0/io — Fluent ASCII .msh writer (SPEC_ALGORITHMS.md S6.1,
// section order + zone syntax validated against the original course
// repo's write.py at commit aed968b — B3 reference, verified practice).
//
// S6.1 invariants implemented here:
//   - nodes are 1-based;
//   - face lines: "4 n1 n2 n3 n4 cL cR" (cR=0 on a boundary face);
//   - periodic k dimension: the wrap cell (i,j,nk-1) has its k+1 face on
//     the k=0 plane and that face is INTERIOR (both sides carry a cell)
//     — no pseudo boundary zone is emitted at the wrap (SPEC S6.1);
//   - hex cells: zone (12 (2 first last 1 4)) — element type 4 = hex;
//   - boundary zones: (13 (zone first last bcType 0)) with Fluent BC
//     type codes (4=velocity-inlet, 5=pressure-outlet, 3=wall,
//     9=pressure-far-field per the write.py precedent);
//   - interior faces: (13 (7 first last 2 0));
//   - zone declarations: (45 (zone-type name)()).
//
// Streaming discipline (DEVELOPMENT.md §4.6 hard constraints): a large
// std::vector<char> line buffer is flushed with fwrite in chunks — never
// per-line endl/flush; floats are formatted with %.17g (round-trip
// precision, §4.6 "float output uses %17g or scientific").
#pragma once

#include "core/io/writer.hpp"

namespace revmesh {
namespace io {

/// Fluent .msh ASCII writer (registry name: "msh"). Streamed, pure
/// (no state carried between write() calls), thread-safe by value.
class MshWriter final : public Writer {
public:
  /// @brief write the mesh as Fluent ASCII .msh (SPEC S6.1 section order).
  /// @param path output .msh file path
  /// @param mesh hexahedral mesh view (io layout contract, see writer.hpp)
  /// @param zones boundary zone marking configuration
  /// @param stats optional write accounting sink (may be null)
  /// @returns io::Status; kInvalidMeshView for a bad view, kCannotOpen when
  ///          the path cannot be opened, kWriteFailed on I/O error
  Status write(const char* path, const MeshView& mesh,
               const ZoneConfig& zones, WriterStats* stats) override;

  /// @returns registry name [dimensionless]
  const char* name() const noexcept override { return "msh"; }
};

} // namespace io
} // namespace revmesh
