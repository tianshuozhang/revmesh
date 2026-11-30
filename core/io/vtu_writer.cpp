// RevMesh L0/io — VTU writer implementation (VTK XML UnstructuredGrid,
// ASCII inline; SPEC S6.2).
#include "core/io/vtu_writer.hpp"

#include <cstdarg>
#include <cstdio>
#include <cstring>
#include <memory>
#include <vector>

namespace revmesh {
namespace io {

namespace {

/// Chunk threshold for the streamed buffer: 8 MiB [bytes] — bulk fwrite,
/// never per-line flush (§4.6).
constexpr std::size_t kFlushChunk = 8u * 1024u * 1024u;

/// Same streaming buffer as the msh writer: growable char buffer with
/// chunked fwrite flushes (one final fflush).
class OutBuf {
public:
  /// @param f open output FILE* (caller-owned)
  explicit OutBuf(std::FILE* f) : f_(f) { buf_.reserve(kFlushChunk + 4096u); }

  /// @brief append one formatted ASCII line (int64 values only here —
  ///        no float formatting path is needed beyond %d)
  void line(const char* fmt, ...) {
    va_list ap;
    va_start(ap, fmt);
    va_list measure;
    va_copy(measure, ap);
    const int need = std::vsnprintf(nullptr, 0, fmt, measure);
    va_end(measure);
    va_end(ap);
    if (need <= 0) {
      return;
    }
    va_start(ap, fmt);
    const auto needSz = static_cast<std::size_t>(need);
    if (buf_.size() + needSz + 1u > buf_.capacity()) {
      flush();
    }
    const std::size_t oldSize = buf_.size();
    buf_.resize(oldSize + needSz + 1u);
    std::vsnprintf(buf_.data() + oldSize, needSz + 1u, fmt, ap);
    buf_.resize(oldSize + needSz);
    va_end(ap);
    maybeFlush();
  }

  /// @brief append raw bytes
  void raw(const char* s) {
    const std::size_t len = std::strlen(s);
    if (buf_.size() + len > buf_.capacity()) {
      flush();
    }
    buf_.insert(buf_.end(), s, s + len);
    maybeFlush();
  }

  /// @brief bulk-flush buffered bytes via fwrite
  /// @returns true when no I/O error occurred
  bool flush() {
    if (f_ == nullptr) {
      return false;
    }
    if (buf_.empty()) {
      return ok_;
    }
    const std::size_t written = std::fwrite(buf_.data(), 1u, buf_.size(), f_);
    ok_ = ok_ && (written == buf_.size());
    buf_.clear();
    return ok_;
  }

  /// @brief final flush + single fflush
  /// @returns true when all bytes reached the OS and fflush succeeded
  bool finish() {
    flush();
    ok_ = ok_ && (std::fflush(f_) == 0);
    return ok_;
  }

private:
  void maybeFlush() {
    if (buf_.size() >= kFlushChunk) {
      flush();
    }
  }

  std::FILE* f_;          // caller-owned output file
  std::vector<char> buf_; // [bytes] streamed line buffer
  bool ok_ = true;        // no I/O error seen yet
};

/// VTK hexahedron corner order in local (xi, eta, zeta) bits:
/// 0=(0,0,0) 1=(1,0,0) 2=(1,1,0) 3=(0,1,0) 4=(0,0,1) 5=(1,0,1)
/// 6=(1,1,1) 7=(0,1,1) — the VTK_HEXAHEDRON convention. The io MeshView
/// contract uses corner bits (c&1, (c>>1)&1, (c>>2)&1) which is a
/// different numbering (0,1,2,3 = eta/zeta bits permuted) — the table
/// below maps VTK corner order onto (di,dj,dk) offsets.
constexpr int kVtkCorner[8][3] = {
    {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0},
    {0, 0, 1}, {1, 0, 1}, {1, 1, 1}, {0, 1, 1},
};

/// @returns 1-based node id of node (i,j,k) — io layout contract:
///          flat = i + ni*j + (ni*nj)*k (i fastest).
constexpr int64_t nodeId1(const MeshView& m, int32_t i, int32_t j,
                          int32_t k) noexcept {
  return 1 + (static_cast<int64_t>(i) +
               static_cast<int64_t>(m.ni) * static_cast<int64_t>(j) +
               static_cast<int64_t>(m.ni) * static_cast<int64_t>(m.nj) *
                   static_cast<int64_t>(k));
}

/// @returns 0-based connectivity node index of the VTK corner c of cell
///          (i,j,k), wrapping k+dk modulo nk when k-periodic.
int64_t cornerNode0(const MeshView& m, int32_t i, int32_t j, int32_t k,
                    int c) {
  int32_t kk = k + kVtkCorner[static_cast<std::size_t>(c)][2];
  if (m.kPeriodic) {
    kk = kk % m.nk;
    if (kk < 0) {
      kk += m.nk;
    }
  }
  return nodeId1(m, i + kVtkCorner[static_cast<std::size_t>(c)][0],
                 j + kVtkCorner[static_cast<std::size_t>(c)][1], kk) -
         1;
}

} // namespace

Status VtuWriter::write(const char* path, const MeshView& mesh,
                        const ZoneConfig& /*zones*/, WriterStats* stats) {
  if (path == nullptr || !mesh.valid()) {
    return Status::kInvalidMeshView;
  }

  std::FILE* f = std::fopen(path, "wb");
  if (f == nullptr) {
    return Status::kCannotOpen;
  }
  OutBuf out(f);

  const int32_t ci = mesh.ni - 1;        // dimensionless cell extent along i
  const int32_t cj = mesh.nj - 1;        // dimensionless cell extent along j
  const int32_t ck = mesh.cellExtentK(); // dimensionless cell extent along k
  const int64_t nodeTotal = mesh.nodeCount();  // dimensionless
  const int64_t cellTotal = mesh.cellCount();  // dimensionless

  // XML header (VTK XML 0.1, UnstructuredGrid, ASCII inline)
  out.raw("<?xml version=\"1.0\"?>\n");
  out.raw("<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" "
          "byte_order=\"LittleEndian\">\n");
  out.raw("  <UnstructuredGrid>\n");
  out.raw("    <Piece NumberOfPoints=\"");
  out.line("%lld\" NumberOfCells=\"%lld\">\n",
           static_cast<long long>(nodeTotal),
           static_cast<long long>(cellTotal));

  // Points: 3-component float64 DataArray, ASCII inline.
  // Precision: %.17g round-trip doubles (§4.6 float output discipline).
  out.raw("      <Points>\n");
  out.raw("        <DataArray type=\"Float64\" NumberOfComponents=\"3\" "
          "format=\"ascii\">\n");
  for (int32_t kk = 0; kk < mesh.nk; ++kk) {
    for (int32_t j = 0; j < mesh.nj; ++j) {
      for (int32_t i = 0; i < mesh.ni; ++i) {
        const std::size_t flat = static_cast<std::size_t>(
            i + mesh.ni * j + mesh.ni * mesh.nj * kk);
        out.line("          %.17g %.17g %.17g\n", mesh.x[flat],
                 mesh.y[flat], mesh.z[flat]);
      }
    }
  }
  out.raw("        </DataArray>\n");
  out.raw("      </Points>\n");

  // Cells: connectivity (8 node ids per hex, 0-based), offsets (8*i+8),
  // types (12 = VTK_HEXAHEDRON).
  out.raw("      <Cells>\n");
  out.raw("        <DataArray type=\"Int64\" Name=\"connectivity\" "
          "format=\"ascii\">\n");
  for (int32_t k = 0; k < ck; ++k) {
    for (int32_t j = 0; j < cj; ++j) {
      for (int32_t i = 0; i < ci; ++i) {
        // cell id order (i fastest) matches the .msh writer's cellId1
        int64_t ids[8]; // dimensionless 0-based node ids
        for (int c = 0; c < 8; ++c) {
          ids[static_cast<std::size_t>(c)] = cornerNode0(mesh, i, j, k, c);
        }
        out.line("          %lld %lld %lld %lld %lld %lld %lld %lld\n",
                 static_cast<long long>(ids[0]),
                 static_cast<long long>(ids[1]),
                 static_cast<long long>(ids[2]),
                 static_cast<long long>(ids[3]),
                 static_cast<long long>(ids[4]),
                 static_cast<long long>(ids[5]),
                 static_cast<long long>(ids[6]),
                 static_cast<long long>(ids[7]));
      }
    }
  }
  out.raw("        </DataArray>\n");

  out.raw("        <DataArray type=\"Int64\" Name=\"offsets\" "
          "format=\"ascii\">\n");
  for (int64_t c = 1; c <= cellTotal; ++c) {
    out.line("          %lld\n", static_cast<long long>(8 * c));
  }
  out.raw("        </DataArray>\n");

  out.raw("        <DataArray type=\"UInt8\" Name=\"types\" "
          "format=\"ascii\">\n");
  out.raw("          ");
  for (int64_t c = 0; c < cellTotal; ++c) {
    out.raw("12 ");
  }
  out.raw("\n        </DataArray>\n");
  out.raw("      </Cells>\n");

  out.raw("    </Piece>\n");
  out.raw("  </UnstructuredGrid>\n");
  out.raw("</VTKFile>\n");

  const bool wroteOk = out.finish();
  std::fclose(f);

  if (!wroteOk) {
    return Status::kWriteFailed;
  }
  if (stats != nullptr) {
    stats->nodeCount = nodeTotal;
    stats->cellCount = cellTotal;
    stats->faceCount = 0; // vtu writes no face section
    stats->boundaryFaceCount = 0;
  }
  return Status::kOk;
}

// Register the vtu writer into the L0 registry (§4.3 M1 registry
// mechanism; called hook instead of static initializer — see the
// registerVtuWriterImpl notes in writer.hpp).
bool registerVtuWriterImpl() {
  WriterRegistry::registerWriter(
      "vtu", [] { return std::make_unique<VtuWriter>(); });
  return true;
}

} // namespace io
} // namespace revmesh
