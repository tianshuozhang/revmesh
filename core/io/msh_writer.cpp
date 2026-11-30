// RevMesh L0/io — Fluent ASCII .msh writer implementation (SPEC S6.1).
//
// Two-pass streaming architecture (§4.6 performance discipline):
//   pass 1: per-zone face counts by closed-form arithmetic (no storage);
//   pass 2: zone headers (contiguous first/last from the counts), then
//           face lines emitted directly into the chunked output buffer
//           with hand-rolled integer formatting (no vsnprintf on the
//           10^7-scale face-line hot path — printf measures + formats
//           each line twice).
// Node lines (doubles) use one snprintf per node (%.17g round-trip).
#include "core/io/msh_writer.hpp"

#include <cstdarg>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

namespace revmesh {
namespace io {

namespace {

/// Chunk threshold for the streamed buffer: 8 MiB [bytes] — bulk fwrite,
/// never per-line flush (§4.6: large outputs forbid per-line flush).
constexpr std::size_t kFlushChunk = 8u * 1024u * 1024u;

/// Growable char buffer with chunked fwrite flushes through a FILE* and
/// hand-rolled append primitives (no allocation once the buffer reaches
/// steady state; resize happens in amortized-O(1) chunks).
class OutBuf {
public:
  /// @param f open output FILE* (owned by the caller)
  explicit OutBuf(std::FILE* f) : f_(f) { buf_.reserve(kFlushChunk + 4096u); }

  /// @brief append one formatted line (printf family; used only for the
  ///        O(#nodes/#zones) headers and node coordinates — never on the
  ///        10^7-scale face-line path).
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
    ensureRoom(needSz + 1u);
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
    ensureRoom(len);
    buf_.insert(buf_.end(), s, s + len);
    maybeFlush();
  }

  /// @brief append one ASCII lowercase-hex run of an int64 (no printf).
  /// @note Fluent .msh indexes/ids are HEX by convention (meshio and the
  ///       original write.py both parse/emit hex; float coordinates are
  ///       the only decimal fields).
  void appendHex(int64_t v) {
    static const char kHexDigits[17] = "0123456789abcdef"; // dimensionless
    char tmp[17]; // int64 hex max 16 digits
    int p = 17;
    // uint64 magnitude: face/node ids are strictly positive here
    uint64_t mag = static_cast<uint64_t>(v < 0 ? -v : v);
    do {
      tmp[--p] = kHexDigits[mag & 0xFu];
      mag >>= 4;
    } while (mag != 0u);
    ensureRoom(static_cast<std::size_t>(17 - p));
    buf_.insert(buf_.end(), tmp + p, tmp + 17);
  }

  /// @brief append a single character
  void appendChar(char c) {
    ensureRoom(1u);
    buf_.push_back(c);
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

  /// @brief final flush + single fflush (the only fflush of the write)
  /// @returns true when all bytes reached the OS and fflush succeeded
  bool finish() {
    flush();
    ok_ = ok_ && (std::fflush(f_) == 0);
    return ok_;
  }

private:
  void ensureRoom(std::size_t extra) {
    if (buf_.size() + extra > buf_.capacity()) {
      flush();
    }
    if (buf_.size() + extra > buf_.capacity()) {
      // still short (huge single line): grow by flush chunk
      buf_.reserve(buf_.size() + extra + kFlushChunk);
    }
  }

  void maybeFlush() {
    if (buf_.size() >= kFlushChunk) {
      flush();
    }
  }

  std::FILE* f_;          // caller-owned output file
  std::vector<char> buf_; // [bytes] streamed line buffer
  bool ok_ = true;        // no I/O error seen yet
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

/// @returns 1-based cell id of cell (i,j,k) — same layout family:
///          c = i + ci*(j + cj*k) with ci=ni-1, cj=nj-1.
constexpr int64_t cellId1(const MeshView& m, int32_t i, int32_t j,
                          int32_t k) noexcept {
  const int64_t ci = static_cast<int64_t>(m.ni) - 1;
  const int64_t cj = static_cast<int64_t>(m.nj) - 1;
  return 1 + (static_cast<int64_t>(i) +
              ci * (static_cast<int64_t>(j) + cj * static_cast<int64_t>(k)));
}

/// Face corner offset tables (di,dj,dk) relative to the anchor cell's
/// origin node (i,j,k); winding is consistently CCW viewed from each
/// face's outward side. Fluent reads either quad orientation — the
/// cL/cR pair carries the adjacency semantics; the winding convention
/// is fixed here for determinism (§4.6.3.7 family).
constexpr int kFaceIMin[4][3] = {
    {0, 0, 0}, {0, 1, 0}, {0, 1, 1}, {0, 0, 1}};
constexpr int kFaceIMax[4][3] = {
    {1, 0, 0}, {1, 0, 1}, {1, 1, 1}, {1, 1, 0}};
constexpr int kFaceJMin[4][3] = {
    {0, 0, 0}, {0, 0, 1}, {1, 0, 1}, {1, 0, 0}};
constexpr int kFaceJMax[4][3] = {
    {0, 1, 0}, {1, 1, 0}, {1, 1, 1}, {0, 1, 1}};
constexpr int kFaceKMin[4][3] = {
    {0, 0, 0}, {1, 0, 0}, {1, 1, 0}, {0, 1, 0}};
constexpr int kFaceKMax[4][3] = {
    {0, 0, 1}, {0, 1, 1}, {1, 1, 1}, {1, 0, 1}};

/// @brief resolve a face corner's 1-based node id from the anchor cell
///        (i,j,k) and a (di,dj,dk) offset, wrapping k+dk modulo nk when
///        the mesh is k-periodic (the wrap cell spans nodes nk-1 -> 0).
int64_t cornerNode1(const MeshView& m, int32_t i, int32_t j, int32_t k,
                    const int off[3]) {
  int32_t kk = k + off[2];
  if (m.kPeriodic) {
    kk = kk % m.nk;
    if (kk < 0) {
      kk += m.nk;
    }
  }
  return nodeId1(m, i + off[0], j + off[1], kk);
}

/// @brief emit one face line directly into the buffer.
/// @param out output buffer
/// @param m mesh view
/// @param i,j,k anchor cell indices (the face's owning cell)
/// @param tab 4x3 corner offset table of this logical face
/// @param cOwn 1-based id of the anchor cell (written on the cL side)
/// @param other 1-based id of the cell across the face; 0 = boundary
/// @post exactly one "4 n1 n2 n3 n4 cL cR\n" line was appended
///       (hex id fields — Fluent .msh convention, see appendHex note)
void emitFaceLine(OutBuf& out, const MeshView& m, int32_t i, int32_t j,
                  int32_t k, const int tab[4][3], int64_t cOwn,
                  int64_t other) {
  out.appendChar('4');
  for (int c = 0; c < 4; ++c) {
    out.appendChar(' ');
    out.appendHex(cornerNode1(m, i, j, k, tab[c]));
  }
  out.appendChar(' ');
  out.appendHex(cOwn);
  out.appendChar(' ');
  out.appendHex(other);
  out.appendChar('\n');
}

/// Zone slot order in the emitted face zones: 0=inlet 1=outlet 2=wall
/// 3=farfield 4=interior — identical to ZoneType values 1..4 with the
/// interior run at slot 4. Fixed slot order keeps output deterministic.
constexpr std::size_t kZoneSlotCount = 5;

/// Slot of each ZoneType (kInterior -> 4; kInlet -> 0; ... value-1).
constexpr std::size_t zoneSlot(ZoneType zt) noexcept {
  return zt == ZoneType::kInterior ? 4u
                                   : static_cast<std::size_t>(zt) - 1u;
}

/// Fluent boundary-condition type code per zone kind (S6.1 + write.py
/// precedent: 4=velocity-inlet, 5=pressure-outlet, 3=wall,
/// 9=pressure-far-field, 2=interior).
constexpr int fluentBcType(ZoneType zt) noexcept {
  switch (zt) {
  case ZoneType::kInlet:
    return 4;
  case ZoneType::kOutlet:
    return 5;
  case ZoneType::kWall:
    return 3;
  case ZoneType::kFarField:
    return 9;
  case ZoneType::kInterior:
    return 2;
  }
  return 2;
}

/// Fixed section-13 zone ids per slot (write.py precedent: boundary
/// zones 3.., interior zone 7).
constexpr int kZoneIdPerSlot[kZoneSlotCount] = {3, 4, 5, 6, 7};

/// Logical outer faces of the grid, in the fixed emission order used by
/// both the counting pass and the emission pass (order defines the
/// 1-based face id ranges; changing it changes output byte-layout).
struct OuterFaceSpec {
  ZoneType mark;         // zone marking of this logical outer face
  int64_t count;         // dimensionless face count of this outer face
};

/// @brief list the 6 logical outer faces with their zone marks and
///        counts (k faces only exist on an open grid).
/// @param m mesh view
/// @param zones zone marking configuration (k marks normalized: an
///        interior mark on an OPEN grid's outer face is contradictory
///        and coerced to wall — every face must be written, §4.4)
/// @param out the 4 or 6 outer-face specs in emission order
/// @returns number of specs written (4 or 6)
std::size_t outerFaces(const MeshView& m, const ZoneConfig& zones,
                       OuterFaceSpec out[6]) {
  const int64_t ci = static_cast<int64_t>(m.ni) - 1;
  const int64_t cj = static_cast<int64_t>(m.nj) - 1;
  const int64_t ck = static_cast<int64_t>(m.cellExtentK());
  ZoneType kMinMark = zones.kMinFace;
  ZoneType kMaxMark = zones.kMaxFace;
  if (!m.kPeriodic) {
    if (kMinMark == ZoneType::kInterior) {
      kMinMark = ZoneType::kWall;
    }
    if (kMaxMark == ZoneType::kInterior) {
      kMaxMark = ZoneType::kWall;
    }
  }
  std::size_t n = 0;
  out[n++] = OuterFaceSpec{zones.iMinFace, cj * ck};
  out[n++] = OuterFaceSpec{zones.iMaxFace, cj * ck};
  out[n++] = OuterFaceSpec{zones.jMinFace, ci * ck};
  out[n++] = OuterFaceSpec{zones.jMaxFace, ci * ck};
  if (!m.kPeriodic) {
    out[n++] = OuterFaceSpec{kMinMark, ci * cj};
    out[n++] = OuterFaceSpec{kMaxMark, ci * cj};
  }
  return n;
}

/// The 6 logical outer faces enumerated for the emission pass.
enum class OuterFaceId : std::uint8_t {
  kIMin = 0,
  kIMax,
  kJMin,
  kJMax,
  kKMin, // open grids only
  kKMax, // open grids only
};

/// @brief emit the face lines of one outer (boundary) face slab.
/// @param which which outer face
void emitOuterFace(OutBuf& out, const MeshView& m, OuterFaceId which) {
  const int32_t ci = m.ni - 1;
  const int32_t cj = m.nj - 1;
  const int32_t ck = m.cellExtentK();
  switch (which) {
  case OuterFaceId::kIMin:
    for (int32_t k = 0; k < ck; ++k) {
      for (int32_t j = 0; j < cj; ++j) {
        emitFaceLine(out, m, 0, j, k, kFaceIMin, cellId1(m, 0, j, k), 0);
      }
    }
    break;
  case OuterFaceId::kIMax:
    for (int32_t k = 0; k < ck; ++k) {
      for (int32_t j = 0; j < cj; ++j) {
        emitFaceLine(out, m, ci - 1, j, k, kFaceIMax,
                     cellId1(m, ci - 1, j, k), 0);
      }
    }
    break;
  case OuterFaceId::kJMin:
    for (int32_t k = 0; k < ck; ++k) {
      for (int32_t i = 0; i < ci; ++i) {
        emitFaceLine(out, m, i, 0, k, kFaceJMin, cellId1(m, i, 0, k), 0);
      }
    }
    break;
  case OuterFaceId::kJMax:
    for (int32_t k = 0; k < ck; ++k) {
      for (int32_t i = 0; i < ci; ++i) {
        emitFaceLine(out, m, i, cj - 1, k, kFaceJMax,
                     cellId1(m, i, cj - 1, k), 0);
      }
    }
    break;
  case OuterFaceId::kKMin:
    for (int32_t j = 0; j < cj; ++j) {
      for (int32_t i = 0; i < ci; ++i) {
        emitFaceLine(out, m, i, j, 0, kFaceKMin, cellId1(m, i, j, 0), 0);
      }
    }
    break;
  case OuterFaceId::kKMax:
    for (int32_t j = 0; j < cj; ++j) {
      for (int32_t i = 0; i < ci; ++i) {
        emitFaceLine(out, m, i, j, ck - 1, kFaceKMax,
                     cellId1(m, i, j, ck - 1), 0);
      }
    }
    break;
  }
}

/// @brief emit all interior face lines (i/j axes + k axis, periodic or
///        open). Emission order is fixed: i-axis faces, then j-axis,
///        then k-axis (wrap face first on periodic k) — deterministic
///        output (§4.6.3.7 family).
void emitInteriorFaces(OutBuf& out, const MeshView& m) {
  const int32_t ci = m.ni - 1;
  const int32_t cj = m.nj - 1;
  const int32_t ck = m.cellExtentK();

  // i-axis interior faces: between (i,j,k) and (i+1,j,k)
  for (int32_t k = 0; k < ck; ++k) {
    for (int32_t j = 0; j < cj; ++j) {
      for (int32_t i = 0; i + 1 < ci; ++i) {
        emitFaceLine(out, m, i, j, k, kFaceIMax, cellId1(m, i, j, k),
                     cellId1(m, i + 1, j, k));
      }
    }
  }
  // j-axis interior faces: between (i,j,k) and (i,j+1,k)
  for (int32_t k = 0; k < ck; ++k) {
    for (int32_t j = 0; j + 1 < cj; ++j) {
      for (int32_t i = 0; i < ci; ++i) {
        emitFaceLine(out, m, i, j, k, kFaceJMax, cellId1(m, i, j, k),
                     cellId1(m, i, j + 1, k));
      }
    }
  }
  // k-axis interior faces
  if (m.kPeriodic) {
    // wrap face first: between wrap cell (i,j,ck-1) and cell (i,j,0),
    // lying on the k=0 node plane — INTERIOR, both sides carry cells
    // (SPEC S6.1: no pseudo boundary at the periodic wrap).
    for (int32_t j = 0; j < cj; ++j) {
      for (int32_t i = 0; i < ci; ++i) {
        emitFaceLine(out, m, i, j, ck - 1, kFaceKMax,
                     cellId1(m, i, j, ck - 1), cellId1(m, i, j, 0));
      }
    }
    // remaining ck-1 faces per (i,j) column
    for (int32_t k = 0; k + 1 < ck; ++k) {
      for (int32_t j = 0; j < cj; ++j) {
        for (int32_t i = 0; i < ci; ++i) {
          emitFaceLine(out, m, i, j, k, kFaceKMax, cellId1(m, i, j, k),
                       cellId1(m, i, j, k + 1));
        }
      }
    }
  } else {
    // open k: ck-1 interior faces per column between k and k+1
    for (int32_t j = 0; j < cj; ++j) {
      for (int32_t i = 0; i < ci; ++i) {
        for (int32_t k = 0; k + 1 < ck; ++k) {
          emitFaceLine(out, m, i, j, k, kFaceKMax, cellId1(m, i, j, k),
                       cellId1(m, i, j, k + 1));
        }
      }
    }
  }
}

/// @returns the count of interior faces by closed-form arithmetic
///          (per-axis: (ci-1)*cj*ck + ci*(cj-1)*ck + k-axis count).
constexpr int64_t interiorFaceCount(const MeshView& m) noexcept {
  const int64_t ci = static_cast<int64_t>(m.ni) - 1;
  const int64_t cj = static_cast<int64_t>(m.nj) - 1;
  const int64_t ck = static_cast<int64_t>(m.cellExtentK());
  const int64_t kFaces =
      m.kPeriodic ? ci * cj * ck : ci * cj * (ck - 1);
  return (ci - 1) * cj * ck + ci * (cj - 1) * ck + kFaces;
}

} // namespace

Status MshWriter::write(const char* path, const MeshView& mesh,
                        const ZoneConfig& zones, WriterStats* stats) {
  if (path == nullptr || !mesh.valid()) {
    return Status::kInvalidMeshView;
  }

  std::FILE* f = std::fopen(path, "wb");
  if (f == nullptr) {
    return Status::kCannotOpen;
  }
  OutBuf out(f);

  const int64_t nodeTotal = mesh.nodeCount(); // dimensionless
  const int64_t cellTotal = mesh.cellCount(); // dimensionless

  // ---- pass 1: per-slot face counts by arithmetic (no storage) --------
  OuterFaceSpec of[6];
  const std::size_t ofCount = outerFaces(mesh, zones, of);
  int64_t slotFaces[kZoneSlotCount] = {0, 0, 0, 0, 0}; // dimensionless
  int64_t boundaryFaceCount = 0;                        // dimensionless
  for (std::size_t q = 0; q < ofCount; ++q) {
    const std::size_t slot = zoneSlot(of[q].mark);
    slotFaces[slot] += of[q].count;
    boundaryFaceCount += of[q].count;
  }
  slotFaces[zoneSlot(ZoneType::kInterior)] = interiorFaceCount(mesh);
  const int64_t faceTotal =
      slotFaces[0] + slotFaces[1] + slotFaces[2] + slotFaces[3] +
      slotFaces[4]; // dimensionless

  // ---- pass 2: sections in SPEC S6.1 order ----------------------------
  out.raw("(0 \"RevMesh Fluent ASCII .msh output (SPEC S6.1)\")\n");
  out.raw("(0 \"Dimensionality: 3D\")\n");
  out.raw("(2 3)\n");

  // node declaration + coordinates (1-based; ids/counts in hex per the
  // Fluent .msh convention — see the appendHex note)
  out.line("(10 (0 1 %llx 1 3))\n", static_cast<unsigned long long>(nodeTotal));
  out.raw("(10 (1 1 ");
  out.line("%llx 1 3)(\n", static_cast<unsigned long long>(nodeTotal));
  for (int32_t kk = 0; kk < mesh.nk; ++kk) {
    for (int32_t j = 0; j < mesh.nj; ++j) {
      for (int32_t i = 0; i < mesh.ni; ++i) {
        // flat id in the io layout contract (i fastest)
        const std::size_t flat = static_cast<std::size_t>(
            i + mesh.ni * j + mesh.ni * mesh.nj * kk);
        out.line("%.17g %.17g %.17g\n", mesh.x[flat], mesh.y[flat],
                 mesh.z[flat]);
      }
    }
  }
  out.raw("))\n");

  // face count declaration (hex)
  out.line("(13 (0 1 %llx 0))\n",
           static_cast<unsigned long long>(faceTotal));

  // face zones in fixed slot order: boundary zones 3..6, interior 7;
  // face ids are contiguous 1..faceTotal in this order. Emission of a
  // slot emits exactly its counted faces (counting pass and emission
  // loops enumerate identical geometric face sets). Ids in hex.
  int64_t faceId = 0; // dimensionless running face id (1-based)
  for (std::size_t slot = 0; slot < kZoneSlotCount; ++slot) {
    if (slotFaces[slot] == 0) {
      continue;
    }
    const int64_t first = faceId + 1;
    const int64_t last = faceId + slotFaces[slot];
    const ZoneType zt =
        slot == 4u ? ZoneType::kInterior : static_cast<ZoneType>(slot + 1u);
    out.line("(13 (%x %llx %llx %x 0)(\n",
             static_cast<unsigned>(kZoneIdPerSlot[slot]),
             static_cast<unsigned long long>(first),
             static_cast<unsigned long long>(last),
             static_cast<unsigned>(fluentBcType(zt)));

    // emit the faces of this slot: boundary faces whose mark maps to this
    // slot (in the fixed outer-face order), or all interior faces.
    if (slot == 4u) {
      emitInteriorFaces(out, mesh);
    } else {
      for (std::size_t q = 0; q < ofCount; ++q) {
        if (zoneSlot(of[q].mark) == slot) {
          emitOuterFace(out, mesh, static_cast<OuterFaceId>(q));
        }
      }
    }
    out.raw("))\n");
    faceId = last;
  }

  // cell declaration + hex cell zone (type 4 = hex; counts in hex).
  // Connectivity body: one line per cell, 8 hex node ids (hex, hex
  // convention) in the Fluent/VTK hex corner order — 0-3 the -k face,
  // 4-7 the +k face (meshio's _read_cells parses exactly this shape).
  out.raw("(0 \"Cells:\")\n");
  out.line("(12 (0 1 %llx 0))\n",
           static_cast<unsigned long long>(cellTotal));
  out.raw("(12 (2 1 ");
  out.line("%llx 1 4)(\n", static_cast<unsigned long long>(cellTotal));
  for (int32_t k = 0; k < mesh.cellExtentK(); ++k) {
    for (int32_t j = 0; j < mesh.nj - 1; ++j) {
      for (int32_t i = 0; i < mesh.ni - 1; ++i) {
        for (int c = 0; c < 8; ++c) {
          // VTK/Fluent hex corner order (kVtkCorner semantics):
          // 0=(0,0,0) 1=(1,0,0) 2=(1,1,0) 3=(0,1,0)
          // 4=(0,0,1) 5=(1,0,1) 6=(1,1,1) 7=(0,1,1) local bits
          const int di = (c == 1 || c == 2 || c == 5 || c == 6) ? 1 : 0;
          const int dj = (c == 2 || c == 3 || c == 6 || c == 7) ? 1 : 0;
          const int dk = (c >= 4) ? 1 : 0;
          int32_t kk = k + dk;
          if (mesh.kPeriodic) {
            kk = kk % mesh.nk;
            if (kk < 0) {
              kk += mesh.nk;
            }
          }
          if (c > 0) {
            out.appendChar(' ');
          }
          out.appendHex(nodeId1(mesh, i + di, j + dj, kk));
        }
        out.appendChar('\n');
      }
    }
  }
  out.raw("))\n");

  // zone declarations (45) — names follow the write.py convention
  out.raw("(0 \"Zones:\")\n");
  out.raw("(45 (2 fluid fluid)())\n");
  out.raw("(45 (3 velocity-inlet inlet)())\n");
  out.raw("(45 (4 pressure-outlet outlet)())\n");
  out.raw("(45 (5 wall wall)())\n");
  out.raw("(45 (6 pressure-far-field farfield)())\n");
  out.raw("(45 (7 interior interior)())\n");

  const bool wroteOk = out.finish();
  std::fclose(f);

  if (!wroteOk) {
    return Status::kWriteFailed;
  }
  if (stats != nullptr) {
    stats->nodeCount = nodeTotal;
    stats->cellCount = cellTotal;
    stats->faceCount = faceTotal;
    stats->boundaryFaceCount = boundaryFaceCount;
  }
  return Status::kOk;
}

// Register the msh writer into the L0 registry (the §4.3 sanctioned M1
// registry mechanism — see the registerMshWriterImpl notes in
// writer.hpp for why this is a called hook, not a static initializer).
bool registerMshWriterImpl() {
  WriterRegistry::registerWriter(
      "msh", [] { return std::make_unique<MshWriter>(); });
  return true;
}

} // namespace io
} // namespace revmesh
