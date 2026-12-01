// TP-5 DoD tests for core/io writers + core/orchestration/mesh_view.
// Style: RM_EXPECT macro mirroring tests/test_placeholder.cpp.
//
// DoD mapping:
//   ① .msh node/cell count reconciliation after read-back (self-parsing,
//     as meshio/external tools are unavailable on the dev host; the same
//     parser feeds the NCS-side meshio cross-check)
//   ② .vtu read-back reconciliation (hand XML parse)
//   ③ periodicity: 4x4x4 periodic block — wrap faces have BOTH cell ids
//     nonzero (no cR=0 pseudo boundary at the periodic boundary)
//   ④ 10^6-cell .msh write timing recorded (no hard threshold)
//   ⑤ registry round-trip ("msh"/"vtu" factories), error Status paths
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

#include "core/io/msh_writer.hpp"
#include "core/io/vtu_writer.hpp"
#include "core/io/writer.hpp"
#include "core/orchestration/mesh_view.hpp"

#define RM_EXPECT(cond)                                                                        \
  do {                                                                                         \
    if (!(cond)) {                                                                             \
      std::printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond);                             \
      return 1;                                                                                \
    }                                                                                          \
  } while (0)

namespace {

using namespace revmesh;
using io::MeshView;
using io::ZoneConfig;
using io::ZoneType;
using io::WriterStats;

/// Build a small structured box mesh in io layout (i fastest):
/// nodes on a unit cube grid [0,1]^3, ni x nj x nk, optional k wrap.
/// Coordinates are analytic: x = i/(ni-1) etc. (dimensionless [m] box).
struct BoxMesh {
  std::vector<double> x; // [m]
  std::vector<double> y; // [m]
  std::vector<double> z; // [m]
  MeshView view{};       // dimensionless

  /// @param niI,niJ,niK node counts; perK periodic flag
  BoxMesh(int32_t niI, int32_t niJ, int32_t niK, bool perK)
      : x(static_cast<std::size_t>(niI) * static_cast<std::size_t>(niJ) *
          static_cast<std::size_t>(niK)),
        y(x.size()), z(x.size()) {
    const double di = 1.0 / static_cast<double>(niI - 1); // [m]
    const double dj = 1.0 / static_cast<double>(niJ - 1); // [m]
    // k step only meaningful for non-periodic (wrap reuses k=0 plane);
    // for the periodic cylinder-like test we place k on a ring instead
    for (int32_t k = 0; k < niK; ++k) {
      for (int32_t j = 0; j < niJ; ++j) {
        for (int32_t i = 0; i < niI; ++i) {
          const std::size_t flat = static_cast<std::size_t>(
              i + niI * j + niI * niJ * k);
          if (perK) {
            // ring layout: (x,y) on a circle of radius r(j), angle 2pi k/nk
            const double rad = 0.5 + 0.5 * dj * static_cast<double>(j); // [m]
            const double th = 6.283185307179586476925286766559 *
                              static_cast<double>(k) / static_cast<double>(niK);
            x[flat] = rad * std::cos(th);
            y[flat] = rad * std::sin(th);
            z[flat] = di * static_cast<double>(i);
          } else {
            x[flat] = di * static_cast<double>(i);
            y[flat] = dj * static_cast<double>(j);
            z[flat] = 1.0; // box test: flat k plane (z constant per k)
            z[flat] = static_cast<double>(k % 2); // trivial varying z
          }
        }
      }
    }
    view.x = x.data();
    view.y = y.data();
    view.z = z.data();
    view.ni = niI;
    view.nj = niJ;
    view.nk = niK;
    view.kPeriodic = perK;
  }
};

/// @returns a unique temp file name per test invocation
const char* tmpPath(const char* tag) {
  static char buf[3][128];
  static int which = 0;
  which = (which + 1) % 3;
  std::snprintf(buf[static_cast<std::size_t>(which)],
                 sizeof(buf[0]), "test_io_%s_%d.tmp", tag, which);
  return buf[static_cast<std::size_t>(which)];
}

// ---------------------------------------------------------------------------
// Minimal .msh parser (the format the writer itself emits — SPEC S6.1).
// Parses: node count declaration (10 (0 ...)), node coordinates block,
// face count declaration (13 (0 ...)), face lines (cR==0 -> boundary),
// cell count (12 (0 ...)). Used for DoD read-back reconciliation.
// ---------------------------------------------------------------------------

struct MshParse {
  int64_t nodeCount = 0; // dimensionless
  int64_t faceCount = 0; // dimensionless
  int64_t cellCount = 0; // dimensionless
  std::vector<double> px; // [m] node coordinates (x,y,z interleaved)
  int64_t interiorFaces = 0;      // dimensionless cR>0 faces
  int64_t boundaryFaces = 0;      // dimensionless cR==0 faces
  int64_t wrongZoneFaces = 0;     // dimensionless parse sanity
};

/// @brief parse a .msh file written by MshWriter.
/// @returns 0 on success, nonzero on structural mismatch
int parseMsh(const char* path, MshParse& out) {
  std::FILE* f = std::fopen(path, "rb");
  if (f == nullptr) {
    return 1;
  }
  std::fseek(f, 0, SEEK_END);
  const long sz = std::ftell(f);
  std::fseek(f, 0, SEEK_SET);
  std::vector<char> buf(static_cast<std::size_t>(sz > 0 ? sz : 1));
  const std::size_t rd = std::fread(buf.data(), 1u, buf.size(), f);
  std::fclose(f);
  if (rd != buf.size()) {
    return 2;
  }
  std::string text(buf.data(), buf.size());
  const std::size_t npos = std::string::npos;

  // node count: "(10 (0 1 Nn 1 3))" — counts are hex (Fluent .msh
  // convention: all ids/counts hex, coordinates decimal)
  {
    const std::size_t p = text.find("(10 (0 1 ");
    if (p == npos) { return 3; }
    out.nodeCount = std::strtoll(text.c_str() + p + 9, nullptr, 16);
  }
  // nodes block: between "(10 (1 1 ... )(\n" and "))". Manual strtod
  // tokenizer (sscanf over 10^6 lines is the slowest part of the DoD
  // check otherwise). No substr copy — walk the original text.
  {
    const std::size_t p0 = text.find("(10 (1 1 ");
    const std::size_t open = text.find(")(\n", p0);
    const std::size_t end = text.find("))", open);
    if (p0 == npos || open == npos || end == npos) { return 4; }
    out.px.reserve(static_cast<std::size_t>(out.nodeCount * 3));
    const char* p = text.c_str() + open + 3;      // first node line
    const char* const stop = text.c_str() + end;  // closing "))"
    char* after = nullptr;
    while (p < stop) {
      double v[3] = {0, 0, 0};
      for (int c = 0; c < 3; ++c) {
        v[c] = std::strtod(p, &after);
        if (after == p) {
          return 5; // a malformed node line
        }
        p = after; // number end; separators skipped below
      }
      out.px.push_back(v[0]);
      out.px.push_back(v[1]);
      out.px.push_back(v[2]);
      // skip to end-of-line (past spaces and the newline)
      while (p < stop && *p != '\n') { ++p; }
      ++p;
    }
    if (static_cast<int64_t>(out.px.size()) != out.nodeCount * 3) {
      return 6; // node count mismatch
    }
  }
  // face count: "(13 (0 1 Nf 0))" — hex
  {
    const std::size_t p = text.find("(13 (0 1 ");
    if (p == npos) { return 7; }
    out.faceCount = std::strtoll(text.c_str() + p + 9, nullptr, 16);
  }
  // face lines: count all "4 n1 n2 n3 n4 cL cR" lines and classify by
  // cR==0. Plain-C line walk with hand integer parsing — no
  // sscanf/strtoll/strstr (sanitizer-instrumented libc calls are
  // pathologically slow on 10^6-line files; a byte loop is not).
  // Ids are hex (Fluent .msh convention). Also verifies node/cell id
  // bounds. The scan stops at the cell-section marker: the (12 (2 ...)
  // connectivity body also holds "4 n2 n3 ..." -shaped 8-token lines
  // that must not be counted as faces.
  {
    const char* p = text.c_str();
    const char* const end = p + text.size();
    const char* const faceStop = std::strstr(text.c_str(), "\"Cells:\"");
    const char* const scanEnd = (faceStop != nullptr ? faceStop : end);
    int64_t faces = 0;
    // manual hex-integer parse at p; returns false if no hex digit is
    // present; advances *p past the number
    auto parseInt = [&p, end](long long& value) {
      const auto hexVal = [](char c) -> int {
        if (c >= '0' && c <= '9') { return c - '0'; }
        if (c >= 'a' && c <= 'f') { return c - 'a' + 10; }
        return -1;
      };
      if (p >= end || hexVal(*p) < 0) {
        return false;
      }
      unsigned long long v = 0;
      while (p < end) {
        const int d = hexVal(*p);
        if (d < 0) { break; }
        v = v * 16u + static_cast<unsigned long long>(d);
        ++p;
      }
      value = static_cast<long long>(v);
      return true;
    };
    while (p < scanEnd) {
      // advance to the next newline
      while (p < scanEnd && *p != '\n') {
        ++p;
      }
      if (p >= scanEnd) {
        break;
      }
      ++p; // start of the next line
      // face line: "4 n1 n2 n3 n4 cL cR" — the node-count marker "4 " is
      // verified and skipped before the field parse; n1 must start with
      // a hex digit
      const auto isHexDigit = [](char c) {
        return (c >= '0' && c <= '9') || (c >= 'a' && c <= 'f');
      };
      if (p + 2 >= scanEnd || *p != '4' || *(p + 1) != ' ' ||
          !isHexDigit(*(p + 2))) {
        continue; // a header/node/other line
      }
      p += 2; // skip the "4 " marker; p now sits on n1
      long long n[4] = {0, 0, 0, 0};
      long long cL = 0;
      long long cR = 0;
      bool ok = true;
      for (int r = 0; r < 4; ++r) {
        if (!parseInt(n[r])) {
          ok = false;
          break;
        }
        while (p < scanEnd && *p == ' ') {
          ++p; // skip separators
        }
      }
      if (ok) {
        ok = parseInt(cL);
      }
      if (ok) {
        while (p < scanEnd && *p == ' ') {
          ++p;
        }
        ok = parseInt(cR);
      }
      if (!ok) {
        continue; // not a complete face line
      }
      for (int r = 0; r < 4; ++r) {
        if (n[r] < 1 || n[r] > out.nodeCount) {
          return 8; // face references a nonexistent node
        }
      }
      if (cL < 1) {
        return 9; // cL must be a valid cell
      }
      if (cR == 0) {
        out.boundaryFaces += 1;
      } else {
        out.interiorFaces += 1;
      }
      faces += 1;
    }
    if (faces != out.faceCount) {
      return 10; // face count mismatch
    }
  }
  // cell count: "(12 (0 1 Nc 0))" — hex
  {
    const std::size_t p = text.find("(12 (0 1 ");
    if (p == npos) { return 11; }
    out.cellCount = std::strtoll(text.c_str() + p + 9, nullptr, 16);
  }
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ①: .msh read-back reconciliation — node/cell counts match MeshView
// ---------------------------------------------------------------------------

int testMshWriteReadbackReconciles() {
  // 6x5x7 non-periodic box (open k: (6-1)*(5-1)*(7-1) = 120 cells,
  // 6*5*7 = 210 nodes)
  BoxMesh mesh(6, 5, 7, false);
  RM_EXPECT(mesh.view.cellCount() == 5 * 4 * 6);
  RM_EXPECT(mesh.view.nodeCount() == 6 * 5 * 7);

  io::MshWriter w;
  ZoneConfig zones; // defaults: iMin wall, iMax farfield, jMin wall, jMax farfield
  WriterStats st{};
  const char* path = tmpPath("msh1");
  RM_EXPECT(w.write(path, mesh.view, zones, &st) == io::Status::kOk);
  RM_EXPECT(st.nodeCount == mesh.view.nodeCount());
  RM_EXPECT(st.cellCount == mesh.view.cellCount());

  MshParse p;
  const int prc = parseMsh(path, p);
  if (prc != 0) {
    std::printf("  msh1: parseMsh failed rc=%d\n", prc);
  }
  RM_EXPECT(prc == 0);
  RM_EXPECT(p.nodeCount == mesh.view.nodeCount());
  RM_EXPECT(p.cellCount == mesh.view.cellCount());
  RM_EXPECT(p.faceCount == st.faceCount);

  // face bookkeeping: interior + boundary == total; analytic boundary
  // count for an open grid: 2*(ci*cj + ci*ck + cj*ck)
  const int64_t ci = 6 - 1;
  const int64_t cj = 5 - 1;
  const int64_t ck = 7 - 1;
  const int64_t expectedBoundary = 2 * (ci * cj + ci * ck + cj * ck);
  RM_EXPECT(p.boundaryFaces == expectedBoundary);
  RM_EXPECT(p.interiorFaces == p.faceCount - expectedBoundary);

  std::remove(path);
  std::printf("  msh1: nodes=%lld cells=%lld faces=%lld (bnd=%lld) OK\n",
              static_cast<long long>(p.nodeCount),
              static_cast<long long>(p.cellCount),
              static_cast<long long>(p.faceCount),
              static_cast<long long>(p.boundaryFaces));
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ①b: node coordinate round-trip through the read-back (%.17g)
// ---------------------------------------------------------------------------

int testMshNodeCoordinatesRoundTrip() {
  BoxMesh mesh(4, 4, 5, false);
  io::MshWriter w;
  ZoneConfig zones;
  const char* path = tmpPath("msh2");
  RM_EXPECT(w.write(path, mesh.view, zones, nullptr) == io::Status::kOk);

  MshParse p;
  RM_EXPECT(parseMsh(path, p) == 0);
  // all coordinates must round-trip exactly (%.17g guarantees it)
  int64_t bad = 0;
  for (std::size_t idx = 0; idx < p.px.size(); ++idx) {
    if (p.px[idx] != mesh.view.x[idx / 3u]) {
      bad += 1; // compare against the source array (same index)
    }
  }
  // compare with the right component
  bad = 0;
  for (int64_t n = 0; n < p.nodeCount; ++n) {
    const double got[3] = {p.px[static_cast<std::size_t>(3 * n)],
                           p.px[static_cast<std::size_t>(3 * n + 1)],
                           p.px[static_cast<std::size_t>(3 * n + 2)]};
    const double want[3] = {
        mesh.view.x[static_cast<std::size_t>(n)],
        mesh.view.y[static_cast<std::size_t>(n)],
        mesh.view.z[static_cast<std::size_t>(n)]};
    for (int c = 0; c < 3; ++c) {
      if (got[c] != want[c]) {
        bad += 1;
      }
    }
  }
  RM_EXPECT(bad == 0);
  std::remove(path);
  std::printf("  msh2: %.17g coordinate round-trip exact (%lld nodes)\n",
              0.0, static_cast<long long>(p.nodeCount));
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ③: periodicity — 4x4x4 periodic block, wrap faces are interior
// (both cell ids nonzero; no cR=0 pseudo boundary at the periodic wrap)
// ---------------------------------------------------------------------------

int testMshPeriodicWrapFacesInterior() {
  // 4x4x4 periodic ring block: cells = 3*3*4 = 36
  BoxMesh mesh(4, 4, 4, true);
  RM_EXPECT(mesh.view.cellCount() == 3 * 3 * 4);
  RM_EXPECT(mesh.view.cellExtentK() == 4); // wrap closure: 4 cells along k

  io::MshWriter w;
  ZoneConfig zones;
  WriterStats st{};
  const char* path = tmpPath("msh3");
  RM_EXPECT(w.write(path, mesh.view, zones, &st) == io::Status::kOk);

  MshParse p;
  RM_EXPECT(parseMsh(path, p) == 0);

  // Analytic face accounting for a periodic grid (dim d periodic ->
  // every face along that axis is interior):
  //   i faces: (ci-1)*cj*ck interior + 2*cj*ck boundary (i ends open)
  //   j faces: ci*(cj-1)*ck interior + 2*ci*ck boundary (j ends open)
  //   k faces: ci*cj*ck interior, 0 boundary (periodic wrap)
  const int64_t ci = 3;
  const int64_t cj = 3;
  const int64_t ck = 4;
  const int64_t expectedInterior =
      (ci - 1) * cj * ck + ci * (cj - 1) * ck + ci * cj * ck;
  const int64_t expectedBoundary = 2 * cj * ck + 2 * ci * ck;
  RM_EXPECT(p.interiorFaces == expectedInterior);
  RM_EXPECT(p.boundaryFaces == expectedBoundary);
  // the wrap claim: NO boundary face exists at the k wrap (all k faces
  // carry two cell ids). expectedBoundary already excludes them; the
  // parse above counts every cR==0 line — asserting equality proves no
  // pseudo boundary was emitted at the periodic boundary.

  // Face total bookkeeping: every cell has 6 faces; every interior face
  // shared by 2 cells, boundary by 1:
  //   6*cells == 2*interior + boundary (Euler-style check)
  RM_EXPECT(6 * mesh.view.cellCount() ==
            2 * p.interiorFaces + p.boundaryFaces);

  std::remove(path);
  std::printf("  msh3: periodic 4x4x4 wrap faces all interior "
              "(interior=%lld boundary=%lld) OK\n",
              static_cast<long long>(p.interiorFaces),
              static_cast<long long>(p.boundaryFaces));
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ③b: deeper wrap assertion — the wrap face connects the LAST k cell
// to the FIRST k cell of the same (i,j) column (parse the interior-zone
// face block and verify the specific adjacency)
// ---------------------------------------------------------------------------

int testMshWrapFaceLinksLastToFirstColumn() {
  BoxMesh mesh(4, 4, 4, true);
  io::MshWriter w;
  ZoneConfig zones;
  const char* path = tmpPath("msh4");
  RM_EXPECT(w.write(path, mesh.view, zones, nullptr) == io::Status::kOk);

  // read whole file, find interior zone block "(13 (7 "
  std::FILE* f = std::fopen(path, "rb");
  RM_EXPECT(f != nullptr);
  std::string text;
  {
    char chunk[4096];
    std::size_t n = 0;
    while ((n = std::fread(chunk, 1u, sizeof(chunk), f)) > 0) {
      text.append(chunk, n);
    }
    std::fclose(f);
  }
  // cell id of (i,j,k) in the writer's layout: c = 1 + i + ci*(j + cj*k)
  // with ci=cj=3. Wrap cell (0,0,3) has id 1 + 0 + 3*(0 + 3*3) = 28.
  // First cell (0,0,0) has id 1.
  // The wrap face of column (0,0) must have {cL,cR} == {28, 1} (either
  // order — emission writes cL=28, cR=1). Ids are HEX in the file
  // (Fluent .msh convention): 28 dec = "1c", 1 dec = "1".
  bool found = false;
  // search interior face lines: "4 n1 n2 n3 n4 1c 1" (bounded to the face
  // sections — the (12) cell connectivity body also holds 8-token lines)
  const std::size_t cellsAt = text.find("\"Cells:\"");
  const std::size_t scanLimit =
      cellsAt == std::string::npos ? text.size() : cellsAt;
  std::size_t pos = 0;
  while ((pos = text.find("\n4 ", pos)) != std::string::npos) {
    if (pos >= scanLimit) {
      break;
    }
    long long n[4] = {0, 0, 0, 0};
    long long cL = 0;
    long long cR = 0;
    // %llx expects unsigned long long* — parse through unsigned
    // temporaries then cast (hex node/cell ids are positive and small;
    // the release -Wformat/-Werror build requires matching types).
    unsigned long long un[4] = {0, 0, 0, 0};
    unsigned long long ucL = 0;
    unsigned long long ucR = 0;
    if (std::sscanf(text.c_str() + pos + 1,
                    "4 %llx %llx %llx %llx %llx %llx", &un[0], &un[1],
                    &un[2], &un[3], &ucL, &ucR) == 6) {
      for (int q = 0; q < 4; ++q) {
        n[q] = static_cast<long long>(un[q]);
      }
      cL = static_cast<long long>(ucL);
      cR = static_cast<long long>(ucR);
      if (cL == 28 && cR == 1) {
        // verify the 4 nodes lie on the k=0 plane: node ids of k=0
        // plane for i in[0..3],j in[0..3]: 1 + i + 4*j (1-based)
        bool allOnK0 = true;
        for (int q = 0; q < 4; ++q) {
          const long long id = n[q] - 1; // 0-based
          const long long i = id % 4;
          const long long j = (id / 4) % 4;
          const long long kk = id / 16;
          if (kk != 0 || i > 3 || j > 3) {
            allOnK0 = false;
          }
        }
        if (allOnK0) {
          found = true;
        }
      }
    }
    pos += 1;
  }
  RM_EXPECT(found);
  std::remove(path);
  std::printf("  msh4: wrap face (28,1) on k=0 plane found OK\n");
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ②: VTU read-back reconciliation (hand XML parse)
// ---------------------------------------------------------------------------

struct VtuParse {
  int64_t nodeCount = 0; // dimensionless
  int64_t cellCount = 0; // dimensionless
  int64_t hexCount = 0;  // dimensionless type==12 entries
};

/// @brief parse a VTU file written by VtuWriter (counts + spot-check).
/// @returns 0 on success, nonzero on structural mismatch
int parseVtu(const char* path, VtuParse& out) {
  std::FILE* f = std::fopen(path, "rb");
  if (f == nullptr) {
    return 1;
  }
  std::string text;
  char chunk[4096];
  std::size_t n = 0;
  while ((n = std::fread(chunk, 1u, sizeof(chunk), f)) > 0) {
    text.append(chunk, n);
  }
  std::fclose(f);

  const std::size_t npos = std::string::npos;
  // NumberOfPoints / NumberOfCells from the Piece header
  {
    const std::size_t p = text.find("NumberOfPoints=\"");
    if (p == npos) { return 2; }
    out.nodeCount = std::atoll(text.c_str() + p + 16);
    const std::size_t q = text.find("NumberOfCells=\"");
    if (q == npos) { return 3; }
    out.cellCount = std::atoll(text.c_str() + q + 15);
  }
  // types line: count "12 " occurrences in the types DataArray block
  {
    const std::size_t p = text.find("Name=\"types\"");
    const std::size_t end = text.find("</DataArray>", p);
    if (p == npos || end == npos) { return 4; }
    std::size_t pos = p;
    while ((pos = text.find("12 ", pos)) != npos && pos < end) {
      out.hexCount += 1;
      pos += 3;
    }
  }
  // connectivity: count data lines inside the connectivity DataArray.
  // Newlines strictly between the opening tag's newline and the closing
  // "</DataArray>" line are one per cell row (the closing tag's own
  // preceding newline terminates the LAST row, so newline-count == rows).
  {
    const std::size_t p = text.find("Name=\"connectivity\"");
    const std::size_t end = text.find("</DataArray>", p);
    if (p == npos || end == npos) { return 5; }
    std::size_t pos = p;
    int64_t newlines = 0;
    while ((pos = text.find('\n', pos + 1)) != npos && pos < end) {
      newlines += 1;
    }
    // newlines = 1 (end of opening tag line) + N (one per data row)
    const int64_t connLines = newlines - 1;
    if (connLines != out.cellCount) {
      return 6; // connectivity line count mismatch
    }
    // node id bounds check
    std::size_t q = p;
    while ((q = text.find("\n          ", q + 1)) != npos && q < end) {
      long long id[8] = {0, 0, 0, 0, 0, 0, 0, 0};
      if (std::sscanf(text.c_str() + q + 1,
                      " %lld %lld %lld %lld %lld %lld %lld %lld", &id[0],
                      &id[1], &id[2], &id[3], &id[4], &id[5], &id[6],
                      &id[7]) == 8) {
        for (int c = 0; c < 8; ++c) {
          if (id[c] < 0 || id[c] >= out.nodeCount) {
            return 7; // out-of-range connectivity
          }
        }
      }
    }
  }
  return 0;
}

int testVtuWriteReadbackReconciles() {
  BoxMesh mesh(6, 5, 7, false);
  io::VtuWriter w;
  ZoneConfig zones;
  WriterStats st{};
  const char* path = tmpPath("vtu1");
  RM_EXPECT(w.write(path, mesh.view, zones, &st) == io::Status::kOk);
  RM_EXPECT(st.nodeCount == mesh.view.nodeCount());
  RM_EXPECT(st.cellCount == mesh.view.cellCount());

  VtuParse p;
  RM_EXPECT(parseVtu(path, p) == 0);
  RM_EXPECT(p.nodeCount == mesh.view.nodeCount());
  RM_EXPECT(p.cellCount == mesh.view.cellCount());
  RM_EXPECT(p.hexCount == mesh.view.cellCount()); // all cells are hex(12)
  std::remove(path);
  std::printf("  vtu1: nodes=%lld cells=%lld hex=%lld OK\n",
              static_cast<long long>(p.nodeCount),
              static_cast<long long>(p.cellCount),
              static_cast<long long>(p.hexCount));
  return 0;
}

int testVtuPeriodicWrap() {
  BoxMesh mesh(4, 4, 4, true);
  io::VtuWriter w;
  ZoneConfig zones;
  const char* path = tmpPath("vtu2");
  RM_EXPECT(w.write(path, mesh.view, zones, nullptr) == io::Status::kOk);
  VtuParse p;
  RM_EXPECT(parseVtu(path, p) == 0);
  RM_EXPECT(p.cellCount == 3 * 3 * 4); // wrap closure: 4 cells along k
  RM_EXPECT(p.hexCount == p.cellCount);
  std::remove(path);
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ⑤: registry round-trip + error Status paths
// ---------------------------------------------------------------------------

int testWriterRegistry() {
  RM_EXPECT(io::WriterRegistry::hasWriter("msh"));
  RM_EXPECT(io::WriterRegistry::hasWriter("vtu"));
  RM_EXPECT(!io::WriterRegistry::hasWriter("nope"));
  auto msh = io::WriterRegistry::createWriter("msh");
  auto vtu = io::WriterRegistry::createWriter("vtu");
  RM_EXPECT(msh != nullptr);
  RM_EXPECT(vtu != nullptr);
  RM_EXPECT(std::strcmp(msh->name(), "msh") == 0);
  RM_EXPECT(std::strcmp(vtu->name(), "vtu") == 0);
  RM_EXPECT(io::WriterRegistry::createWriter("nope") == nullptr);
  return 0;
}

int testWriterErrorStatuses() {
  io::MshWriter w;
  ZoneConfig zones;
  // invalid mesh view: null pointers
  MeshView bad{};
  RM_EXPECT(w.write("unused.tmp", bad, zones, nullptr) ==
            io::Status::kInvalidMeshView);
  // unopenable path (directory or NUL-ish path)
  MeshView ok{};
  static std::vector<double> xs(8, 0.0), ys(8, 0.0), zs(8, 0.0);
  ok.x = xs.data();
  ok.y = ys.data();
  ok.z = zs.data();
  ok.ni = 2;
  ok.nj = 2;
  ok.nk = 2;
  RM_EXPECT(w.write("/nonexistent-dir/out.msh", ok, zones, nullptr) ==
            io::Status::kCannotOpen);
  // vtu mirrors
  io::VtuWriter wv;
  RM_EXPECT(wv.write("unused.tmp", bad, zones, nullptr) ==
            io::Status::kInvalidMeshView);
  RM_EXPECT(wv.write("/nonexistent-dir/out.vtu", ok, zones, nullptr) ==
            io::Status::kCannotOpen);
  return 0;
}

// ---------------------------------------------------------------------------
// DoD ④: 10^6-cell .msh write timing (recorded, no hard threshold)
// ---------------------------------------------------------------------------

int testMshMillionCellTiming() {
  // 101x65x160 periodic grid: 100*64*160 = 1,024,000 cells
  const int32_t ni = 101, nj = 65, nk = 160;
  BoxMesh mesh(ni, nj, nk, true);
  RM_EXPECT(mesh.view.cellCount() == 100 * 64 * 160);
  RM_EXPECT(mesh.view.cellCount() >= 1000000);

  io::MshWriter w;
  ZoneConfig zones;
  WriterStats st{};
  const auto t0 = std::chrono::steady_clock::now();
  const io::Status s = w.write("bench_msh_1e6.msh", mesh.view, zones, &st);
  const auto t1 = std::chrono::steady_clock::now();
  const double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
  RM_EXPECT(s == io::Status::kOk);
  RM_EXPECT(st.cellCount == 1024000);

  // quick structural check of the big file (counts only)
  MshParse p;
  RM_EXPECT(parseMsh("bench_msh_1e6.msh", p) == 0);
  RM_EXPECT(p.nodeCount == mesh.view.nodeCount());
  RM_EXPECT(p.cellCount == mesh.view.cellCount());

  std::remove("bench_msh_1e6.msh");
  std::printf("  timing: 1.02e6 cells -> %.1f ms (%.2f Mnodes/s incl. parse)\n",
              ms, static_cast<double>(st.nodeCount) / (ms * 1000.0));
  return 0;
}

// ---------------------------------------------------------------------------
// MeshViewData adapter: BlockSet (cylinder stage) -> io MeshView
// ---------------------------------------------------------------------------

int testMeshViewDataAdapter() {
  // build a cylinder block directly (no pipeline dependency in this TU
  // beyond blockset; keep the test L0+L2-light by hand-filling a Block)
  const int32_t ni = 5, nj = 4, nk = 8;
  block::Block blk(ni, nj, nk, false, false, true);
  // analytic fill: same family as the cylinder stage
  const double dTheta =
      6.283185307179586476925286766559 / static_cast<double>(nk); // [rad]
  for (int32_t i = 0; i < ni; ++i) {
    for (int32_t j = 0; j < nj; ++j) {
      const double rad = 1.0 + static_cast<double>(j); // [m]
      for (int32_t k = 0; k < nk; ++k) {
        const double th = dTheta * static_cast<double>(k);
        blk.setNode(i, j, k, rad * std::cos(th), rad * std::sin(th),
                    static_cast<double>(i));
      }
    }
  }
  topology::BlockSet blocks;
  blocks.addBlock(std::move(blk));

  orchestration::MeshViewData mv(blocks.block(0));
  RM_EXPECT(mv.view().nodeCount() == ni * nj * nk);
  RM_EXPECT(mv.view().cellCount() ==
            static_cast<int64_t>(ni - 1) * (nj - 1) * nk); // periodic wrap
  RM_EXPECT(mv.view().kPeriodic);

  // write through the adapter and reconcile
  io::MshWriter w;
  ZoneConfig zones;
  WriterStats st{};
  const char* path = tmpPath("msh5");
  RM_EXPECT(w.write(path, mv.view(), zones, &st) == io::Status::kOk);
  MshParse p;
  RM_EXPECT(parseMsh(path, p) == 0);
  RM_EXPECT(p.nodeCount == mv.view().nodeCount());
  RM_EXPECT(p.cellCount == mv.view().cellCount());
  // wrap: no boundary faces at k (interior everywhere along k)
  const int64_t ci = ni - 1;
  const int64_t cj = nj - 1;
  const int64_t expectedBoundary = 2 * cj * nk + 2 * ci * nk;
  RM_EXPECT(p.boundaryFaces == expectedBoundary);
  std::remove(path);
  return 0;
}

// ---------------------------------------------------------------------------
// Zone marking: boundary faces land in the right zone type code
// ---------------------------------------------------------------------------

int testMshZoneMarkingChangesBoundaryTypes() {
  BoxMesh mesh(4, 4, 4, false);
  io::MshWriter w;
  ZoneConfig zones; // defaults: iMin wall, iMax farfield, jMin wall,
                    // jMax farfield, kMin wall, kMax wall (open grid)
  const char* path = tmpPath("msh6");
  RM_EXPECT(w.write(path, mesh.view, zones, nullptr) == io::Status::kOk);

  std::FILE* f = std::fopen(path, "rb");
  RM_EXPECT(f != nullptr);
  std::string text;
  char chunk[4096];
  std::size_t n = 0;
  while ((n = std::fread(chunk, 1u, sizeof(chunk), f)) > 0) {
    text.append(chunk, n);
  }
  std::fclose(f);

  // Zone ids are per-slot fixed (write.py precedent): slot order
  // 0=inlet(zone 3), 1=outlet(4), 2=wall(5), 3=farfield(6), interior(7).
  // Default marking on an OPEN grid: wall slot (zone 5) carries the
  // iMin/jMin/kMin/kMax faces; farfield slot (zone 6) the iMax/jMax
  // faces; interior zone 7 holds the interior faces. inlet/outlet
  // (zones 3/4) stay empty under default marking.
  RM_EXPECT(text.find("(13 (5 ") != std::string::npos);   // wall zone exists
  RM_EXPECT(text.find("(13 (6 ") != std::string::npos);   // farfield exists
  RM_EXPECT(text.find("(13 (7 ") != std::string::npos);   // interior exists
  // inlet(3)/outlet(4) zones empty under default marking
  RM_EXPECT(text.find("(13 (3 ") == std::string::npos);
  RM_EXPECT(text.find("(13 (4 ") == std::string::npos);
  // wall zone carries Fluent bc type 3, farfield 9, interior 2
  RM_EXPECT(text.find(" 3 0)(") != std::string::npos);  // a bc=3 zone header
  RM_EXPECT(text.find(" 9 0)(") != std::string::npos);  // a bc=9 zone header
  RM_EXPECT(text.find(" 2 0)(") != std::string::npos);  // a bc=2 zone header
  // zone declarations present (45) — write.py naming convention
  RM_EXPECT(text.find("(45 (3 velocity-inlet inlet)())") != std::string::npos);
  RM_EXPECT(text.find("(45 (5 wall wall)())") != std::string::npos);
  RM_EXPECT(text.find("(45 (6 pressure-far-field farfield)())") !=
            std::string::npos);
  RM_EXPECT(text.find("(45 (7 interior interior)())") != std::string::npos);
  std::remove(path);
  return 0;
}

} // namespace

int main() {
  RM_EXPECT(testMshWriteReadbackReconciles() == 0);        // DoD ①
  RM_EXPECT(testMshNodeCoordinatesRoundTrip() == 0);       // DoD ① precision
  RM_EXPECT(testMshPeriodicWrapFacesInterior() == 0);      // DoD ③
  RM_EXPECT(testMshWrapFaceLinksLastToFirstColumn() == 0); // DoD ③ deep
  RM_EXPECT(testVtuWriteReadbackReconciles() == 0);        // DoD ②
  RM_EXPECT(testVtuPeriodicWrap() == 0);                  // DoD ② periodic
  RM_EXPECT(testWriterRegistry() == 0);                   // DoD ⑤ registry
  RM_EXPECT(testWriterErrorStatuses() == 0);               // DoD ⑤ errors
  RM_EXPECT(testMshMillionCellTiming() == 0);             // DoD ④ timing
  RM_EXPECT(testMeshViewDataAdapter() == 0);              // adapter
  RM_EXPECT(testMshZoneMarkingChangesBoundaryTypes() == 0); // zones
  std::printf("test_io: all assertion groups passed\n");
  return 0;
}
