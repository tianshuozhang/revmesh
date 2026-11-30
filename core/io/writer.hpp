// RevMesh L0/io — writer interface + writer registry + MeshView data contract
// (SPEC_ALGORITHMS.md S6 output formats; DEVELOPMENT.md §4.1 L0 boundary:
// this header includes NO upper-layer headers; §4.3: io is one of the two
// M1 registries because >= 2 writers exist from M1 (.msh + VTU)).
//
// IO Status: DEVELOPMENT.md §4.6.5 requires error codes centrally defined
// per layer; io carries its own L0 enum here (mirroring topology::Status
// precedent — L2 cannot be included from L0).
//
// MeshView: pure pointers + extents + periodicity flag. Deliberately
// independent of core/block::Block (same discipline as the quality module
// header comment): the pipeline-side adapter lives at L2
// (core/orchestration/mesh_view.hpp) — this is the embryo of the frozen
// io data contract for docs/API_CONTRACTS.md (TP-6).
#pragma once

#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <string>
#include <unordered_map>

namespace revmesh {
namespace io {

/// L0/io error codes (all dimensionless).
enum class Status {
  kOk = 0,          // file written successfully
  kCannotOpen,      // output path could not be opened for writing
  kWriteFailed,     // underlying stream/file reported a write error
  kInvalidMeshView, // malformed MeshView (null pointers / bad extents)
};

/// Human-readable name of an io Status value (CLI/test reporting).
/// @param s status to name
/// @returns static string, never null
inline const char* statusName(Status s) noexcept {
  switch (s) {
  case Status::kOk:
    return "kOk";
  case Status::kCannotOpen:
    return "kCannotOpen";
  case Status::kWriteFailed:
    return "kWriteFailed";
  case Status::kInvalidMeshView:
    return "kInvalidMeshView";
  }
  return "kUnknown";
}

/// Face-zone kind for boundary marking (SPEC S6.1: inlet/outlet/wall/
/// farfield zone assignment comes from user zone-marking configuration;
/// per the same SPEC, M1 keeps the periodic pair interior — no pseudo
/// boundary zone is emitted at the circumferential wrap).
enum class ZoneType : std::uint8_t {
  kInterior = 0, // internal faces (both sides have a cell)
  kInlet,        // velocity-inlet type boundary faces
  kOutlet,       // pressure-outlet type boundary faces
  kWall,         // wall type boundary faces
  kFarField,     // far-field / pressure-far-field boundary faces
};

/// @brief Pure-pointer hexahedral mesh view — the L0 io data contract.
/// @note Layout convention (io frozen contract): node (i,j,k) of an
///       ni x nj x nk node grid is stored at flat index
///       i + ni * j + (ni * nj) * k (i fastest; K dimension is the
///       circumferential one). Cell corner c (0..7) of cell (i,j,k):
///       xi = c&1, eta = (c>>1)&1, zeta = (c>>2)&1 (VTK/Fluent hex
///       face-sweeping order) → node (i+xi, j+eta, k+zeta), with the
///       k+1 plane wrapped modulo nk when kPeriodic (the wrap cell spans
///       nodes nk-1 -> 0; cells along k number nk if periodic, else nk-1).
/// @note Boundary-marker explanation: MeshView itself carries no boundary
///       lists — which 6-logical-face of the grid is inlet/outlet/wall/
///       farfield is decided by the caller's zone-marking configuration
///       (ZoneConfig below); L0 io stays free of pipeline Config.
struct MeshView {
  const double* x = nullptr; // [m] SoA node X coordinates, nodeCount entries
  const double* y = nullptr; // [m] SoA node Y coordinates, same count
  const double* z = nullptr; // [m] SoA node Z coordinates, same count
  int32_t ni = 0;            // dimensionless node count along i (axial)
  int32_t nj = 0;            // dimensionless node count along j (radial)
  int32_t nk = 0;            // dimensionless node count along k (circumferential)
  bool kPeriodic = false;     // dimensionless: k=nk-1 plane wraps onto k=0

  /// @returns total node count = ni*nj*nk, dimensionless
  /// @note int64: totals can exceed int32 on 10^8-node meshes (§1.1 scale)
  constexpr int64_t nodeCount() const noexcept {
    return static_cast<int64_t>(ni) * static_cast<int64_t>(nj) *
           static_cast<int64_t>(nk);
  }

  /// @returns cell count along k: nk if periodic (wrap closure),
  ///          nk-1 otherwise
  constexpr int32_t cellExtentK() const noexcept {
    return kPeriodic ? nk : nk - 1;
  }

  /// @returns total cell count = (ni-1)*(nj-1)*cellExtentK, dimensionless
  constexpr int64_t cellCount() const noexcept {
    return static_cast<int64_t>(ni - 1) * static_cast<int64_t>(nj - 1) *
           static_cast<int64_t>(cellExtentK());
  }

  /// @brief structural validity of the view (raw user data can never
  ///        abort a writer — §4.6.5).
  /// @returns true iff pointers are non-null and extents >= 2 (>= 1 for
  ///          periodic k)
  constexpr bool valid() const noexcept {
    if (x == nullptr || y == nullptr || z == nullptr) {
      return false;
    }
    if (ni < 2 || nj < 2) {
      return false;
    }
    return kPeriodic ? (nk >= 1) : (nk >= 2);
  }
};

/// Zone-marking configuration: which logical 6-face of the grid is which
/// boundary kind (SPEC S6.1: "boundary zones assigned per user Config").
/// All six logical faces must carry a BOUNDARY kind (kInterior marks make
/// no sense on an outer face — interior faces between cells are generated
/// automatically by the writer and never configured). For a k-periodic
/// mesh the k faces are not boundaries at all (the wrap is interior,
/// SPEC S6.1) and kMinFace/kMaxFace are ignored.
struct ZoneConfig {
  ZoneType iMinFace = ZoneType::kWall;     // i=0 logical face (upstream)
  ZoneType iMaxFace = ZoneType::kFarField; // i=ni-1 logical face (downstream)
  ZoneType jMinFace = ZoneType::kWall;     // j=0 logical face (near body)
  ZoneType jMaxFace = ZoneType::kFarField; // j=nj-1 logical face (far field)
  ZoneType kMinFace = ZoneType::kWall;     // k=0 face (open grids only)
  ZoneType kMaxFace = ZoneType::kWall;     // k=nk-1 face (open grids only)
};

/// Writer output statistics (machine-readable account for DoD
/// reconciliation: node/cell totals as written).
struct WriterStats {
  int64_t nodeCount = 0; // dimensionless nodes written
  int64_t cellCount = 0; // dimensionless hex cells written
  int64_t faceCount = 0; // dimensionless faces written (msh only; 0 for vtu)
  int64_t boundaryFaceCount = 0; // dimensionless cR=0 faces (msh only)
};

/// @brief Abstract output writer (DEVELOPMENT.md §4.1 rule 4: writers are
///        pure functions — no global state, no config reads beyond the
///        explicit arguments).
/// @note Deliberately a plain virtual interface (§4.2 review decision:
///       no CRTP); write() is called O(1) times per mesh so virtual
///       dispatch is noise relative to O(10^7) node writes.
class Writer {
public:
  virtual ~Writer() = default;

  /// @brief write the mesh to a file path.
  /// @param path output file path (writer opens it read/write; must not
  ///        silently overwrite on failure — a failed open is kCannotOpen)
  /// @param mesh pure-pointer hexahedral mesh view
  /// @param zones boundary zone marking configuration
  /// @param stats optional sink receiving the write accounting (may be null)
  /// @returns kOk or an error Status; never throws (§4.6.2)
  virtual Status write(const char* path, const MeshView& mesh,
                       const ZoneConfig& zones, WriterStats* stats) = 0;

  /// @returns the registry name of this writer format [dimensionless]
  virtual const char* name() const noexcept = 0;
};

/// @brief Per-TU builtin registration hooks (one per writer cpp). These
///        exist because static-registration initializers in archive
///        members are not pulled into the link unless the member's symbol
///        is referenced (the classic static-library/registry problem):
///        createWriter() calls BOTH hooks, forcing the linker to pull
///        both writer translation units into any binary that creates a
///        writer through the registry.
/// @post after the call, this writer's factory is registered under its
///       format name (idempotent — re-registration overwrites).
/// @note declared here (not in each writer header) to avoid include
///       cycles: writer.hpp must not include msh_writer.hpp /
///       vtu_writer.hpp, which include writer.hpp.
bool registerMshWriterImpl();
bool registerVtuWriterImpl();

/// @brief Writer registry (DEVELOPMENT.md §4.3 — io is one of the two M1
///        registries). Maps format names ("msh", "vtu") to factory
///        functions. The registry table is the sanctioned §4.3 mechanism
///        (the singletons ban of §4.6.2 targets global user state, not
///        the registry table itself).
/// @note Usage: auto w = createWriter("msh"); w->write(...).
///        A std::unique_ptr return keeps new/delete out of caller hands
///        (§4.6.2 raw new/delete ban — the factory is the owning boundary).
class WriterRegistry {
public:
  using Factory = std::function<std::unique_ptr<Writer>()>;

  /// @brief register a factory under a format name.
  /// @param format format name ("msh", "vtu")
  /// @param factory zero-argument factory producing a Writer
  /// @post createWriter(format) will produce instances of this factory;
  ///       a duplicate name overwrites the earlier registration (explicit
  ///       last-one-wins; no silent ignore — §4.4)
  static void registerWriter(const char* format, Factory factory) {
    auto& map = instance();
    map[std::string(format)] = std::move(factory);
  }

  /// @brief instantiate a writer by format name.
  /// @param format registry name (e.g. "msh")
  /// @returns a new Writer instance, or nullptr for an unknown name
  ///          (explicit failure — caller surfaces it as an error, §4.4)
  /// @note ensureBuiltinRegistered() is called first so the builtin
  ///       writers register even when this TU is the only io reference
  ///       the final binary links (static-archive member pull, see the
  ///       registerXxxImpl() notes above).
  static std::unique_ptr<Writer> createWriter(const char* format) {
    ensureBuiltinRegistered();
    auto& map = instance();
    const auto it = map.find(std::string(format));
    if (it == map.end()) {
      return nullptr;
    }
    return it->second();
  }

  /// @returns true iff the format name is registered (true predicate,
  ///         allowed to be bool — §4.6.5)
  static bool hasWriter(const char* format) {
    ensureBuiltinRegistered();
    return instance().find(std::string(format)) != instance().end();
  }

private:
  /// @brief one-shot builtin writer registration (idempotent; the flag
  ///        is set even if a registration call fails, to keep call
  ///        counts stable)
  static void ensureBuiltinRegistered() {
    static const bool done = registerMshWriterImpl() &&
                             registerVtuWriterImpl();
    (void)done; // the calls themselves are the point
  }

  /// @returns the single registry table (Meyer's singleton — a static
  ///          std::unordered_map; this table is the §4.3-sanctioned
  ///          mechanism, not banned global user state)
  static std::unordered_map<std::string, Factory>& instance() {
    static std::unordered_map<std::string, Factory> map;
    return map;
  }
};

} // namespace io
} // namespace revmesh
