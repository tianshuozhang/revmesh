"""RevMesh Python API — ctypes thin wrapper over the C binding (TP-12).

Parameter sweeps are a first-class API use case (DEVELOPMENT.md §1.2):
construct a :class:`Config` dict-style, call :func:`generate`, inspect
:class:`Mesh` quality and write .msh/.vtu outputs — all from Python,
no compilation by the caller.

Route note: pybind11 is unavailable on the target NCS host (Python 3.9.9,
no wheel installable from the intranet mirror), so the binding is a plain
C API (bindings/revmesh_py.cpp, revmesh_shared target) consumed with the
standard-library :mod:`ctypes` — zero third-party dependencies.
"""

from __future__ import annotations

import ctypes
import os
from typing import Dict, List, Sequence, Tuple

__all__ = ["Config", "Mesh", "generate", "make_cylinder_profile", "library_path"]

# ---------------------------------------------------------------------------
# Shared-library loading
# ---------------------------------------------------------------------------

_LIB_NAMES = ("librevmesh_shared.so",)


def library_path() -> str:
    """Return the resolved path of the loaded RevMesh shared library."""
    return str(_LIB._name)


def _load_library() -> ctypes.CDLL:
    """Load librevmesh_shared.so from a build directory.

    Search order: $REVMESH_LIB_DIR, then sibling build-* directories of the
    repository root (two levels above this file).
    """
    candidates: List[str] = []
    env = os.environ.get("REVMESH_LIB_DIR")
    if env:
        candidates.append(env)
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    for build in ("build-debug", "build-test", "build-release", "build"):
        candidates.append(os.path.join(root, build))
    for name in _LIB_NAMES:
        for cand in candidates:
            path = os.path.join(cand, name)
            if os.path.exists(path):
                return ctypes.CDLL(path)
    raise ImportError(
        "librevmesh_shared.so not found (looked in $REVMESH_LIB_DIR and "
        "build-* directories under the repository root; "
        "set REVMESH_LIB_DIR or build via ./scripts/build.sh)"
    )


_LIB = _load_library()


def _declare(prototype: Dict[str, List]) -> None:
    """Declare C prototypes on the CDLL (argtypes list per name)."""
    for name, argtypes in prototype.items():
        fn = getattr(_LIB, name)
        fn.argtypes = argtypes
        fn.restype = None if argtypes is None else None


# C prototypes (mirrors bindings/revmesh_py.cpp; all returns are ints/handles)
_LIB.rm_config_new.restype = ctypes.c_void_p
_LIB.rm_config_free.argtypes = [ctypes.c_void_p]
_LIB.rm_config_set.argtypes = [ctypes.c_void_p, ctypes.c_char_p, ctypes.c_double]
_LIB.rm_config_set.restype = ctypes.c_int
_LIB.rm_config_add_line.argtypes = [
    ctypes.c_void_p,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_double,
]
_LIB.rm_config_add_line.restype = ctypes.c_int
_LIB.rm_config_add_arc.argtypes = [
    ctypes.c_void_p,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_double,
    ctypes.c_double,
]
_LIB.rm_config_add_arc.restype = ctypes.c_int
_LIB.rm_config_validate.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_int,
]
_LIB.rm_config_validate.restype = ctypes.c_int
_LIB.rm_generate.argtypes = [ctypes.c_void_p]
_LIB.rm_generate.restype = ctypes.c_void_p
_LIB.rm_mesh_free.argtypes = [ctypes.c_void_p]
_LIB.rm_mesh_node_count.argtypes = [ctypes.c_void_p]
_LIB.rm_mesh_node_count.restype = ctypes.c_int64
_LIB.rm_mesh_cell_count.argtypes = [ctypes.c_void_p]
_LIB.rm_mesh_cell_count.restype = ctypes.c_int64
_LIB.rm_mesh_write.argtypes = [
    ctypes.c_void_p,
    ctypes.c_char_p,
    ctypes.c_char_p,
]
_LIB.rm_mesh_write.restype = ctypes.c_int
_LIB.rm_mesh_quality.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_double)]

# rm_mesh_quality writes these many doubles (see bindings/revmesh_py.cpp).
_QUALITY_FIELDS = (
    "cellCount",
    "failedCellCount",
    "jacobianMin",
    "skewnessMax",
    "orthogonalityMin",
    "totalVolume",
    "firstLayerThicknessMin",
    "firstLayerThicknessMedian",
    "volumeSmoothnessMax",
    "thresholdJacobian",
    "thresholdSkewness",
    "thresholdOrthogonality",
    "allPassed",
)

# Scalar Config fields accepted by Config(...) (see rm_config_set).
_CONFIG_FIELDS = (
    "geometry.rIn",
    "geometry.rOut",
    "geometry.zLen",
    "resolution.nTheta",
    "resolution.nRadial",
    "resolution.nAxial",
    "profile.enabled",
    "profile.h1",
    "profile.hTarget",
    "profile.hSurface",
    "profile.scale",
)

_STATUS_NAMES = {
    0: "kOk",
    1: "kInvalidConfig",
    2: "kGenerationFailed",
    3: "kQualityNotChecked",
    4: "kQualityFailed",
    5: "kStageError",
}


def _status_name(code: int) -> str:
    return _STATUS_NAMES.get(code, "kUnknown(%d)" % code)


class ConfigError(ValueError):
    """Raised when Config validation fails (the failing field is reported)."""


class GenerationError(RuntimeError):
    """Raised when the generation pipeline returns a non-kOk status."""


class WriteError(RuntimeError):
    """Raised when a mesh writer returns a non-kOk status."""


class Config:
    """Pipeline configuration (L2 Config, S7 defaults).

    Args follow the layered schema; unknown keys are rejected explicitly
    (no silent ignore, DEVELOPMENT §4.4):

    * ``geometry.rIn`` / ``geometry.rOut`` / ``geometry.zLen`` — cylinder
      path [m] (active when ``profile.enabled`` is false/absent);
    * ``profile.enabled`` — 1 switches to the block2d -> sweep path, where
      ``geometry.rOut`` becomes the far-field radius and the inner boundary
      is the ``lines``/``arcs`` chain;
    * ``profile.h1`` / ``profile.hTarget`` / ``profile.hSurface`` /
      ``profile.scale`` — profile-path knobs [m] (scale 0 = derive);
    * ``resolution.nTheta`` / ``resolution.nRadial`` / ``resolution.nAxial``
      — node counts (nAxial is unused by the sweep path — the axial table
      comes from hTarget + corner alignment).
    """

    def __init__(
        self,
        *,
        lines: Sequence[Tuple[float, float, float, float]] = (),
        arcs: Sequence[Tuple[float, float, float, float, float]] = (),
        **kwargs,
    ) -> None:
        unknown = [k for k in kwargs if k not in _CONFIG_FIELDS]
        if unknown:
            raise ConfigError("unknown config fields: %s" % ", ".join(unknown))
        self._handle = _LIB.rm_config_new()
        if not self._handle:
            raise MemoryError("rm_config_new failed")
        try:
            for field, value in kwargs.items():
                self._set(field, float(value))
            for r0, z0, r1, z1 in lines:
                self._add_line(float(r0), float(z0), float(r1), float(z1))
            for cr, cz, radius, a0, a1 in arcs:
                self._add_arc(float(cr), float(cz), float(radius), float(a0), float(a1))
        except Exception:
            self.close()
            raise

    def _set(self, field: str, value: float) -> None:
        rc = _LIB.rm_config_set(self._handle, field.encode(), value)
        if rc != 0:
            raise ConfigError("unknown config field '%s' (rc=%d)" % (field, rc))

    def _add_line(self, r0: float, z0: float, r1: float, z1: float) -> None:
        rc = _LIB.rm_config_add_line(self._handle, r0, z0, r1, z1)
        if rc != 0:
            raise ConfigError("add_line failed (rc=%d)" % rc)

    def _add_arc(self, cr: float, cz: float, radius: float, a0: float, a1: float) -> None:
        rc = _LIB.rm_config_add_arc(self._handle, cr, cz, radius, a0, a1)
        if rc != 0:
            raise ConfigError("add_arc failed (rc=%d)" % rc)

    def validate(self) -> None:
        """Validate now; raises ConfigError naming the failing field."""
        buf = ctypes.create_string_buffer(128)
        rc = _LIB.rm_config_validate(self._handle, buf, buf._length_)
        if rc != 0:
            raise ConfigError("invalid config: %s" % buf.value.decode())

    def close(self) -> None:
        handle = getattr(self, "_handle", None)
        if handle:
            _LIB.rm_config_free(handle)
            self._handle = None

    def __enter__(self) -> "Config":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass


class Mesh:
    """Generated mesh: quality report, counts, .msh/.vtu output."""

    def __init__(self, handle) -> None:
        self._handle = handle  # owned; ctypes keeps the pointer opaque

    @property
    def node_count(self) -> int:
        """Total node count over all blocks (dimensionless)."""
        return int(_LIB.rm_mesh_node_count(self._handle))

    @property
    def cell_count(self) -> int:
        """Total hex cell count over all blocks (dimensionless)."""
        return int(_LIB.rm_mesh_cell_count(self._handle))

    def quality(self) -> Dict[str, float]:
        """Full QualityReport as a dict (six metrics + counts + thresholds)."""
        buf = (ctypes.c_double * len(_QUALITY_FIELDS))()
        _LIB.rm_mesh_quality(self._handle, buf)
        return dict(zip(_QUALITY_FIELDS, map(float, buf)))

    def write_fluent(self, path: str) -> None:
        """Write a Fluent ASCII .msh via the L0 writer registry."""
        self._write(path, "msh")

    def write_vtu(self, path: str) -> None:
        """Write a VTK XML UnstructuredGrid .vtu via the writer registry."""
        self._write(path, "vtu")

    def _write(self, path: str, fmt: str) -> None:
        rc = _LIB.rm_mesh_write(self._handle, path.encode(), fmt.encode())
        if rc != 0:
            raise WriteError("write %s as %s failed (rc=%d)" % (path, fmt, rc))

    def close(self) -> None:
        handle = getattr(self, "_handle", None)
        if handle:
            _LIB.rm_mesh_free(handle)
            self._handle = None

    def __enter__(self) -> "Mesh":
        return self

    def __exit__(self, *exc) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass


def generate(config: Config) -> Mesh:
    """Run the generation + quality pipeline; returns a :class:`Mesh`.

    Raises GenerationError when the L2 pipeline returns a non-kOk status
    (explicit failure, never a half-generated mesh).
    """
    config.validate()
    handle = _LIB.rm_generate(config._handle)
    if not handle:
        raise GenerationError("pipeline failed (see Config; status != kOk)")
    return Mesh(handle)


def make_cylinder_profile(r_in: float, z_len: float) -> Config:
    """Convenience: cylinder inner-boundary profile (two line segments).

    The chain (r_in, 0) -> (r_in, z_len) is a single straight segment along
    z at constant radius r_in; the far-field radius comes from
    ``geometry.rOut`` (set it via ``Config(..., **{"geometry.rOut": ...})``
    or the S7 default 20).
    """
    return Config(
        lines=[(r_in, 0.0, r_in, z_len)],
        **{"profile.enabled": 1},
    )
