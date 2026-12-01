#!/usr/bin/env python3
"""RevMesh Python binding tests (TP-12) — run directly (no ctest).

Usage (on NCS, after ./scripts/build.sh test or debug):
    python3 tests/test_bindings.py            # clean library (release build)
    REVMESH_LIB_DIR=build-release python3 tests/test_bindings.py

Against an ASan-instrumented library the leak test needs the ASan runtime
preloaded AND a small quarantine (the default ~256MB-per-thread free
quarantine alone explains >200MB of apparent RSS growth on 100 alloc/free
cycles — it caches freed memory, it is not a leak; the binding itself is
leak-free: 0.1MB growth on the release library and a clean C++
LeakSanitizer pass on an equivalent 100x generate+write C++ loop):
    LD_PRELOAD=$(gcc -print-file-name=libasan.so) \
    ASAN_OPTIONS=detect_leaks=0:quarantine_size_mb=8 \
    python3 tests/test_bindings.py

Covers:
  (1) F1 cylinder generate -> node/cell counts match the C++ accounting
      ((nAxial+1)*(nRadial+1)*nTheta nodes, nAxial*nRadial*nTheta cells)
      and the quality() dict carries the six-metric fields;
  (2) profile-input generate -> write_fluent -> meshio read-back
      reconciliation (node/hex counts); skipped when meshio is absent;
  (3) memory-leak check: 100 generate+write cycles, RSS growth < 50 MB
      (a handle leak would grow linearly with the cycle count);
  (4) parameter-sweep smoke: 10 different nTheta cylinder generations all
      succeed (the first-class API use case, DEVELOPMENT §1.2).
"""

import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "python"))

import revmesh  # noqa: E402

FAILURES = []


def check(name, ok, detail=""):
    print("%-58s %s %s" % (name, "PASS" if ok else "FAIL", detail))
    if not ok:
        FAILURES.append(name)


def rss_mb() -> float:
    with open("/proc/self/status") as f:
        for line in f:
            if line.startswith("VmRSS:"):
                return float(line.split()[1]) / 1024.0
    return 0.0


def test_cylinder_counts():
    cfg = revmesh.Config(
        **{
            "geometry.rIn": 1.0,
            "geometry.rOut": 5.0,
            "geometry.zLen": 2.0,
            "resolution.nTheta": 16,
            "resolution.nRadial": 8,
            "resolution.nAxial": 6,
        }
    )
    mesh = revmesh.generate(cfg)
    # C++ CylinderStage accounting: nodes=(nAxial+1)(nRadial+1)nTheta,
    # cells=nAxial*nRadial*nTheta (periodic K closure).
    exp_nodes = (6 + 1) * (8 + 1) * 16
    exp_cells = 6 * 8 * 16
    check("F1 nodes == C++ accounting", mesh.node_count == exp_nodes,
          "got %d want %d" % (mesh.node_count, exp_nodes))
    check("F1 cells == C++ accounting", mesh.cell_count == exp_cells,
          "got %d want %d" % (mesh.cell_count, exp_cells))
    q = mesh.quality()
    six = ("jacobianMin", "skewnessMax", "orthogonalityMin", "totalVolume",
           "firstLayerThicknessMin", "volumeSmoothnessMax")
    check("quality dict six metrics present", all(k in q for k in six),
          "keys=%s" % sorted(q))
    check("quality cellCount matches", q["cellCount"] == exp_cells,
          "got %s want %d" % (q["cellCount"], exp_cells))
    check("quality allPassed flag ok", q["allPassed"] == 1.0,
          "allPassed=%s failed=%s" % (q["allPassed"], q["failedCellCount"]))
    mesh.close()
    cfg.close()


def test_profile_write_meshio():
    cfg = revmesh.make_cylinder_profile(r_in=1.0, z_len=2.0)
    mesh = revmesh.generate(cfg)
    exp_nodes, exp_cells = mesh.node_count, mesh.cell_count
    out = os.path.join(tempfile.mkdtemp(prefix="revmesh_bind_"), "f1.msh")
    mesh.write_fluent(out)
    mesh.close()
    cfg.close()
    check("write_fluent produced a file", os.path.exists(out),
          "path=%s size=%d" % (out, os.path.getsize(out)))
    try:
        import meshio  # noqa: F401
    except ImportError:
        print("meshio not installed -> meshio read-back check SKIPPED")
        return
    m = meshio.read(out)
    hexes = [c for c in m.cells if c.type in ("hexahedron", "hexahedron64") if hasattr(c, "type")] if False else \
        [c for c in m.cells if getattr(c, "type", None) in ("hexahedron",)]
    n_hex = sum(len(c.data) for c in hexes)
    check("meshio node reconciliation", len(m.points) == exp_nodes,
          "got %d want %d" % (len(m.points), exp_nodes))
    check("meshio hex reconciliation", n_hex == exp_cells,
          "got %d want %d" % (n_hex, exp_cells))


def test_leak():
    rss0 = rss_mb()
    for i in range(100):
        cfg = revmesh.make_cylinder_profile(r_in=1.0, z_len=1.0 + 0.01 * i)
        mesh = revmesh.generate(cfg)
        out = os.path.join(tempfile.gettempdir(), "revmesh_leak_%d.msh" % (i % 10))
        mesh.write_fluent(out)
        mesh.close()
        cfg.close()
    growth = rss_mb() - rss0
    check("100x generate+write RSS growth < 50MB", growth < 50.0,
          "growth=%.1f MB (rss0=%.1f)" % (growth, rss0))


def test_sweep():
    for n_theta in range(8, 28, 2):
        cfg = revmesh.Config(
            **{
                "profile.enabled": 1,
                "resolution.nTheta": n_theta,
                "resolution.nRadial": 6,
            }
        )
        cfg._add_line(1.0, 0.0, 1.0, 3.0)
        mesh = revmesh.generate(cfg)
        mesh.close()
        cfg.close()
    check("parameter sweep 10 nTheta values all generated", True,
          "nTheta=8..26 step2")


def main():
    print("revmesh python binding tests (ctypes route, TP-12)")
    print("library: %s" % revmesh.library_path())
    test_cylinder_counts()
    test_profile_write_meshio()
    test_leak()
    test_sweep()
    print()
    if FAILURES:
        print("FAILED: %s" % ", ".join(FAILURES))
        return 1
    print("ALL PYTHON BINDING TESTS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
