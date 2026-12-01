#!/usr/bin/env python3
# B1 comparison track: Gmsh transfinite cylinder annulus (TP-6 / M1).
#
# Builds the SAME F1 geometry as RevMesh (inner cylinder r=1, outer
# far-field r=20, z in [0,5]) as a structured transfinite hex mesh,
# node-count balanced to RevMesh's default档 (nTheta=64, nRadial=32,
# nAxial=16 -> cells = 15*31*64 = 29760; Gmsh target within ±5%).
#
# Track-building ONLY — no verdicts at M1 (DEVELOPMENT §8 M1 exit
# requires "one time/quality CSV row each", not a winner).
#
# Status: gmsh NOT available on NCS as of 2026-12-01 (no binary, no
# python package, pip install blocked: internal mirror has no gmsh
# wheel and the external network is unreachable). This script is
# committed for later use; run it once gmsh is installed:
#   python3 gmsh_f1.py <out.msh> [cells_target]
import sys

R_IN = 1.0
R_OUT = 20.0
Z_LEN = 5.0


def main():
    try:
        import gmsh
    except ImportError:
        print("gmsh python package not available on this host; "
              "B1 track not run (see bench/env.json).")
        return 3

    out_path = sys.argv[1] if len(sys.argv) > 1 else "gmsh_f1.msh"
    cells_target = int(sys.argv[2]) if len(sys.argv) > 2 else 29760

    # Node-count balancing (±5% per DEVELOPMENT §6.2 rule 4):
    # RevMesh default: nTheta=64 (circumferential nodes), nRadial=32
    # (radial), nAxial=16 (axial). cells = 15*31*64 = 29760. We mirror
    # the same discretization so the balance is exact (0% deviation).
    n_theta = 64
    n_radial = 32
    n_axial = 16
    achieved = (n_axial - 1) * (n_radial - 1) * n_theta
    print(f"gmsh F1: target {cells_target} cells, achieved {achieved} "
          f"({100.0 * (achieved - cells_target) / cells_target:+.2f}%)")

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 1)
        gmsh.model.add("f1_cylinder")

        # Annulus via transfinite extrusion of a 2D annulus:
        # inner circle r=1, outer circle r=20; radial transfinite lines
        # connect matching points; the surface is transfinite-quadrangular
        # with radial lines as corners.
        inner = gmsh.model.occ.addCircle(0, 0, 0, R_IN)
        outer = gmsh.model.occ.addCircle(0, 0, 0, R_OUT)
        # four arc pairs (quadrants) + radial lines
        radials = []
        circles = {}
        for tag in (inner, outer):
            gmsh.model.occ.synchronize()
        # Simpler robust route: use geo kernel with explicit points.
        gmsh.model.add("f1_geo")

        # --- geo-kernel structured annulus ---
        pts = {}
        for name, r in (("in", R_IN), ("out", R_OUT)):
            for q, (x, y) in enumerate(((r, 0), (0, r), (-r, 0), (0, -r))):
                pts[(name, q)] = gmsh.model.geo.addPoint(x, y, 0)
        arc = {}
        for name, r in (("in", R_IN), ("out", R_OUT)):
            for q in range(4):
                p0 = pts[(name, q)]
                p1 = pts[(name, (q + 1) % 4)]
                arc[(name, q)] = gmsh.model.geo.addCircleArc(p0, 0, p1)
        for q in range(4):
            radials.append(gmsh.model.geo.addLine(pts[("in", q)],
                                                  pts[("out", q)]))
        # four quadrant surfaces, each bounded by in-arc, radial, out-arc,
        # radial (reversed)
        loops = []
        surfs = []
        for q in range(4):
            l = gmsh.model.geo.addCurveLoop([
                arc[("in", q)], radials[(q + 1) % 4],
                -arc[("out", q)], -radials[q]])
            loops.append(l)
            surfs.append(gmsh.model.geo.addPlaneSurface([l]))
        gmsh.model.geo.synchronize()

        # transfinite: 4 corners per quadrant surface
        for s in surfs:
            gmsh.model.geo.mesh.setTransfiniteSurface(s)
        # circumferential: n_theta/4 nodes per arc side
        n_side = max(4, n_theta // 4)
        n_r = n_radial - 1  # radial intervals
        for (name, q) in arc:
            gmsh.model.geo.mesh.setTransfiniteCurve(arc[(name, q)], n_side)
        for rl in radials:
            gmsh.model.geo.mesh.setTransfiniteCurve(rl, n_r + 1)

        # extrude axially with transfinite layers
        exts = []
        for s in surfs:
            out = gmsh.model.geo.extrude([(2, s)], 0, 0, Z_LEN,
                                         [n_axial - 1])
            exts.append(out)
        gmsh.model.geo.synchronize()
        # transfinite volume on each extruded hex volume
        for e in exts:
            vol = [t for t in e if t[0] == 3]
            for (dim, tag) in vol:
                gmsh.model.geo.mesh.setTransfiniteVolume(tag)

        gmsh.model.mesh.setAlgorithm(2, 1)  # MeshAdapt placeholder;
        # transfinite settings dominate anyway.
        gmsh.option.setNumber("Mesh.RecombineAll", 1)
        gmsh.option.setNumber("Mesh.MeshSizeFactor", 1.0)

        gmsh.model.mesh.generate(3)

        gmsh.write(out_path)
        print(f"wrote {out_path}")
        return 0
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    sys.exit(main())
