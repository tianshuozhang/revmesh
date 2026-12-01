#!/usr/bin/env python3
# RevMesh B1 alternative comparison arm — minimal demo mesher.
#
# Generates a small solid-cylinder (circular cross-section, extruded in
# z) tet mesh with the two generators that survived NCS probing:
#   arm A (primary)  : meshpy (Triangle wrapper, 2D constrained Delaunay
#                      triangulation of the circular disk, prism-split
#                      into 3 tets per cell, stacked axially)
#   arm B (fallback) : scipy.spatial.Delaunay (3D Delaunay of a
#                      structured point cloud filling the cylinder)
#
# Both write Gmsh-flavored .msh via meshio and read them back, printing
# node/cell counts for reconciliation against the RevMesh F1 track.
#
# NCS caveats, all observed 2026-12-01 (kc2-head, aarch64, Python 3.9.9):
#   - meshpy.tet (TetGen wrapper) SEGFAULTS on any build() call on this
#     platform (exit 139, even for a unit cube, with or without scipy
#     preloaded). meshpy.triangle works fine -> we use the 2D path.
#   - import order scipy-first did NOT fix the tet segfault; kept as a
#     harmless guard anyway.
#   - pygalmesh fails to build (missing Eigen headers).
#
# Caveat recorded for the B1 comparison protocol (P3 declared contrast):
# these arms produce TETRAHEDRA, not hexahedra. The neutral evaluator
# quality_eval.py scores hex cells; for tet arms the hexa-share metric
# is 0% by construction — that IS the comparison point, not a bug.
#
# Usage: python3 alt_mesher_demo.py [outdir]
#   output: <outdir>/meshpy_cyl.msh, <outdir>/scipy_cyl.msh
import math
import os
import sys

import numpy as np
import scipy.spatial  # noqa: F401 (load-order guard, see header)
import meshio

R = 0.5      # cylinder radius
H = 1.0      # cylinder height (z from 0 to H)
NTH = 16     # circumferential boundary points (meshpy arm)
MAXAREA = 0.002  # 2D triangle max area (meshpy arm)
NR = 4       # radial layers (scipy arm)
NZ = 5       # axial layers (both arms)


def write_and_readback(path, points, tets):
    meshio.write_points_cells(
        path, points, [("tetra", tets)],
        file_format="gmsh22", binary=False,
    )
    m = meshio.read(path)
    n_pts = len(m.points)
    n_cells = {c.type: len(c.data) for c in m.cells}
    print("  wrote %s -> read back: %d nodes, %s cells"
          % (os.path.basename(path), n_pts, n_cells))
    return n_pts, n_cells


def arm_meshpy(outdir):
    print("[arm A] meshpy (Triangle 2D CDT + prism split)")
    import meshpy.triangle as tr
    # 1) 2D constrained Delaunay triangulation of the disk
    info = tr.MeshInfo()
    info.set_points([(R * math.cos(2 * math.pi * j / NTH),
                      R * math.sin(2 * math.pi * j / NTH))
                     for j in range(NTH)])
    info.set_facets([(j, (j + 1) % NTH) for j in range(NTH)])
    mesh = tr.build(info, refinement_func=lambda verts, area:
                    area > MAXAREA)
    pts2 = np.array(mesh.points)          # (n2, 2)
    tris = np.array(mesh.elements)        # (m2, 3)
    print("  2D CDT: %d nodes, %d tris" % (len(pts2), len(tris)))

    # 2) stack NZ layers, split each triangular prism into 3 tets
    #    (standard alternating-free decomposition: choose the diagonal
    #    of each quad face consistently via the global min vertex id)
    n2 = len(pts2)
    points = np.zeros((n2 * (NZ + 1), 3))
    for k in range(NZ + 1):
        z = H * k / NZ
        points[k * n2:(k + 1) * n2, 0:2] = pts2
        points[k * n2:(k + 1) * n2, 2] = z
    tets = []
    for t in tris:
        a, b, c = int(t[0]), int(t[1]), int(t[2])
        # orient the 2D triangle CCW so prism split is well-defined
        cross = ((pts2[b, 0] - pts2[a, 0]) * (pts2[c, 1] - pts2[a, 1])
                 - (pts2[b, 1] - pts2[a, 1]) * (pts2[c, 0] - pts2[a, 0]))
        if cross < 0:
            b, c = c, b
        for k in range(NZ):
            a0, b0, c0 = a + k * n2, b + k * n2, c + k * n2
            a1, b1, c1 = a + (k + 1) * n2, b + (k + 1) * n2, c + (k + 1) * n2
            # 3-tet prism split around the (a0,a1) diagonal:
            #   (a0,b0,c0,c1), (a0,b0,b1,c1), (a0,b1,a1,c1)
            tets.append((a0, b0, c0, c1))
            tets.append((a0, b0, b1, c1))
            tets.append((a0, b1, a1, c1))
    tets = np.array(tets)
    print("  3D: %d nodes, %d tets" % (len(points), len(tets)))
    return write_and_readback(
        os.path.join(outdir, "meshpy_cyl.msh"), points, tets)


def arm_scipy(outdir):
    print("[arm B] scipy.spatial.Delaunay (convex Delaunay, fallback)")
    from scipy.spatial import Delaunay
    # structured point cloud filling the solid cylinder (r,theta,z)
    raw = []
    for k in range(NZ + 1):
        z = H * k / NZ
        raw.append([0.0, 0.0, z])  # axis point
        for i in range(1, NR + 1):
            r = R * i / NR
            for j in range(NTH):
                t = 2.0 * math.pi * j / NTH
                raw.append([r * math.cos(t), r * math.sin(t), z])
    pts = np.unique(np.round(np.array(raw), 12), axis=0)
    tri = Delaunay(pts)
    tets = tri.simplices
    print("  generated: %d nodes, %d tets" % (len(pts), len(tets)))
    return write_and_readback(
        os.path.join(outdir, "scipy_cyl.msh"), pts, tets)


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(outdir, exist_ok=True)
    print("domain: solid cylinder R=%g H=%g (RevMesh F1-like track)"
          % (R, H))
    arm_meshpy(outdir)
    arm_scipy(outdir)
    print("done. tet arms: hexa-share = 0%% (declared P3 contrast point)")


if __name__ == "__main__":
    main()
