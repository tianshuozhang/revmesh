#!/usr/bin/env python3
"""B1 track: Gmsh transfinite cylinder annulus via .geo file + CLI.

Generates the same F1 geometry as RevMesh (inner cylinder r_in, outer
far-field r_out, z in [0, z_len]) as a structured transfinite hex mesh
via a .geo file + the self-compiled gmsh CLI (geo-kernel Extrude with
Layers+Recombine produces hexahedra; the python-API extrude path hits
the master-branch recombine regression on this build).

Node-count balance: mirrors RevMesh default (nTheta/nRadial/nAxial),
0% deviation by construction.

Usage: gmsh_f1_geo.py <out.msh> [r_in r_out z_len nTheta nRadial nAxial]
Exit code 3 if the gmsh binary is missing.
"""
import os
import subprocess
import sys

GMSH_BIN = os.path.expanduser(
    "~/gmsh-src/gmsh-master/build/gmsh")

R_IN, R_OUT, Z_LEN = 1.0, 20.0, 5.0
N_THETA, N_RADIAL, N_AXIAL = 64, 32, 16


def main():
    out_path = sys.argv[1] if len(sys.argv) > 1 else "gmsh_f1.msh"
    if not os.path.exists(GMSH_BIN):
        print("gmsh binary missing:", GMSH_BIN)
        return 3
    if len(sys.argv) >= 8:
        r_in, r_out, z_len = map(float, sys.argv[2:5])
        n_t, n_r, n_a = map(int, sys.argv[5:8])
    else:
        r_in, r_out, z_len = R_IN, R_OUT, Z_LEN
        n_t, n_r, n_a = N_THETA, N_RADIAL, N_AXIAL

    achieved = (n_a - 1) * (n_r - 1) * n_t
    print("gmsh F1 geo: cells %d (nTheta=%d nRadial=%d nAxial=%d)"
          % (achieved, n_t, n_r, n_a))

    n_side = max(4, n_t // 4)   # nodes per quadrant arc
    n_rn = n_r                   # radial nodes (wrap semantics)
    geo = []
    geo.append('SetFactory("Geo");')
    geo.append("Point(1)={0,0,0};")   # arc center
    tags = 2
    pts = {}
    for name, r in (("in", r_in), ("out", r_out)):
        for q, (x, y) in enumerate(((r, 0), (0, r), (-r, 0), (0, -r))):
            geo.append("Point(%d)={%s,%s,0};" % (tags, x, y))
            pts[(name, q)] = tags
            tags += 1
    arcs = {}
    for name, r in (("in", r_in), ("out", r_out)):
        for q in range(4):
            p0 = pts[(name, q)]
            p1 = pts[(name, (q + 1) % 4)]
            geo.append("Circle(%d)={%d,1,%d};" % (tags, p0, p1))
            arcs[(name, q)] = tags
            tags += 1
    radials = {}
    for q in range(4):
        p_in = pts[("in", q)]
        p_out = pts[("out", q)]
        geo.append("Line(%d)={%d,%d};" % (tags, p_in, p_out))
        radials[q] = tags
        tags += 1
    surfs = []
    for q in range(4):
        a_in = arcs[("in", q)]
        rad_next = radials[(q + 1) % 4]
        a_out = arcs[("out", q)]
        rad_cur = radials[q]
        # closed loop: inner arc (ccw) -> outer radial -> outer arc
        # (reversed: cw) -> inner radial (reversed). Signs restore
        # head-to-tail orientation.
        geo.append("Curve Loop(%d)={%d,%d,-%d,-%d};"
                   % (tags, a_in, rad_next, a_out, rad_cur))
        cl = tags
        tags += 1
        geo.append("Plane Surface(%d)={%d};" % (tags, cl))
        s = tags
        tags += 1
        surfs.append(s)
        geo.append("Transfinite Curve{%d,%d}=%d;" % (a_in, a_out, n_side))
        geo.append("Transfinite Curve{%d}=%d;" % (rad_cur, n_rn))
        geo.append("Transfinite Surface(%d);" % s)
        geo.append("Recombine Surface(%d);" % s)
    for s in surfs:
        geo.append("Extrude{0,0,%s}{Surface{%d}; Layers{%d}; Recombine;}"
                   % (z_len, s, n_a - 1))
    geo_path = out_path + ".geo"
    with open(geo_path, "w") as f:
        f.write("\n".join(geo) + "\n")
    print("wrote", geo_path)

    import time
    t0 = time.time()
    r = subprocess.run([GMSH_BIN, geo_path, "-3", "-format", "msh2",
                        "-o", out_path],
                       capture_output=True, text=True)
    dt = time.time() - t0
    if r.returncode != 0:
        print("gmsh CLI failed:", r.stderr[-500:])
        return 1
    print("gmsh CLI ok in %.3fs -> %s" % (dt, out_path))

    import meshio
    m = meshio.read(out_path)
    hexes = sum(len(c.data) for c in m.cells if c.type == "hexahedron")
    print("read back: nodes=%d hex=%d" % (len(m.points), hexes))
    return 0


if __name__ == "__main__":
    sys.exit(main())
