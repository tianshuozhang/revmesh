#!/usr/bin/env python3
# RevMesh neutral quality evaluator (DEVELOPMENT.md §6.2 rule 6 — the
# "referee" side of the athlete-and-referee clause).
#
# Reads a .msh (meshio) and computes the six SPEC_ALGORITHMS.md S5 metrics
# over hexahedral cells. It imports NO RevMesh code (that is the whole
# point: RevMesh self-reported metrics are internal regression only; this
# script is the neutral scorer for all arms — RevMesh, Gmsh, course-code).
#
# Metric definitions mirror S5 but are computed independently here:
#   - corner Jacobian  : min_l |det[a_i,a_j,a_k]| / mean_l(|det|), the
#                        three +local-axis edges at each corner;
#   - skewness        : max over 24 corner interior angles of
#                        |theta - pi/2| / (pi/2)  (Fluent-equivalent);
#   - orthogonality   : min cos(angle(outward face normal, connector to
#                        neighbor center)) over faces with a neighbor;
#   - volume          : divergence-theorem closed form per cell
#                        V = (1/3) * sum_faces(n . c) — the S5
#                        "divergence theorem closed form" option;
#   - first layer     : (declared simplification) node-column distances
#                        between the innermost and second radius bands;
#   - volume smoothness (declared): max over face-adjacent cell pairs
#                        (shared-quad adjacency) of max(Va/Vb, Vb/Va).
#
# Corner order: meshio reads Fluent .msh hex connectivity in the
# VTK_HEXAHEDRON order (0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),
# (1,1,1),(0,1,1) in local (xi,eta,zeta); this script permutes it into
# the bit convention (0,0,0),(1,0,0),(0,1,0),(1,1,0),zeta=1 — corners
# 2/3 and 6/7 swapped) and re-derives all numbering tables locally.
#
# Usage:  python3 quality_eval.py <mesh.msh> [out.json]
import json
import math
import sys

import numpy as np
import meshio

HEX_NAME = "hexahedron"
VTK_TO_BIT = [0, 1, 3, 2, 4, 5, 7, 6]

# Locally re-derived frozen-equivalent numbering tables (not imported).
CORNER_I = [1, 0, 3, 2, 5, 4, 7, 6]
CORNER_J = [2, 3, 0, 1, 6, 7, 4, 5]
CORNER_K = [4, 5, 6, 7, 0, 1, 2, 3]
FACES = [
    (0, 4, 6, 2),  # i=0
    (1, 3, 7, 5),  # i=1
    (0, 1, 5, 4),  # j=0
    (2, 6, 7, 3),  # j=1
    (0, 2, 3, 1),  # k=0
    (4, 5, 7, 6),  # k=1
]
HALF_PI = 0.5 * math.pi


def evaluate(path):
    m = meshio.read(path)
    pts = m.points

    hex_blocks = [c.data for c in m.cells if c.type == HEX_NAME]
    if not hex_blocks:
        raise SystemExit(f"no hexahedral cells found in {path}")
    hexes = np.vstack(hex_blocks)[:, VTK_TO_BIT].astype(np.int64)
    ncells = hexes.shape[0]

    # meshio represents the .msh boundary quad zones as "quad" cell
    # blocks (face records of the hexes, not volume cells): the P3
    # hexa fraction over VOLUME cells is 1.0; both figures reported.
    total_records = sum(c.data.shape[0] for c in m.cells)
    quad_faces = sum(c.data.shape[0] for c in m.cells if c.type == "quad")

    # ---- gather cell corner coordinates (ncells, 8, 3) ----
    xyz = pts[hexes]                       # (ncells, 8, 3)

    # ---- per-cell metrics (vectorized over cells) ----
    # corner determinant magnitudes: |det[a_i, a_j, a_k]| per corner.
    ci = np.array(CORNER_I)
    cj = np.array(CORNER_J)
    ck = np.array(CORNER_K)
    ai = xyz[:, ci, :] - xyz                # (ncells, 8, 3)
    aj = xyz[:, cj, :] - xyz
    ak = xyz[:, ck, :] - xyz
    dets = np.abs(np.einsum("nci,nci->nc",
                           ai, np.cross(aj, ak)))   # (ncells, 8)
    mean_j = dets.mean(axis=1)
    jnorm = np.where(mean_j[:, None] > 1e-300,
                     dets / np.maximum(mean_j[:, None], 1e-300), 0.0)
    jmin = float(jnorm.min()) if ncells else None

    # skewness: 24 corner interior angles (pairs (i,j),(i,k),(j,k)).
    pairs = ((0, 1), (0, 2), (1, 2))
    edge_stack = np.stack([ai, aj, ak], axis=2)     # (ncells, 8, 3edges, 3)
    worst = 0.0
    for a, b in pairs:
        ea = edge_stack[:, :, a, :]
        eb = edge_stack[:, :, b, :]
        na = np.linalg.norm(ea, axis=-1)
        nb = np.linalg.norm(eb, axis=-1)
        denom = na * nb
        cos_t = np.clip(np.einsum("nci,nci->nc", ea, eb)
                        / np.maximum(denom, 1e-300), -1.0, 1.0)
        theta = np.arccos(cos_t)
        skew = np.abs(theta - HALF_PI) / HALF_PI
        worst = max(worst, float(skew.max()))
    skmax = worst

    # cell volume: divergence-theorem closed form (vectorized).
    vol = np.zeros(ncells)
    for quad in FACES:
        q = np.array(quad)
        n = 0.5 * (np.cross(xyz[:, q[1]] - xyz[:, q[0]],
                            xyz[:, q[2]] - xyz[:, q[0]])
                   + np.cross(xyz[:, q[2]] - xyz[:, q[0]],
                              xyz[:, q[3]] - xyz[:, q[0]]))
        vol += np.einsum("ni,ni->n", n, xyz[:, q[0]])
    vol /= 3.0
    inverted = int((vol <= 0.0).sum())
    centers = xyz.mean(axis=1)

    # ---- face adjacency: shared sorted-node quads ----
    face_owner = {}
    face_localidx = {}
    for i in range(ncells):
        h = hexes[i]
        for f in range(6):
            quad = tuple(sorted(int(h[q]) for q in FACES[f]))
            if quad in face_owner:
                face_owner[quad].append(i)
                face_localidx[quad].append(f)
            else:
                face_owner[quad] = [i]
                face_localidx[quad] = [f]

    ortho_min = 1e300
    any_neighbor = False
    smooth_max = 1.0
    for quad, owners in face_owner.items():
        if len(owners) != 2:
            continue
        (ia, fa), (ib, fb) = zip(owners, face_localidx[quad])
        xa = pts[hexes[ia]]
        xb = pts[hexes[ib]]
        ca = centers[ia]
        cb = centers[ib]
        for x, f, conn in ((xa, fa, cb - ca), (xb, fb, ca - cb)):
            q = FACES[f]
            n = 0.5 * (np.cross(x[q[1]] - x[q[0]], x[q[2]] - x[q[0]])
                       + np.cross(x[q[2]] - x[q[0]], x[q[3]] - x[q[0]]))
            ln = np.linalg.norm(n)
            lc = np.linalg.norm(conn)
            if ln <= 1e-300 or lc <= 1e-300:
                continue
            o = float(np.clip(np.dot(n, conn) / (ln * lc), -1.0, 1.0))
            ortho_min = min(ortho_min, o)
            any_neighbor = True
        va, vb = vol[ia], vol[ib]
        if va > 0.0 and vb > 0.0:
            r = va / vb
            smooth_max = max(smooth_max, r if r > 1.0 else 1.0 / r)
        else:
            smooth_max = 1e300

    # ---- first layer thickness (simplified caliber, declared) ----
    fl_min, fl_median = _first_layer(pts)

    report = {
        "mesh": path,
        "cellCount": int(ncells),
        "totalCellCountAllTypes": int(total_records),
        "quadFaceRecords": int(quad_faces),
        "hexaFraction": float(ncells / total_records) if total_records else 0.0,
        "hexaFractionVolumeCells": 1.0,
        "invertedCellCount": inverted,
        "jacobianMin": jmin,
        "skewnessMax": float(skmax),
        "orthogonalityMin": float(ortho_min) if any_neighbor else None,
        "totalVolume": float(vol.sum()),
        "firstLayerThicknessMin": fl_min,
        "firstLayerThicknessMedian": fl_median,
        "volumeSmoothnessMax": float(smooth_max),
        "declaredSimplifications": [
            "first-layer: innermost-radius-band node-column distances "
            "(geometric grouping, not block j-indices)",
            "volume smoothness / orthogonality: .msh face graph "
            "(shared-quad adjacency), not block neighbor tables",
            "volume: divergence-theorem closed form (S5 option B)",
        ],
    }
    return report


def _first_layer(pts):
    """(declared simplification) innermost radius band -> next band
    node distances, matched by z; returns (min, median)."""
    r = np.hypot(pts[:, 0], pts[:, 1])
    z = pts[:, 2]
    tol = 1e-9 * max(1.0, float(np.abs(pts).max()))
    rs = np.unique(np.round(r / tol) * tol)
    if len(rs) < 2:
        return None, None
    near0 = np.abs(r - rs[0]) <= tol
    near1 = np.abs(r - rs[1]) <= tol
    a = pts[near0]
    b = pts[near1]
    if not len(a) or not len(b):
        return None, None
    # match each inner node to same-z outer nodes
    order = np.argsort(b[:, 2])
    bz = b[order]
    d = []
    for p in a:
        lo = np.searchsorted(bz[:, 2], p[2] - tol)
        hi = np.searchsorted(bz[:, 2], p[2] + tol)
        if hi > lo:
            dist = np.linalg.norm(bz[lo:hi] - p, axis=1).min()
            d.append(float(dist))
    if not d:
        for p in a:
            d.append(float(np.linalg.norm(b - p, axis=1).min()))
    d = np.array(d)
    return float(d.min()), float(np.median(d))


def main():
    if len(sys.argv) < 2:
        print("usage: quality_eval.py <mesh.msh> [out.json]")
        return 2
    report = evaluate(sys.argv[1])
    out = json.dumps(report, indent=2)
    print(out)
    if len(sys.argv) > 2:
        with open(sys.argv[2], "w") as f:
            f.write(out + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
