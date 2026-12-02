#!/usr/bin/env python3
r"""TP-16 validation line (DEVELOPMENT.md SS7.5 split, L3 leftover item 3).

F2 ogive DEGRADED validation: axisymmetric potential flow on the RevMesh
mesh vs analytic references -- no CFD solver required (NCS has none:
OpenFOAM/SU2/Fluent all absent, re-confirmed 2026-12-02; SS6.1 B2 honest
clause).

What this is:
  1. Solve Laplace (axisymmetric potential flow, uniform stream U along
     +z) on the RevMesh F2 annulus mesh by FD on the REBUILT structured
     (nAx, nRad) grid (per-z-layer radii -- the inner radius varies with
     z, unlike the F1 GCI case). Wall: no-penetration Neumann
     (phi_r = R'(z) phi_z); far field r=rOut and z-ends: Dirichlet
     phi = U z. Direct sparse solve (spsolve) -- no iterative error.
  2. Extract surface-adjacent speed q(z) (first interior ring j=1,
     q = sqrt(phi_z^2 + phi_r^2)) -> Cp(z) = 1 - q^2.
  3. TWO references, error table for each:
     a) SLENDER-BODY analytic (Munk / linearized source superposition,
        Ashley & Landahl style): phi' = int sigma(xi)/sqrt((x-xi)^2+r^2)
        dxi, sigma = U R R'; Cp from the tangential derivative of the
        total potential along the surface. KNOWN MODEL ERROR: the
        first-order source solution evaluated at r=R under-predicts the
        surface speed (no inner-match correction); F2 cone slope 0.4 is
        not slender. Reported as-is, honestly.
     b) HIGH-RESOLUTION independent FD reference (401x161 uniform-in-
        fraction grid, same BCs, same solver family): isolates the
        DISCRETIZATION error of the mesh-based solve (this is the
        verification-grade comparison actually achievable here).

HONEST GRADING (see bench/validation.md):
  - DONE: F2 potential-flow solve on RevMesh meshes (3 tiers), Cp(x)
    curves, error tables vs both references, mesh convergence of q.
  - NOT DONE: wind-tunnel / CFD reference (the actual validation of
    SS7.5) -- no solver, no license. The potential-flow comparison is a
    physics-based sanity check of mesh+solver, NOT validation proper.

Usage: validation_f2.py <mesh.msh> <out.json>
  (run from repo root on NCS; needs scipy/numpy/meshio)
Writes JSON: {nodes, hexCells, nax, nrad, nthe, solve_s,
             cp_table: [{z, R, q, cp, cp_ref_slender, dcp_slender,
                         q_ref_fd, dcp_fd}],
             rms/max errors vs both references (cone/cyl split,
             junction stations z in [0.9, 1.15] excluded from the
             headline metrics and flagged -- the R' kink makes both the
             FD wall condition and the slender reference locally
             ill-posed)}
"""
import json
import math
import sys

import meshio
import numpy as np

U = 1.0            # [dimensionless] free-stream speed
L = 5.0            # [dimensionless] body length
Z_NOSE = 1.0       # [dimensionless] cone section length
R_NOSE = 0.6       # [dimensionless] nose base radius
R_CYL = 1.0        # [dimensionless] cylinder radius
R_OUT = 20.0       # [dimensionless] far-field radius (mesh outer)
SLOPE = (R_CYL - R_NOSE) / Z_NOSE  # [dimensionless] cone slope 0.4

# stations whose wall condition is corrupted by the cone/cylinder
# slope kink (excluded from headline error metrics, reported separately)
JUNCTION_LO, JUNCTION_HI = 0.9, 1.15


def body_radius(z):
    z = np.asarray(z, dtype=float)
    return np.where(z <= Z_NOSE, R_NOSE + SLOPE * z, R_CYL)


def dR_dz(z):
    z = np.asarray(z, dtype=float)
    return np.where(z < Z_NOSE, SLOPE, 0.0)


# ---------------------------------------------------------------------------
# Reference A: slender-body (linearized source superposition), evaluated on
# the body surface. First-order; NO inner-match correction (documented
# model error). Quadrature: composite Gauss-Legendre, split at the source
# kink (z=1) and at z=x.
# ---------------------------------------------------------------------------
def slender_cp(zq):
    from numpy.polynomial.legendre import leggauss
    gx, gw = leggauss(80)

    def phi_prime(x, r):
        breaks = sorted({0.0, Z_NOSE, float(x), L})
        tot = 0.0
        for a, b in zip(breaks[:-1], breaks[1:]):
            if b <= a:
                continue
            xm = 0.5 * (a + b)
            hw = 0.5 * (b - a)
            xi = xm + hw * gx
            sig = U * np.where(xi < Z_NOSE,
                               body_radius(xi) * SLOPE, 0.0)
            tot += hw * np.sum(gw * sig / np.sqrt((x - xi) ** 2 + r * r))
        return tot

    h = 5e-3
    out = []
    for x in np.atleast_1d(zq):
        R = float(body_radius(x))

        def phitot(xx):
            return U * xx + phi_prime(xx, float(body_radius(xx)))

        d = (phitot(x + h) - phitot(x - h)) / (2 * h)
        Rp = float(dR_dz(x))
        vt = d / math.sqrt(1 + Rp * Rp)
        out.append(1.0 - vt * vt)
    return np.array(out)


# ---------------------------------------------------------------------------
# Reference B: high-resolution independent FD solve (same PDE/BC/solver
# family, uniform-in-fraction 401x161 grid, NOT a RevMesh mesh).
# ---------------------------------------------------------------------------
def fd_reference_q(zq):
    from scipy.sparse import lil_matrix
    from scipy.sparse.linalg import spsolve
    nax, nrad = 401, 161
    zs = np.linspace(0.0, L, nax)
    frac = np.linspace(0.0, 1.0, nrad)
    Rg = np.array([body_radius(zz) + (R_OUT - body_radius(zz)) * frac
                   for zz in zs])

    def idx(i, j):
        return (i - 1) * (nrad - 1) + j

    n_unk = (nax - 2) * (nrad - 1)
    A = lil_matrix((n_unk, n_unk))
    b = np.zeros(n_unk)
    for i in range(1, nax - 1):
        dzm = zs[i] - zs[i - 1]
        dzp = zs[i + 1] - zs[i]
        for j in range(0, nrad - 1):
            row = idx(i, j)
            if j == 0:
                hh = Rg[i, 1] - Rg[i, 0]
                Rp = float(dR_dz(zs[i]))
                A[row, idx(i, 0)] = -1.0 / hh
                A[row, idx(i, 1)] = 1.0 / hh
                c = Rp / (dzm + dzp)
                if i + 1 <= nax - 2:
                    A[row, idx(i + 1, 1)] -= c
                else:
                    b[row] -= c * U * zs[i + 1]
                if i - 1 >= 1:
                    A[row, idx(i - 1, 1)] += c
                else:
                    b[row] += c * U * zs[i - 1]
            else:
                rm = Rg[i, j] - Rg[i, j - 1]
                rp = Rg[i, j + 1] - Rg[i, j]
                rr = Rg[i, j]
                cm = 2 / (rm * (rm + rp))
                c0 = -2 / (rm * rp)
                cp = 2 / (rp * (rm + rp))
                dm = -rp / (rm * (rm + rp))
                d0 = (rp - rm) / (rm * rp)
                dp = rm / (rp * (rm + rp))
                am = cm + dm / rr
                a0 = c0 + d0 / rr
                ap = cp + dp / rr
                em = 2 / (dzm * (dzm + dzp))
                e0 = -2 / (dzm * dzp)
                ep = 2 / (dzp * (dzm + dzp))
                A[row, row] = a0 + e0
                if j + 1 <= nrad - 2:
                    A[row, idx(i, j + 1)] = ap
                else:
                    b[row] -= ap * U * zs[i]
                A[row, idx(i, j - 1)] = am
                if i - 1 >= 1:
                    A[row, idx(i - 1, j)] = em
                else:
                    b[row] -= em * U * zs[i - 1]
                if i + 1 <= nax - 2:
                    A[row, idx(i + 1, j)] = ep
                else:
                    b[row] -= ep * U * zs[i + 1]
    x = spsolve(A.tocsr(), b)
    phi = np.zeros((nax, nrad))
    for i in range(nax):
        for j in range(nrad):
            if i == 0 or i == nax - 1 or j == nrad - 1:
                phi[i, j] = U * zs[i]
            else:
                phi[i, j] = x[idx(i, j)]
    zref = []
    qref = []
    for i in range(1, nax - 1):
        dzm = zs[i] - zs[i - 1]
        dzp = zs[i + 1] - zs[i]
        pz1 = (phi[i + 1, 1] - phi[i - 1, 1]) / (dzm + dzp)
        pr1 = (phi[i, 2] - phi[i, 0]) / (Rg[i, 2] - Rg[i, 0])
        zref.append(zs[i])
        qref.append(math.sqrt(pz1 * pz1 + pr1 * pr1))
    zref = np.array(zref)
    qref = np.array(qref)
    return np.interp(np.atleast_1d(zq), zref, qref)


# ---------------------------------------------------------------------------
# Mesh-based solve (structured index rebuilt per z-layer)
# ---------------------------------------------------------------------------
def solve(mesh_path):
    import time
    from scipy.sparse import lil_matrix
    from scipy.sparse.linalg import spsolve

    t0 = time.time()
    m = meshio.read(mesh_path)
    pts = np.array(m.points)
    r_all = np.sqrt(pts[:, 0] ** 2 + pts[:, 1] ** 2)
    pts = pts[r_all > 1e-6]

    z = pts[:, 2]
    r = np.sqrt(pts[:, 0] ** 2 + pts[:, 1] ** 2)
    zs = np.unique(np.round(z, 9))
    nax = len(zs)
    zi = np.searchsorted(zs, np.round(z, 9))

    # per-layer radial bins (swept O-grid: same nrad/nthe each layer)
    layer_nodes = [dict() for _ in range(nax)]
    for n in range(len(pts)):
        layer_nodes[zi[n]].setdefault(round(r[n], 9), []).append(n)
    nrad = len(layer_nodes[0])
    nthe = None
    Rg = np.zeros((nax, nrad))
    for i in range(nax):
        rvals = sorted(layer_nodes[i].keys())
        if len(rvals) != nrad:
            raise RuntimeError("layer %d radial count %d != %d"
                               % (i, len(rvals), nrad))
        Rg[i, :] = rvals
        for j, rv in enumerate(rvals):
            nodes = layer_nodes[i][rv]
            ths = np.arctan2(pts[nodes, 1], pts[nodes, 0]) % (2 * math.pi)
            order = np.argsort(np.round(ths, 9))
            if nthe is None:
                nthe = len(order)
            elif len(order) != nthe:
                raise RuntimeError("theta count mismatch layer %d j %d"
                                   % (i, j))

    # wall Neumann (first-order in r, phi_z from the j=1 line -- the
    # central-on-wall variant suffers odd-even decoupling on the cone;
    # documented in validation.md)
    def idx(i, j):
        return (i - 1) * (nrad - 1) + j

    n_unk = (nax - 2) * (nrad - 1)
    A = lil_matrix((n_unk, n_unk))
    b = np.zeros(n_unk)
    for i in range(1, nax - 1):
        dzm = zs[i] - zs[i - 1]
        dzp = zs[i + 1] - zs[i]
        for j in range(0, nrad - 1):
            row = idx(i, j)
            if j == 0:
                hh = Rg[i, 1] - Rg[i, 0]
                Rp = float(dR_dz(zs[i]))
                A[row, idx(i, 0)] = -1.0 / hh
                A[row, idx(i, 1)] = 1.0 / hh
                c = Rp / (dzm + dzp)
                if i + 1 <= nax - 2:
                    A[row, idx(i + 1, 1)] -= c
                else:
                    b[row] -= c * U * zs[i + 1]
                if i - 1 >= 1:
                    A[row, idx(i - 1, 1)] += c
                else:
                    b[row] += c * U * zs[i - 1]
            else:
                rm = Rg[i, j] - Rg[i, j - 1]
                rp = Rg[i, j + 1] - Rg[i, j]
                rr = Rg[i, j]
                cm = 2 / (rm * (rm + rp))
                c0 = -2 / (rm * rp)
                cp = 2 / (rp * (rm + rp))
                dm = -rp / (rm * (rm + rp))
                d0 = (rp - rm) / (rm * rp)
                dp = rm / (rp * (rm + rp))
                am = cm + dm / rr
                a0 = c0 + d0 / rr
                ap = cp + dp / rr
                em = 2 / (dzm * (dzm + dzp))
                e0 = -2 / (dzm * dzp)
                ep = 2 / (dzp * (dzm + dzp))
                A[row, row] = a0 + e0
                if j + 1 <= nrad - 2:
                    A[row, idx(i, j + 1)] = ap
                else:
                    b[row] -= ap * U * zs[i]
                A[row, idx(i, j - 1)] = am
                if i - 1 >= 1:
                    A[row, idx(i - 1, j)] = em
                else:
                    b[row] -= em * U * zs[i - 1]
                if i + 1 <= nax - 2:
                    A[row, idx(i + 1, j)] = ep
                else:
                    b[row] -= ep * U * zs[i + 1]
    x = spsolve(A.tocsr(), b)
    phi = np.zeros((nax, nrad))
    for i in range(nax):
        for j in range(nrad):
            if i == 0 or i == nax - 1 or j == nrad - 1:
                phi[i, j] = U * zs[i]
            else:
                phi[i, j] = x[idx(i, j)]
    solve_s = time.time() - t0

    # surface-adjacent speed q at j=1
    rows = []
    for i in range(1, nax - 1):
        dzm = zs[i] - zs[i - 1]
        dzp = zs[i + 1] - zs[i]
        pz1 = (phi[i + 1, 1] - phi[i - 1, 1]) / (dzm + dzp)
        pr1 = (phi[i, 2] - phi[i, 0]) / (Rg[i, 2] - Rg[i, 0])
        q = math.sqrt(pz1 * pz1 + pr1 * pr1)
        rows.append({"i": int(i), "z": float(zs[i]),
                     "R_mesh": float(Rg[i, 0]),
                     "R_exact": float(body_radius(zs[i])),
                     "q": float(q), "cp": float(1.0 - q * q)})

    zq = np.array([r_["z"] for r_ in rows])
    cp_sl = slender_cp(zq)
    q_fd = fd_reference_q(zq)
    for r_, c_, q_ in zip(rows, cp_sl, q_fd):
        r_["cp_ref_slender"] = float(c_)
        r_["dcp_slender"] = float(r_["cp"] - c_)
        r_["q_ref_fd"] = float(q_)
        r_["cp_ref_fd"] = float(1.0 - q_ * q_)
        r_["dcp_fd"] = float(r_["cp"] - r_["cp_ref_fd"])
        r_["junction"] = bool(JUNCTION_LO <= r_["z"] <= JUNCTION_HI)

    def metrics(key):
        e = np.array([r_[key] for r_ in rows
                      if not r_["junction"]])
        zsel = np.array([r_["z"] for r_ in rows if not r_["junction"]])
        cone = zsel <= Z_NOSE
        return {
            "rms_all": float(np.sqrt(np.mean(e ** 2))),
            "max_abs_all": float(np.max(np.abs(e))),
            "rms_cone": float(np.sqrt(np.mean(e[cone] ** 2))),
            "rms_cyl": float(np.sqrt(np.mean(e[~cone] ** 2))),
        }

    hexa = sum(len(c.data) for c in m.cells if c.type == "hexahedron")
    return {
        "mesh": mesh_path,
        "nodes": int(len(pts)),
        "hexCells": int(hexa),
        "nax": int(nax), "nrad": int(nrad), "nthe": int(nthe),
        "solve_s": float(solve_s),
        "cp_table": rows,
        "err_vs_slender": metrics("dcp_slender"),
        "err_vs_fd_ref": metrics("dcp_fd"),
    }


def main():
    mesh_path = sys.argv[1]
    out_path = sys.argv[2] if len(sys.argv) > 2 else "-"
    res = solve(mesh_path)
    text = json.dumps(res, indent=2)
    if out_path == "-":
        print(text)
    else:
        with open(out_path, "w") as f:
            f.write(text + "\n")
        print("wrote %s: nodes=%d nax=%d nrad=%d solve_s=%.1fs" % (
            out_path, res["nodes"], res["nax"], res["nrad"], res["solve_s"]))
        print("  dcp vs FD-ref   : rms=%.4f max=%.4f (cone rms=%.4f "
              "cyl rms=%.4f, junction excluded)" % (
                  res["err_vs_fd_ref"]["rms_all"],
                  res["err_vs_fd_ref"]["max_abs_all"],
                  res["err_vs_fd_ref"]["rms_cone"],
                  res["err_vs_fd_ref"]["rms_cyl"]))
        print("  dcp vs slender  : rms=%.4f max=%.4f (cone rms=%.4f "
              "cyl rms=%.4f, junction excluded)" % (
                  res["err_vs_slender"]["rms_all"],
                  res["err_vs_slender"]["max_abs_all"],
                  res["err_vs_slender"]["rms_cone"],
                  res["err_vs_slender"]["rms_cyl"]))


if __name__ == "__main__":
    main()
