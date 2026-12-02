#!/bin/bash
# TP-16 GCI one-shot runner (M6 / DEVELOPMENT §7.5).
#
# Solver settings LOCKED (same for both arms — §7.5):
#   - PDE: -Laplacian(u) = 0 on F1 annulus (r_in=1, r_out=20, z in [0,5])
#   - Analytic solution: u = ln(r/r_in)/ln(r_out/r_in)
#   - Discretization: 7-point FD (2D reduced, non-uniform second order)
#   - Solver: scipy spsolve DIRECT (no iterative error)
#   - Observation: L2 error vs analytic on interior nodes
#
# Three grids (r ~ 1.36 per level) x 2 arms (RevMesh CLI + gmsh geo):
#   coarse: nTheta=48 nRadial=24 nAxial~40
#   mid:    nTheta=64 nRadial=32 nAxial~55
#   fine:   nTheta=88 nRadial=44 nAxial~75
#
# Run on NCS from repo root: ./bench/run_gci.sh [build-dir]
set -uo pipefail

BUILD="${1:-build-release}"
DATE="$(date +%Y-%m-%d)"
OUT="bench/results/${DATE}/gci"
mkdir -p "${OUT}"

# --- Grid generation ------------------------------------------------------
# RevMesh arm (three tiers; nAxial via hTarget on zLen=5).
# GCI requires SELF-SIMILAR refinement: profile.h1 is set large
# (h1*N_j >= H triggers the uniform branch in radialDistribution) so the
# radial spacing is uniform at every tier — a geometrically-stretched
# distribution would keep its shape under refinement and the far-field
# (coarsest region) would dominate the error, capping the observed order
# at ~1 (non-uniform-grid GCI complexity, honestly avoided here).
declare -A RM_ARGS
RM_ARGS[coarse]="resolution.nTheta=48 resolution.nRadial=24 profile.hTarget=0.125 profile.h1=5.0"
RM_ARGS[mid]="resolution.nTheta=64 resolution.nRadial=32 profile.hTarget=0.09 profile.h1=5.0"
RM_ARGS[fine]="resolution.nTheta=88 resolution.nRadial=44 profile.hTarget=0.065 profile.h1=5.0"

for tier in coarse mid fine; do
  tag="revmesh_${tier}"
  mesh="${OUT}/${tag}.msh"
  echo "==> RevMesh ${tier}"
  ${BUILD}/revmesh_cli --out msh profile.enabled=1 profile.hSurface=0.05 \
    profile.line=1.0,0.0,1.0,5.0 ${RM_ARGS[$tier]} > "${OUT}/${tag}_cli.txt" 2>&1
  mv revmesh.msh "${mesh}" 2>/dev/null || true
  python3 bench/gci_solver.py "${mesh}" "${OUT}/${tag}.json" || echo "SOLVE FAIL ${tag}"
done

# gmsh arm (same tiers; nAxial matched within ±5%):
declare -A GM_ARGS
GM_ARGS[coarse]="48 24 41"
GM_ARGS[mid]="64 32 56"
GM_ARGS[fine]="88 44 77"

for tier in coarse mid fine; do
  tag="gmsh_${tier}"
  mesh="${OUT}/${tag}.msh"
  echo "==> gmsh ${tier}"
  set -- ${GM_ARGS[$tier]}
  python3 bench/gmsh_f1_geo.py "${mesh}" 1.0 20.0 5.0 $1 $2 $3 \
    > "${OUT}/${tag}_geo.txt" 2>&1
  python3 bench/gci_solver.py "${mesh}" "${OUT}/${tag}.json" || echo "SOLVE FAIL ${tag}"
done

# --- GCI analysis ---------------------------------------------------------
echo "==> GCI analysis"
python3 bench/gci_analysis.py "${OUT}/revmesh_coarse.json" \
  "${OUT}/revmesh_mid.json" "${OUT}/revmesh_fine.json" "RevMesh" \
  > "${OUT}/revmesh_gci.txt" 2>&1
python3 bench/gci_analysis.py "${OUT}/gmsh_coarse.json" \
  "${OUT}/gmsh_mid.json" "${OUT}/gmsh_fine.json" "gmsh" \
  > "${OUT}/gmsh_gci.txt" 2>&1

echo "==> done. Results in ${OUT}/"
echo "--- RevMesh GCI ---"; cat "${OUT}/revmesh_gci.txt"
echo "--- gmsh GCI ---"; cat "${OUT}/gmsh_gci.txt"
