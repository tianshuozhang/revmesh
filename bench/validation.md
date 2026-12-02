# Validation Line (TP-16 / M6, DEVELOPMENT §7.5 split)

**Status: PARTIALLY EXECUTED (degraded, no CFD solver) — see grading below.**

NCS environment (re-confirmed 2026-12-02): OpenFOAM / SU2 / Fluent all
absent (pure intranet, no license — §6.1 B2 honest clause). scipy /
numpy / meshio available; `build-release/revmesh_cli` in place.

## Grading (done / partial / not-done)

| Item | Status | Notes |
|---|---|---|
| Solver-path probe (OpenFOAM/SU2/Fluent) | done | none available (last check 2026-12-02) |
| F2 potential-flow solve on RevMesh meshes | done | 3 tiers (coarse/mid/fine), axisymmetric Laplace FD on the rebuilt structured grid, direct sparse solve (no iterative error) |
| Cp(x) curve data on disk | done | `bench/results/2026-12-02/validation/` (JSON per tier + `cp_f2_fine.csv` + `summary.md`) |
| Error table vs slender-body analytic | done | see below — but the reference itself carries model error (this is the honest ceiling of the degraded route) |
| Wind-tunnel / CFD reference comparison (**the actual §7.5 validation**) | **not done** | requires a solver; deferred until a licensed/connected environment exists |

## What was executed (2026-12-02)

Script: `bench/validation_f2.py` (run on NCS from repo root; meshes
generated with `revmesh_cli` at the same three tiers as the GCI study).

1. **PDE**: axisymmetric potential flow around the F2 ogive —
   `phi_rr + phi_r/r + phi_zz = 0` on the annulus (r in [R(z), 20],
   z in [0, 5]), uniform stream U=1 along +z.
   - Wall: no-penetration Neumann `phi_r = R'(z) phi_z` (first-order in
     r; the second-order central variant suffered odd-even decoupling
     of the wall z-stencil on the cone — documented below).
   - Far field (r=20) and z-ends: Dirichlet `phi = U z` (undisturbed
     stream; disturbance decays as 1/r^2 laterally).
   - Structured index rebuilt per z-layer (the inner radius varies with
     z, unlike the F1 GCI case): nax x nrad grid, direct `spsolve`.
2. **Observables**: surface-adjacent speed q(z) at the first interior
   ring; `Cp(z) = 1 - q^2`.
3. **References**:
   - (A) Slender-body (Munk / linearized source superposition,
     Ashley & Landahl-style): `phi' = int sigma(xi)/sqrt((x-xi)^2+r^2)
     dxi`, `sigma = U R R'` (piecewise: cone then zero), Cp from the
     tangential derivative of the total potential along the surface.
     Composite Gauss-Legendre quadrature, split at the source kink.
   - (B) Independent high-resolution FD reference (401x161 grid, same
     PDE/BC/solver family, not a RevMesh mesh) — isolates the
     discretization error of the mesh-based solve.

## Results (junction stations z in [0.9, 1.15] excluded from headline
metrics — the R' kink makes both the FD wall condition and the slender
reference locally ill-posed; flagged per-station in the JSON)

| tier | nodes | nax | nrad | solve_s | dCp rms vs FD-ref | dCp rms vs slender | q err rms |
|---|---|---|---|---|---|---|---|
| coarse | 49,200 | 41 | 25 | 1.0 s | 0.0677 | 0.2076 | 0.0373 |
| mid | 122,496 | 58 | 33 | 2.5 s | 0.0585 | 0.2165 | 0.0318 |
| fine | 312,840 | 79 | 45 | 6.7 s | 0.0374 | 0.2147 | 0.0223 |

Cone/cylinder split (fine tier): vs FD-ref dCp rms cone 0.0759 /
cyl 0.0209; vs slender cone 0.3505 / cyl 0.1708.

## Honest assessment of evidence strength

- **vs FD reference (B)**: this is a *verification*-grade comparison
  (discretization error of the mesh-based solve, converging downward
  across tiers: q rms 0.037 -> 0.032 -> 0.022). It demonstrates the
  RevMesh F2 mesh supports a well-posed potential-flow solve with a
  smooth, converging surface-Cp extraction. It is NOT validation
  against nature/experiment.
- **vs slender-body (A)**: the ~0.2 rms dCp plateau that does NOT
  shrink with refinement is *model error of the analytic reference*
  itself: (i) the first-order source solution evaluated at r=R
  under-predicts surface speed (no inner-match correction); (ii) the F2
  cone slope 0.4 is far from slender. The FD solve (cross-checked
  against the independent fine-grid reference) is the more trustworthy
  of the two. The slender comparison therefore serves as a
  qualitative/physics sanity check (correct sign, correct shape:
  stagnation-ish nose, monotone acceleration to the shoulder, slow
  decay down the cylinder), not a quantitative standard.
- **Not executed**: Fluent/OpenFOAM drag and surface-Cp at matched Re
  against published wind-tunnel data. Without a solver this is
  impossible; per §6.1 B2 it is recorded as not-done rather than
  approximated by claims.

**Bottom line**: the validation line is honestly PARTIAL — a
physics-based degraded check (potential flow vs analytic + independent
fine-grid references) executed and documented; full validation remains
deferred until a CFD environment is available.

## What WOULD still be run when a solver exists (kept for the future)

- F2 ogive external flow, Re matching published wind-tunnel data
- Observables: drag coefficient, surface pressure distribution
- Solver: OpenFOAM simpleFoam (or Fluent), same settings both arms
- GCI-style paired mesh study per §7.5 on the 3D problem

## Debug notes (methodology, kept for reproducibility)

- The wall Neumann condition with `phi_z` taken as a central difference
  of *wall* node values decouples odd/even z-stations on the cone
  (oscillatory wall values, divergent SOR). Fix: evaluate `phi_z` on
  the first interior ring (j=1) instead. First-order radial wall
  condition used throughout (second-order variants amplified the
  junction kink).
- The cone/cylinder junction (z=1) is a genuine singular point of the
  wall condition (R' jumps 0.4 -> 0); excluded stations are flagged in
  the JSON (`"junction": true`).
- Data: `bench/results/2026-12-02/validation/` —
  `revmesh_f2_{coarse,mid,fine}.json` (full Cp tables),
  `cp_f2_fine.csv`, `summary.md`, `revmesh_f2_*_cli.txt` (exact CLI
  args), and the three `.msh` meshes (on NCS).
