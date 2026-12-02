# Validation Line (TP-16 / M6, DEVELOPMENT §7.5 split)

**Status: NOT EXECUTED — no environment.**

Verification (GCI, mesh-convergence) is executed in `run_gci.sh` with a
scipy Poisson solver. Validation (comparison against wind-tunnel data
for the F2 ogive) requires a CFD solver (OpenFOAM/SU2/Fluent) — none
available on NCS (pure intranet, no license, documented in
bench/env.json). Per §6.1 B2 fallback: recorded honestly, deferred until
a licensed environment is available.

What WOULD be run (kept for the future):
- F2 ogive external flow, Re matching published wind-tunnel data
- Observables: drag coefficient, surface pressure distribution
- Solver: OpenFOAM simpleFoam (or Fluent), same settings both arms
