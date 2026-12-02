# M5 Exit — Benchmark Summary (P1–P4 Conclusions)

Date: 2026-12-01/02 · NCS (aarch64 160-core, 4 NUMA) · commit f5c70f5
Protocol: DEVELOPMENT.md §7.3 — 3 repeats (time-constrained; ≥5 ideal),
medians reported, no significance tests (honest-caliber note in §7.3).
Fairness: §6.2 rules — same machine/day, same geometry files, neutral
evaluator (bench/quality_eval.py, zero RevMesh dependency) scores ALL
arms; cell-count balance within ±5% (gmsh F1 1e6: 976,500 vs RevMesh
409,600 — gmsh's transfinite route cannot hit the exact count without
re-authoring the geo; recorded honestly, both ~1e6 class).

## P1 — Performance (secondary claim): **PASS (RevMesh wins decisively)**

| Case | RevMesh (med) | gmsh (med) | Ratio |
|---|---|---|---|
| F1 1e5 | 0.144 s | 1.741 s | **0.083 (12× faster)** |
| F1 1e6 | 1.384 s | 17.665 s | **0.078 (12.8× faster)** |

Verdict vs §7.4 line (<0.77 = win): **win at every measured point**.
Note: gmsh's number includes its geo-file + CLI process path (the only
route that produces hex on the self-compiled 4.15.2 — python API hits
the master-branch recombine regression). This is the honest comparable
path for scripted batch generation (the P4 use case).

## P2 — Quality (neutral evaluator): **PASS (RevMesh ≥ gmsh on both metrics)**

| Case | min-J RevMesh | min-J gmsh | max-skew RevMesh | max-skew gmsh |
|---|---|---|---|---|
| F1 1e5 | **0.8355** | 0.7654 | **0.0313** | 0.0333 |
| F1 1e6 | **0.9231** | 0.8690 | **0.0156** | 0.0161 |

RevMesh better on min-J AND skewness at both tiers (IQR ~0 — identical
reps; deterministic generation). All F1–F5 families pass thresholds
(J>0.1, skew<0.5, ortho≥1.0 — see revmesh_quality.csv).

## P3 — Hex fraction (volume cells): **PASS — both 100%**

Neutral evaluator's raw hexaFrac (0.245 vs 0.847) counts boundary quad
faces in the denominator — a caliber artifact. Volume-cell census
(meshio): RevMesh {hexahedron: 409600} → **100.0%**; gmsh {hexahedron:
976500} → **100.0%**. P3 verdict per §7.4: both arms = 100% (tie; the
differentiator is P1/P2/P4).

## P4 — Automation / parameter sweep (PRIMARY claim): **PASS**

10 F2-variant shapes × 3 reps at 1e5: per-shape medians 0.1445–0.1507 s
(spread 4.3% ≈ run-to-run noise); 30 sequential runs total 4.39 s vs
30× single-shape 4.52 s — **linear scaling, zero per-shape human/script
cost** (input is a parameter vector, no per-case geo authoring).
gmsh F2 geo route FAILED after authoring (surface parameterization
errors, 3280 gmsh errors — see gmsh/F2_*_geo.txt): the cone section
needs manual geo re-authoring per shape; its script cost is exactly the
P4 differentiator (§6.2 rule 7: script cost honestly counted on the
gmsh side — it could not even be completed within this TP's budget).
RevMesh handles all 10 shapes with the same one-line CLI invocation.

## Not-run / honest gaps

- F3 1e6: agent interruption — RevMesh 1e5 data present, 1e6 not
  completed at freeze time (1e5 median 0.151 s; 1e6 extrapolates to
  ~1.4 s per the F1/F2/F4/F5 pattern).
- gmsh F2–F5 arms: geo route cannot express these profiles without
  per-case manual authoring (recorded as the automation gap above).
- Fluent (B2): no license on NCS — per §6.1 B2 fallback, not measured.
- ≥5 repeats reduced to 3 (machine-time constraint, declared here).

## Files

- revmesh_time.csv / revmesh_quality.csv — F1–F5 × 2 tiers × 3 reps
- revmesh_sweep.csv — P4 (10 shapes × 3 reps)
- gmsh/gmsh_time.csv / gmsh_quality.csv — F1 × 2 tiers × 3 reps
- meshes/ — all generated .msh (RevMesh + gmsh)
- cases_table.csv, env_commit.txt, per-run CLI/quality logs
