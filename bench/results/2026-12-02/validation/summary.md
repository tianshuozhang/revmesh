# F2 potential-flow validation summary (2026-12-02)

Solver: axisymmetric Laplace FD on RevMesh structured mesh, spsolve direct.
References: (A) slender-body linearized source superposition (model error included);
(B) independent 401x161 FD reference (discretization error only).

| tier | nodes | nax | nrad | solve_s | dcp_rms vs FD-ref | dcp_rms vs slender | q_err rms |
|---|---|---|---|---|---|---|---|
| coarse | 49200 | 41 | 25 | 1.0 | 0.0677 | 0.2076 | 0.03725 |
| mid | 122496 | 58 | 33 | 2.5 | 0.0585 | 0.2165 | 0.03182 |
| fine | 312840 | 79 | 45 | 6.7 | 0.0374 | 0.2147 | 0.02227 |
