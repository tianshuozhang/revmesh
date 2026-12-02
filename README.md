<div align="center">

# RevMesh

**Parallel structured hexahedral meshing for bodies of revolution**
**回转体参数化六面体网格生成库**

[![C++20](https://img.shields.io/badge/C%2B%2B-20-00599C?style=flat-square&logo=cplusplus&logoColor=white)]()
[![OpenMP](https://img.shields.io/badge/OpenMP-parallel-4B8BBE?style=flat-square)]()
[![Tests](https://img.shields.io/badge/tests-16%2F16-brightgreen?style=flat-square)]()
[![License: MIT](https://img.shields.io/badge/License-MIT-green?style=flat-square)]()
[![Mesh](https://img.shields.io/badge/output-.msh%20%7C%20.vtu-6f42c1?style=flat-square)]()

Parametric profile in → Fluent / OpenFOAM-ready all-hex mesh out.
No CAD, no GUI, no per-case scripting — a mesh generator designed for
**shape sweeps and optimization loops**.

</div>

---

## Why RevMesh?

General meshers (Gmsh, Fluent Meshing) are built for *interactive,
one-off* meshing of arbitrary CAD. But when your workload is *hundreds
of axisymmetric variants* — an optimization loop, a parameter study, a
batch of launch-vehicle nose shapes — the per-case scripting cost
dominates. RevMesh takes a **parameter vector** and returns a
**quality-verified structured hex mesh** in one call:

```python
from revmesh import make_cylinder_profile, generate

mesh = generate(make_cylinder_profile(r_in=1.0, r_out=20.0, z_len=5.0),
                n_theta=64, n_radial=32)
mesh.write_fluent("out.msh")     # → Fluent
mesh.write_vtu("out.vtu")        # → ParaView
print(mesh.quality())            # Jacobian / skewness / orthogonality / volume
```

## Highlights (measured, reproducible)

| | RevMesh | Gmsh (transfinite) |
|---|---|---|
| 10⁶-cell F1 annulus | **1.38 s** | 17.7 s (**12.8× slower**) |
| min-Jacobian (10⁶) | **0.923** | 0.869 |
| max skewness (10⁶) | **0.0156** | 0.0161 |
| hex fraction | 100 % | 100 % |
| 10-shape parameter sweep | **one CLI flag per shape** | per-case geo re-authoring |
| GCI (fine grid) | **1.43 %** | 1.97 % |

All numbers from the neutral-evaluator benchmark suite in `bench/`
(zero RevMesh dependency in the scorer), ≥3 repeats, medians, on a
160-core aarch64 node. See `bench/results/*/m5_exit/summary.md`.

Scaling: elliptic smoothing of a **10⁷-cell mesh in 3.8 s** (64
threads, TTM multicolor Gauss–Seidel); serial/parallel results are
bitwise identical.

## Pipeline

```
profile (line/arc segments)
   └→ 2D blocking      geometric stretching + corner alignment
   └→ revolution sweep → single structured hex block
   └→ [optional] hyperbolic march     boundary-layer / far-field layers
   └→ [optional] TTM elliptic smoothing (OpenMP, source-term variant)
   └→ .msh / .vtu writers + built-in quality report
```

Quality gates are first-class: every mesh ships with min-Jacobian,
skewness, orthogonality, volume-conservation (vs the analytic body
volume), and first-layer thickness — no silent degradation.

## Quick start

```bash
# build (Linux, aarch64 or x86_64, CMake ≥ 3.16, GCC ≥ 10)
./scripts/build.sh release

# cylinder annulus (F1)
./build-release/revmesh_cli --out msh

# compound profile: nose cone → shoulder → cylinder
./build-release/revmesh_cli profile.enabled=true \
    profile.line=0.6,0.0,1.0,0.5 profile.line=1.0,0.5,1.0,5.0 \
    resolution.nTheta=64 resolution.nRadial=32 --out msh
```

Python API via the ctypes binding: `python/revmesh/`.

## Layout

```
core/       C++20 library — L0 kernel / L1 stages / L2 orchestration
bindings/   C API (ctypes-friendly)
python/     Python package
apps/cli/   command-line generator
bench/      benchmark suite, neutral quality evaluator, Gmsh baselines
tests/      unit / golden / conformity / OpenMP tests (16 green)
docs/       full engineering docs: algorithm specs, frozen API
            contracts, benchmark protocol, task-level dev plan
```

## Documentation

The `docs/` directory is the single source of truth — an unusual but
deliberate choice: the project was developed contract-first
(specification → review → implementation → verification), and the docs
record that trail:

- `docs/DEVELOPMENT.md` — project constitution: scope, architecture,
  coding rules, benchmark protocol
- `docs/SPEC_ALGORITHMS.md` — mathematical spec of every pipeline stage
- `docs/API_CONTRACTS.md` — frozen interfaces (L0 kernel + stage layer)
- `docs/IMPLEMENTATION_PLAN.md` — the 17-task development plan, all done

## Limitations (honest list)

- Bodies of revolution only (that's the specialization that buys the
  speed and quality); general CAD is out of scope
- Pole singularities (closed-nose *solid-body interior* meshes) are
  prototyped but not productized — see `docs/DEVELOPMENT.md §3.2a`
- 64-thread parallel efficiency is 0.38 on 4-NUMA hosts (memory
  bandwidth wall, six-policy A/B study in `bench/results/*/m3_exit/`)
- Solver-level validation (wind-tunnel data) pending a licensed CFD
  environment; GCI verification was done with a direct Poisson solver

## License

MIT — see [LICENSE](LICENSE).

Started as a coursework prototype (Python scripts preserved in git
history), rebuilt contract-first into a benchmarked library.
