<div align="center">

# RevMesh (Gyro-spawns)

**并行回转体六面体网格生成库**
**Parallel hexahedral mesh generation library for bodies of revolution**

![C++20](https://img.shields.io/badge/C%2B%2B-20-00599C?style=flat-square&logo=cplusplus&logoColor=white)
![OpenMP](https://img.shields.io/badge/OpenMP-multicolor-4B8BBE?style=flat-square)
![Output](https://img.shields.io/badge/Output-.msh%20%7C%20.vtu-6f42c1?style=flat-square)
![License](https://img.shields.io/badge/License-MIT-green?style=flat-square)

</div>

---

## 📖 Overview · 简介

**English** — RevMesh generates structured all-hexahedral meshes of
axisymmetric bodies (cylinders, cones, ogives, compound profiles) from a
parametric profile description, for CFD solvers such as Fluent and OpenFOAM.
The pipeline is: 2D meridional block layout (geometric stretching +
corner alignment) → revolution sweep → optional Thompson TTM elliptic
smoothing (multicolor Gauss-Seidel, OpenMP-parallel) → `.msh`/`.vtu` output
with built-in quality metrics. Developed and benchmarked on a 160-core
aarch64 server; the million-cell F1 annulus meshes in seconds with verified
serial/parallel bitwise consistency.

**中文** — RevMesh 从参数化轴截面（profile）自动生成回转体外形的高质量
全六面体结构网格，输出 Fluent / OpenFOAM 可直接读入的 `.msh` 与 `.vtu`。
管线：2D 轴截面分块（几何拉伸 + 拐点对齐）→ 回转扫掠 → Thompson TTM
椭圆光滑（多色 Gauss-Seidel，OpenMP 并行）→ 输出 + 内置质量度量
（Jacobian / skewness / orthogonality / 体积守恒）。

## 🚀 Quick Start · 快速开始

```bash
# build (aarch64 / x86_64 Linux)
./scripts/build.sh release
./build-release/revmesh_cli                                     # F1 cylinder
./build-release/revmesh_cli profile.enabled=true \
    profile.line=1,0,0.7,1.5 profile.line=0.7,1.5,1.3,4.0 \
    profile.line=1.3,4.0,1.0,5.0 --out msh                      # compound profile
```

## 🗺️ Roadmap · 路线

| Milestone | Content | Status |
|---|---|---|
| M1 | Skeleton: L0 kernel + cylinder O-grid + `.msh`/`.vtu` writers | ✅ |
| M2 | Arbitrary-profile sweep + corner alignment + golden tests | ✅ |
| M3 | TTM elliptic smoothing, OpenMP-parallel (29.7× @ 10⁶ cells) | ✅ (TP-13 tuning pending) |
| M4 | Hyperbolic far-field marching | ⏳ |
| M5 | Full benchmark matrix vs Gmsh & neutral evaluator | ⏳ |
| M6 | GCI solver-level verification | ⏳ |

## 📊 Verified Numbers · 实测数据

- 10⁶-cell F1 annulus: full pipeline **3.8 s**; quality metrics
  (min-J 0.87, skewness 0.008, orthogonality 1.0) all pass
- Elliptic smoothing, 10⁶ cells × 50 iterations: serial 15.8 s →
  32 threads **0.53 s** (29.7×), serial/parallel bitwise-identical
- Mesh volume vs analytic reference: relative error ≤ 5×10⁻¹⁴
  (chord-exact caliber)

## 📁 Layout · 目录

```
core/            C++ library (L0 kernel / L1 stages / L2 orchestration)
bindings/        ctypes C API binding
python/          Python package wrapper
apps/cli/        command-line generator
docs/            development docs (constitution / spec / plan / workflow / API contracts)
bench/           benchmark suite + neutral quality evaluator + baselines
tests/           unit / golden / conformity / OpenMP tests (15 green)
scripts/         build & sync tooling
```

## 📜 License · 许可证

MIT — see [LICENSE](LICENSE). The legacy coursework scripts (the Python
prototype this project started from) remain in the git history.

---
*RevMesh is research software: a graduation-project-turned-library. `docs/`
records the full development process — algorithm specs, frozen API
contracts per milestone, benchmark protocols, and the agent-driven
engineering workflow.*
