cmake_minimum_required(VERSION 3.16)
project(revmesh LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# ---------------------------------------------------------------------------
# OpenMP (TP-11: parallel TTM smoother). Searched once, flags propagated via
# the imported target's INTERFACE. The serial golden build (no OpenMP found)
# is NOT silently degraded: the parallel smoother TU and its test are only
# registered when OpenMP exists — reported loudly here.
# ---------------------------------------------------------------------------
find_package(OpenMP REQUIRED)
if(OpenMP_FOUND)
  message(STATUS "OpenMP found: flags='${OpenMP_CXX_FLAGS}'")
else()
  message(FATAL_ERROR "OpenMP not found: TP-11 parallel smoother requires -fopenmp on NCS gcc 10.3.1")
endif()

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug)
endif()

# ---------------------------------------------------------------------------
# L0 kernel — no dependencies on upper layers
# ---------------------------------------------------------------------------
add_library(revmesh_kernel
  # TP-1: core/math + core/profile are header-only; volume.cpp is the
  # self-contained header compile-check TU (DEVELOPMENT.md §4.6.6).
  core/profile/volume.cpp
  # TP-3: L0 quality metrics (SPEC S5 six metrics, single-cell + batch).
  core/quality/metrics.cpp
  # TP-5: L0 io writers (SPEC S6.1 .msh + S6.2 VTU) + writer registry.
  core/io/msh_writer.cpp
  core/io/vtu_writer.cpp
)
target_include_directories(revmesh_kernel PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_features(revmesh_kernel PUBLIC cxx_std_20)

# ---------------------------------------------------------------------------
# L1 stages — depends only on L0
# ---------------------------------------------------------------------------
add_library(revmesh_stages
  core/stages/placeholder.cpp
  # TP-7: block2d stage (SPEC S2.1–S2.3: radial distribution + corner
  # alignment). core/math/radial.hpp is header-only L0 (compile-checked
  # via the block2d TU and its dedicated test).
  core/stages/block2d.cpp
  # TP-8: sweep stage (SPEC S2.4: arbitrary-profile swept 3D block).
  core/stages/sweep.cpp
  # TP-10: TTM elliptic smoother stage (SPEC S3.1–S3.3, serial multicolor GS).
  core/stages/smooth.cpp
  # TP-11: OpenMP-parallel TTM smoother (SPEC S3.4; §4.6.4 parallel rules).
  # The parallel TU needs -fopenmp at COMPILE time; the library stays
  # OpenMP-free otherwise (libgomp is only pulled in by TUs containing
  # actual omp pragmas).
  # CMake 3.16 note: the imported target OpenMP::OpenMP is not reliably
  # created by FindOpenMP on this toolchain — use the plain variables
  # ${OpenMP_CXX_FLAGS} / ${OpenMP_CXX_LIBRARIES} instead.
  core/stages/smooth_omp.cpp
  # TP-14: Hyperbolic march stage (SPEC S4.1–S4.3, Steger–Chaussee 2D).
  core/stages/march.cpp
  # M6: source-term TTM smoother (SPEC S3.1 "含控制函数 P_d", HexOpt 前置).
  # Independent component — shares no TU with smooth.cpp (each keeps its
  # own anonymous-namespace helpers, same pattern as smooth_omp.cpp).
  core/stages/smooth_src.cpp
  # L5 prototype: pole-core block (DEVELOPMENT §3.2a option A, phase-2
  # interior mesh — pole collapse with explicit wedge accounting).
  core/stages/pole_core.cpp
)
target_compile_options(revmesh_stages PRIVATE ${OpenMP_CXX_FLAGS})
target_link_libraries(revmesh_stages
  PUBLIC revmesh_kernel
  PRIVATE ${OpenMP_CXX_LIBRARIES}
)

# ---------------------------------------------------------------------------
# L2 orchestration — depends only on L1
# ---------------------------------------------------------------------------
add_library(revmesh_orchestration
  # TP-4: L2 pipeline — Status/Config/PipelineStage + cylinder O-grid
  # generation stage + quality stage (header-only status/config/pipeline).
  core/orchestration/cylinder_stage.cpp
  core/orchestration/quality_stage.cpp
  # TP-8: profile path pipeline stage (block2d -> sweep wiring).
  core/orchestration/sweep_stage.cpp
)
target_link_libraries(revmesh_orchestration PUBLIC revmesh_stages)

# ---------------------------------------------------------------------------
# L3 bindings — depends only on L2 public API (TP-12).
# Route decision: pybind11 is NOT available on NCS (Python 3.9.9, no
# importable module, no installable wheel from the intranet mirror), so the
# binding is a plain C API (extern "C" in bindings/revmesh_py.cpp) consumed
# from Python via the standard-library ctypes module — zero third-party
# dependencies. revmesh_bindings stays the C++ archive for the C API;
# revmesh_shared is the shared library ctypes actually loads.
# ---------------------------------------------------------------------------
add_library(revmesh_bindings
  bindings/revmesh_py.cpp
)
target_link_libraries(revmesh_bindings PRIVATE revmesh_orchestration)

add_library(revmesh_shared SHARED
  bindings/revmesh_py.cpp
)
target_link_libraries(revmesh_shared PRIVATE revmesh_orchestration)
set_target_properties(revmesh_shared PROPERTIES
  OUTPUT_NAME "revmesh_shared"
)
# The shared library pulls the whole L2->L1->L0 archive chain (ASan-instrumented
# in debug/test builds); every archive object must be PIC for the shared link.
set_target_properties(revmesh_kernel revmesh_stages revmesh_orchestration
  PROPERTIES POSITION_INDEPENDENT_CODE ON)

# ---------------------------------------------------------------------------
# CLI application (L3)
# ---------------------------------------------------------------------------
add_executable(revmesh_cli
  apps/cli/main.cpp
)
target_link_libraries(revmesh_cli PRIVATE revmesh_orchestration)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------
enable_testing()
add_executable(revmesh_tests
  tests/test_placeholder.cpp
)
target_link_libraries(revmesh_tests PRIVATE revmesh_orchestration)
add_test(NAME revmesh_placeholder_test COMMAND revmesh_tests)

add_executable(test_block
  tests/test_block.cpp
)
target_link_libraries(test_block PRIVATE revmesh_kernel)
add_test(NAME revmesh_block_test COMMAND test_block)

add_executable(test_topology
  tests/test_topology.cpp
)
target_link_libraries(test_topology PRIVATE revmesh_kernel)
add_test(NAME revmesh_topology_test COMMAND test_topology)

# TP-1 tests (L0 math + profile), RM_EXPECT style per test_placeholder.cpp
add_executable(test_math
  tests/test_math.cpp
)
target_link_libraries(test_math PRIVATE revmesh_kernel)
add_test(NAME revmesh_math_test COMMAND test_math)

add_executable(test_profile
  tests/test_profile.cpp
)
target_link_libraries(test_profile PRIVATE revmesh_kernel)
add_test(NAME revmesh_profile_test COMMAND test_profile)

# TP-3: L0 quality metrics tests (SPEC S5, analytic constructions).
add_executable(test_quality
  tests/test_quality.cpp
)
target_link_libraries(test_quality PRIVATE revmesh_kernel)
add_test(NAME revmesh_quality_test COMMAND test_quality)

# TP-4: L2 orchestration pipeline tests (config/pipeline/cylinder/quality).
add_executable(test_orchestration
  tests/test_orchestration.cpp
)
target_link_libraries(test_orchestration PRIVATE revmesh_orchestration)
add_test(NAME revmesh_orchestration_test COMMAND test_orchestration)

# TP-5: L0 io writer tests (SPEC S6.1/.2, read-back reconciliation).
add_executable(test_io
  tests/test_io.cpp
)
target_link_libraries(test_io PRIVATE revmesh_orchestration)
add_test(NAME revmesh_io_test COMMAND test_io)

# TP-7: radial distribution tests (SPEC S2.2 geometric stretching solver).
add_executable(test_radial
  tests/test_radial.cpp
)
target_link_libraries(test_radial PRIVATE revmesh_kernel)
add_test(NAME revmesh_radial_test COMMAND test_radial)

# TP-7: block2d stage tests (SPEC S2.1–S2.3, corner alignment + layouts).
add_executable(test_block2d
  tests/test_block2d.cpp
)
target_link_libraries(test_block2d PRIVATE revmesh_stages)
add_test(NAME revmesh_block2d_test COMMAND test_block2d)

# TP-8: sweep stage + L2 SweepStage wiring tests (SPEC S2.4, DoD ①–④).
add_executable(test_sweep
  tests/test_sweep.cpp
)
target_link_libraries(test_sweep PRIVATE revmesh_orchestration)
add_test(NAME revmesh_sweep_test COMMAND test_sweep)

# TP-9: golden tests (M2 exit — quantized-text FNV-1a hashes, §4.6.9;
# baselines generated on NCS, see tests/golden/README.md).
add_executable(test_golden
  tests/test_golden.cpp
)
target_link_libraries(test_golden PRIVATE revmesh_orchestration)
add_test(NAME revmesh_golden_test COMMAND test_golden)

# TP-9: interface-conformity tests (DEVELOPMENT §9 risk item — shared-face
# node correspondence + mismatch rejection).
add_executable(test_conformity
  tests/test_conformity.cpp
)
target_link_libraries(test_conformity PRIVATE revmesh_orchestration)
add_test(NAME revmesh_conformity_test COMMAND test_conformity)

# TP-10: TTM elliptic smoother tests (SPEC S3.1–S3.3, DoD ①–⑤).
add_executable(test_smooth
  tests/test_smooth.cpp
)
target_link_libraries(test_smooth PRIVATE revmesh_stages)
add_test(NAME revmesh_smooth_test COMMAND test_smooth)

# TP-11: OpenMP-parallel smoother tests (DoD ①–⑤: serial-vs-parallel
# quantized consistency, determinism, Dirichlet boundary, periodic K,
# thread-count invariance). Needs -fopenmp at compile+link (libgomp).
add_executable(test_smooth_omp
  tests/test_smooth_omp.cpp
)
target_compile_options(test_smooth_omp PRIVATE ${OpenMP_CXX_FLAGS})
target_link_libraries(test_smooth_omp
  PRIVATE revmesh_stages
  PRIVATE ${OpenMP_CXX_LIBRARIES}
)
add_test(NAME revmesh_smooth_omp_test COMMAND test_smooth_omp)

# TP-11: 10^6-cell F1 smooth micro-benchmark, serial vs OpenMP (data for
# TP-13/M3; not a test — timing noise must not gate CI). Runs on demand:
#   ./build-release/micro_smooth 50 50 32
add_executable(micro_smooth
  bench/micro_smooth.cpp
)
target_compile_options(micro_smooth PRIVATE ${OpenMP_CXX_FLAGS})
target_link_libraries(micro_smooth
  PRIVATE revmesh_stages
  PRIVATE ${OpenMP_CXX_LIBRARIES}
)

# TP-13: 10^7-cell strong-scaling benchmark (sweep+smooth kernel, M3 exit
# criterion 10^7 < 60 s; not a test — timing noise must not gate CI).
#   OMP_PROC_BIND=close OMP_PLACES=cores ./build-release/scaling_smooth \
#     460 64 340 50 3 1 8 16 32 64 128
add_executable(scaling_smooth
  bench/scaling_smooth.cpp
)
target_compile_options(scaling_smooth PRIVATE ${OpenMP_CXX_FLAGS})
target_link_libraries(scaling_smooth
  PRIVATE revmesh_stages
  PRIVATE ${OpenMP_CXX_LIBRARIES}
)

# TP-14: Hyperbolic march stage tests (SPEC S4.1–S4.3).
add_executable(test_march
  tests/test_march.cpp
)
target_link_libraries(test_march PRIVATE revmesh_kernel revmesh_stages)
add_test(NAME revmesh_march_test COMMAND test_march)

# M6: source-term TTM smoother tests (SPEC S3.1 P_d, DoD ①–④).
add_executable(test_smooth_src
  tests/test_smooth_src.cpp
)
target_link_libraries(test_smooth_src PRIVATE revmesh_stages)
add_test(NAME revmesh_smooth_src_test COMMAND test_smooth_src)

# L5 prototype: pole-core block tests (DEVELOPMENT §3.2a option A,
# phase-2 interior mesh; DoD ①–⑤: generation, volume identity vs the
# analytic frustum, explicit wedge counts, outer all-hex, interface
# conformity).
add_executable(test_pole_core
  tests/test_pole_core.cpp
)
target_link_libraries(test_pole_core PRIVATE revmesh_kernel revmesh_stages)
add_test(NAME revmesh_pole_core_test COMMAND test_pole_core)
