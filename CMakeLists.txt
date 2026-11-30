cmake_minimum_required(VERSION 3.16)
project(revmesh LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Debug)
endif()

# ---------------------------------------------------------------------------
# L0 kernel — no dependencies on upper layers
# ---------------------------------------------------------------------------
add_library(revmesh_kernel
  core/math/placeholder.cpp
)
target_include_directories(revmesh_kernel PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_features(revmesh_kernel PUBLIC cxx_std_20)

# ---------------------------------------------------------------------------
# L1 stages — depends only on L0
# ---------------------------------------------------------------------------
add_library(revmesh_stages
  core/stages/placeholder.cpp
)
target_link_libraries(revmesh_stages PUBLIC revmesh_kernel)

# ---------------------------------------------------------------------------
# L2 orchestration — depends only on L1
# ---------------------------------------------------------------------------
add_library(revmesh_orchestration
  core/orchestration/placeholder.cpp
)
target_link_libraries(revmesh_orchestration PUBLIC revmesh_stages)

# ---------------------------------------------------------------------------
# L3 bindings — depends only on L2 public API
# ---------------------------------------------------------------------------
add_library(revmesh_bindings
  bindings/placeholder.cpp
)
target_link_libraries(revmesh_bindings PRIVATE revmesh_orchestration)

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
