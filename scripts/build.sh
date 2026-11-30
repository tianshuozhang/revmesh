#!/bin/bash
# RevMesh build script — runs on NCS (EulerOS bash).
# Usage: ./scripts/build.sh <debug|release|tsan|pedantic|test>
set -uo pipefail

MODE="${1:-}"
case "${MODE}" in
  debug|release|tsan|pedantic|test) ;;
  *) echo "usage: $0 <debug|release|tsan|pedantic|test>"; exit 2 ;;
esac

BUILD_DIR="build-${MODE}"
mkdir -p "${BUILD_DIR}"
JOBS=$(nproc)

if [ "${MODE}" = "test" ] || [ "${MODE}" = "debug" ]; then
  # NOTE: NCS gcc 10.3.1 lacks the libubsan.so.1 runtime (broken symlink,
  # no static archive shipped); UBSan cannot link. ASan-only is the working
  # subset on this machine. Re-add ,undefined when runtime is installed.
  FLAGS="-O1 -g -fno-omit-frame-pointer -fsanitize=address"
  BTYPE="Debug"
elif [ "${MODE}" = "release" ]; then
  FLAGS="-O3 -mcpu=native -Wall -Wextra -Wpedantic -Werror"
  BTYPE="Release"
elif [ "${MODE}" = "tsan" ]; then
  FLAGS="-O1 -g -fsanitize=thread"
  BTYPE="Debug"
elif [ "${MODE}" = "pedantic" ]; then
  FLAGS="-Werror -Wconversion -Wsign-conversion -Wshadow"
  BTYPE="Release"
fi

cd "$(dirname "$0")/.."

echo "==> configuring ${BUILD_DIR} (CMAKE_BUILD_TYPE=${BTYPE}, flags: ${FLAGS})"
cmake -S . -B "${BUILD_DIR}" \
  -DCMAKE_BUILD_TYPE="${BTYPE}" \
  -DCMAKE_CXX_FLAGS="${FLAGS}" \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
if [ $? -ne 0 ]; then echo "cmake configure FAILED for ${MODE}"; exit 1; fi

echo "==> building ${BUILD_DIR} with -j${JOBS}"
cmake --build "${BUILD_DIR}" --parallel "${JOBS}"
if [ $? -ne 0 ]; then echo "build FAILED for ${MODE}"; exit 1; fi

if [ "${MODE}" = "test" ] || [ "${MODE}" = "debug" ]; then
  echo "==> running ctest in ${BUILD_DIR}"
  mkdir -p build/test_logs
  ( cd "${BUILD_DIR}" && ctest --output-on-failure ) 2>&1 | tee "build/test_logs/ctest_${MODE}.log"
  # tolerate tee pipeline exit; check ctest result marker
  if grep -q "100% tests passed" "build/test_logs/ctest_${MODE}.log"; then
    echo "==> tests PASSED"
    exit 0
  else
    echo "==> tests FAILED"
    exit 1
  fi
fi

echo "==> ${MODE} build OK"
exit 0
