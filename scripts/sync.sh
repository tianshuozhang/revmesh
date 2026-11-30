#!/bin/bash
# RevMesh sync: Windows host <-> NCS (~/work/revmesh)
# Usage:
#   ./scripts/sync.sh push   # host -> NCS (exclude .git/build/bench/results)
#   ./scripts/sync.sh pull   # NCS -> host (build/test_logs back)
set -euo pipefail

REMOTE="${NCS_HOST:-NCS}"
DEST="~/work/revmesh"

cmd_push() {
  if command -v rsync >/dev/null 2>&1; then
    rsync -avz \
      --exclude '.git' \
      --exclude 'build' \
      --exclude 'build-*' \
      --exclude 'bench/results' \
      ./ "${REMOTE}:${DEST}/"
  else
    echo "rsync not found; falling back to tar-over-ssh"
    tar -czf - \
      --exclude='.git' \
      --exclude='build' \
      --exclude='build-*' \
      --exclude='bench/results' \
      . | ssh "${REMOTE}" "mkdir -p ${DEST} && tar -xzf - -C ${DEST}"
  fi
}

cmd_pull() {
  mkdir -p build/test_logs
  if command -v rsync >/dev/null 2>&1; then
    rsync -avz "${REMOTE}:${DEST}/build/test_logs/" ./build/test_logs/
  else
    echo "rsync not found; falling back to tar-over-ssh"
    ssh "${REMOTE}" "cd ${DEST} && tar -czf - build/test_logs" | tar -xzf -
  fi
}

case "${1:-}" in
  push) cmd_push ;;
  pull) cmd_pull ;;
  *) echo "usage: $0 {push|pull}"; exit 2 ;;
esac
