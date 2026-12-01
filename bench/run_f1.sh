#!/bin/bash
# F1 cylinder one-shot benchmark track (TP-6 / M1 exit):
#   revmesh_cli (generation) -> quality_eval.py (neutral scoring)
#   -> results under bench/results/<date>/f1/
#
# Run on NCS from the repo root:  ./bench/run_f1.sh [build-dir]
# Default build dir: build-release (falls back to build-debug).
set -uo pipefail

BUILD="${1:-build-release}"
if [ ! -x "${BUILD}/revmesh_cli" ]; then
  BUILD="build-debug"
fi
if [ ! -x "${BUILD}/revmesh_cli" ]; then
  echo "revmesh_cli not found (tried build-release, build-debug)"; exit 1
fi

DATE="$(date +%Y-%m-%d)"
OUT="bench/results/${DATE}/f1"
mkdir -p "${OUT}"

# F1 default configuration (S7 defaults): rIn=1 rOut=20 zLen=5
# nTheta=64 nRadial=32 nAxial=16 -> cells = (nAxial-1)*(nRadial-1)*nTheta
# = 15*31*64 = 29760 (regression track). For the ~10^6-cell track:
# nTheta=256, nRadial=64, nAxial=63 -> cells = 62*63*256 = 999,936.
CFG_M1="geometry.rIn=1.0 geometry.rOut=20.0 geometry.zLen=5.0 resolution.nTheta=64 resolution.nRadial=32 resolution.nAxial=16"
CFG_1M="geometry.rIn=1.0 geometry.rOut=20.0 geometry.zLen=5.0 resolution.nTheta=256 resolution.nRadial=64 resolution.nAxial=63"

run_one() {
  local tag="$1"; shift
  local cfg="$1"; shift
  echo "==> [${tag}] revmesh_cli generation"
  # NCS has no /usr/bin/time; wall clock via date, RSS via time -v when
  # available (fallback: plain wall time only).
  local t0 t1
  t0=$(date +%s.%N)
  "${BUILD}/revmesh_cli" --out msh ${cfg} \
    > "${OUT}/${tag}_cli.txt" 2>&1 || {
      echo "revmesh_cli FAILED for ${tag}"; return 1; }
  t1=$(date +%s.%N)
  echo "Elapsed (wall clock) time: $(echo "${t1} - ${t0}" | bc) s" \
    > "${OUT}/${tag}_time.txt"
  if command -v /usr/bin/time >/dev/null 2>&1; then
    /usr/bin/time -v "${BUILD}/revmesh_cli" --out msh ${cfg} \
      >> "${OUT}/${tag}_time.txt" 2>&1 || true
  fi
  mv revmesh.msh "${OUT}/${tag}_revmesh.msh" 2>/dev/null || true
  echo "==> [${tag}] neutral evaluation (quality_eval.py)"
  python3 bench/quality_eval.py "${OUT}/${tag}_revmesh.msh" \
    "${OUT}/${tag}_quality.json" | tee "${OUT}/${tag}_quality.txt"
}

cd "$(dirname "$0")/.."
git rev-parse HEAD > "${OUT}/env_commit.txt" 2>/dev/null || \
  echo "unknown" > "${OUT}/env_commit.txt"

run_one default "${CFG_M1}" || exit 1
run_one c1m "${CFG_1M}" || exit 1

# summary: time + quality CSV lines (per DEVELOPMENT §8 M1 exit:
# "produce one time/quality CSV row each" — rows only, no verdict)
{
  echo "tag,cells,elapsed_s,mem_kb"
  for tag in default c1m; do
    cells=$(python3 -c "import json;d=json.load(open('${OUT}/${tag}_quality.json'));print(d['cellCount'])")
    el=$(grep -oP 'Elapsed \(wall clock\) time: \K[0-9.]+' "${OUT}/${tag}_time.txt" | head -1)
    mem=$(grep -oP 'Maximum resident set size \(kbytes\): \K[0-9]+' "${OUT}/${tag}_time.txt" | head -1)
    echo "${tag},${cells},${el:-?},${mem:-?}"
  done
} > "${OUT}/f1_time.csv"

echo "==> neutral-evaluator quality rows (one per track, no verdicts):"

{
  echo "tag,cells,minJ,maxSkew,minOrtho,totalVol,firstLayerMin,smoothMax"
  for tag in default c1m; do
    python3 -c "
import json
d = json.load(open('${OUT}/${tag}_quality.json'))
print('${tag}', d['cellCount'], d['jacobianMin'], d['skewnessMax'],
      d['orthogonalityMin'], d['totalVolume'],
      d['firstLayerThicknessMin'], d['volumeSmoothnessMax'], sep=',')"
  done
} > "${OUT}/f1_quality.csv"

echo "==> results in ${OUT}/"
cat "${OUT}/f1_time.csv" "${OUT}/f1_quality.csv"
