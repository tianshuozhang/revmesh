#!/bin/bash
# RevMesh M5 full-matrix runner (TP-15 / DEVELOPMENT.md §7.2-§7.4).
#
# Runs F1-F5 at 2 scale tiers (1e5, 1e6) x >=3 repeats each, plus the
# P4 parameter sweep (10 F2-variant shapes at 1e5), through revmesh_cli
# -> quality_eval.py -> CSV + JSON under bench/results/<date>/m5_exit/.
#
# Run on NCS from the repo root:
#   OMP_PROC_BIND=close OMP_PLACES=cores ./bench/run_revmesh.sh [build-dir]
set -uo pipefail

BUILD="${1:-build-release}"
if [ ! -x "${BUILD}/revmesh_cli" ]; then
  echo "revmesh_cli not found in ${BUILD}"; exit 1
fi

DATE="$(date +%Y-%m-%d)"
OUT="bench/results/${DATE}/m5_exit"
mkdir -p "${OUT}/meshes"

# >=3 repeats per config point (DEVELOPMENT §7.3: >=5 ideal; time-constrained
# M5 uses 3, reported honestly in summary.md).
REPS="${REPS:-3}"

cd "$(dirname "$0")/.."
git rev-parse HEAD > "${OUT}/env_commit.txt" 2>/dev/null || \
  echo "unknown" > "${OUT}/env_commit.txt"

# Generate case files
python3 bench/gen_cases.py --list > "${OUT}/cases_table.csv" 2>/dev/null
python3 bench/gen_cases.py > /dev/null 2>&1
python3 bench/gen_sweep.py > /dev/null 2>&1

# --- time CSV header ---
TIME_CSV="${OUT}/revmesh_time.csv"
QUAL_CSV="${OUT}/revmesh_quality.csv"
echo "family,tier,rep,cells,wall_s" > "${TIME_CSV}"
echo "family,tier,cells,minJ,maxSkew,minOrtho,totalVol,firstLayerMin,smoothMax,hexaFrac" > "${QUAL_CSV}"

run_one() {
  local family="$1"; local tier="$2"; local cli="$3"; local rep="$4"
  local tag="${family}_${tier}_r${rep}"
  local mesh="${OUT}/meshes/${tag}.msh"
  local t0 t1
  t0=$(date +%s.%N)
  ${BUILD}/revmesh_cli --out msh ${cli} > "${OUT}/${tag}_cli.txt" 2>&1
  local rc=$?
  t1=$(date +%s.%N)
  if [ $rc -ne 0 ]; then
    echo "${family},${tier},${rep},FAIL,$(echo "${t1} - ${t0}" | bc)" >> "${TIME_CSV}"
    return 1
  fi
  mv revmesh.msh "${mesh}" 2>/dev/null || true
  local wall=$(echo "${t1} - ${t0}" | bc)
  # neutral evaluation
  python3 bench/quality_eval.py "${mesh}" "${OUT}/${tag}_quality.json" \
    > "${OUT}/${tag}_quality.txt" 2>&1
  # extract cell count + quality row
  python3 -c "
import json
d = json.load(open('${OUT}/${tag}_quality.json'))
print('${family}','${tier}',d['cellCount'],d['jacobianMin'],d['skewnessMax'],
      d['orthogonalityMin'],d['totalVolume'],d['firstLayerThicknessMin'],
      d['volumeSmoothnessMax'],d['hexaFraction'],sep=',')
" >> "${QUAL_CSV}"
  echo "${family},${tier},${rep},${wall}" | \
    awk -F, '{printf "%s,%s,%s,%.6f,%.6f\n",$1,$2,$3,$4,$4}' >> "${TIME_CSV}"
  # also extract cell count for the time row
  local cells=$(python3 -c "import json;print(json.load(open('${OUT}/${tag}_quality.json'))['cellCount'])")
  # rewrite the last time row with cells
  sed -i "\$s/.*/${family},${tier},${rep},${cells},${wall}/" "${TIME_CSV}"
  echo "  [${tag}] cells=${cells} wall=${wall}s"
}

echo "==> F1-F5 x 2 tiers x ${REPS} reps"
for family in F1 F2 F3 F4 F5; do
  for tier in 1e5 1e6; do
    cli_file="bench/cases/${family}_${tier}.cli"
    cli=$(cat "${cli_file}" | tr -d '\n')
    for rep in $(seq 1 ${REPS}); do
      run_one "${family}" "${tier}" "${cli}" "${rep}" || true
    done
  done
done

echo "==> P4 parameter sweep (10 shapes x 1e5 x ${REPS} reps)"
SWEEP_CSV="${OUT}/revmesh_sweep.csv"
echo "idx,rNose,zCone,rep,cells,wall_s" > "${SWEEP_CSV}"
for idx in $(seq 0 9); do
  cli_file="bench/cases/sweep_${idx}.cli"
  cli=$(cat "${cli_file}" | tr -d '\n')
  rNose=$(python3 -c "import json;print(json.load(open('bench/cases/sweep_${idx}.json'))['rNose'])")
  zCone=$(python3 -c "import json;print(json.load(open('bench/cases/sweep_${idx}.json'))['zCone'])")
  for rep in $(seq 1 ${REPS}); do
    tag="sweep_${idx}_r${rep}"
    mesh="${OUT}/meshes/${tag}.msh"
    t0=$(date +%s.%N)
    ${BUILD}/revmesh_cli --out msh ${cli} > "${OUT}/${tag}_cli.txt" 2>&1
    rc=$?
    t1=$(date +%s.%N)
    wall=$(echo "${t1} - ${t0}" | bc)
    if [ $rc -ne 0 ]; then
      echo "${idx},${rNose},${zCone},${rep},FAIL,${wall}" >> "${SWEEP_CSV}"
      continue
    fi
    mv revmesh.msh "${mesh}" 2>/dev/null || true
    cells=$(python3 -c "import json;print(json.load(open('${OUT}/${tag}_cli.txt'.replace('_cli.txt','_cli.txt')))['cellCount'])" 2>/dev/null || \
            grep -oP 'cellCount\s+= \K[0-9]+' "${OUT}/${tag}_cli.txt" | head -1)
    echo "${idx},${rNose},${zCone},${rep},${cells},${wall}" >> "${SWEEP_CSV}"
    echo "  [sweep_${idx}_r${rep}] cells=${cells} wall=${wall}s"
  done
done

echo "==> done. results in ${OUT}/"
echo "time: ${TIME_CSV}"
echo "quality: ${QUAL_CSV}"
echo "sweep: ${SWEEP_CSV}"
