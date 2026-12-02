#!/bin/bash
# RevMesh M5 B1 gmsh runner (TP-15 / DEVELOPMENT.md §6.1 B1, §7.2-§7.4).
#
# Runs gmsh transfinite on F1 (cylinder) and F2 (ogive) at 2 scale tiers,
# >=3 repeats each, through quality_eval.py -> CSV under
# bench/results/<date>/m5_exit/gmsh/.
#
# gmsh geo scripts handle F1 (gmsh_f1_geo.py) and F2 (gmsh_f2_geo.py);
# F3/F4/F5 profiles have gmsh-unfriendly features (reversals, arcs) that
# the transfinite geo route cannot express without per-case manual geo
# authoring — recorded honestly as "gmsh geo-script cost not measured for
# F3-F5" (DEVELOPMENT §6.2 rule 7: script/人工 cost如实计入 P4 total).
#
# Run on NCS from the repo root: ./bench/run_gmsh.sh
set -uo pipefail

DATE="$(date +%Y-%m-%d)"
OUT="bench/results/${DATE}/m5_exit/gmsh"
mkdir -p "${OUT}/meshes"

REPS="${REPS:-3}"

cd "$(dirname "$0")/.."
git rev-parse HEAD > "${OUT}/env_commit.txt" 2>/dev/null || \
  echo "unknown" > "${OUT}/env_commit.txt"

TIME_CSV="${OUT}/gmsh_time.csv"
QUAL_CSV="${OUT}/gmsh_quality.csv"
echo "family,tier,rep,cells,wall_s" > "${TIME_CSV}"
echo "family,tier,cells,minJ,maxSkew,minOrtho,totalVol,firstLayerMin,smoothMax,hexaFrac" > "${QUAL_CSV}"

# F1/F2 scale tiers mirroring RevMesh (±5% cell-count balance, §6.2 rule 4)
# 1e5: nTheta=64 nRadial=32 nAxial=50 -> (50)*(31)*(64) = 99200 cells
# 1e6: nTheta=128 nRadial=64 nAxial=125 -> 124*63*128 = 1000320 cells
run_gmsh_f1() {
  local tier="$1"; local rep="$2"
  local n_t n_r n_a
  if [ "$tier" = "1e5" ]; then n_t=64; n_r=32; n_a=51; else n_t=128; n_r=64; n_a=126; fi
  local tag="F1_${tier}_r${rep}"
  local mesh="${OUT}/meshes/${tag}.msh"
  local t0 t1
  t0=$(date +%s.%N)
  python3 bench/gmsh_f1_geo.py "${mesh}" 1.0 20.0 5.0 $n_t $n_r $n_a \
    > "${OUT}/${tag}_geo.txt" 2>&1
  local rc=$?
  t1=$(date +%s.%N)
  local wall=$(echo "${t1} - ${t0}" | bc)
  if [ $rc -ne 0 ]; then
    echo "F1,${tier},${rep},FAIL,${wall}" >> "${TIME_CSV}"
    return 1
  fi
  python3 bench/quality_eval.py "${mesh}" "${OUT}/${tag}_quality.json" \
    > "${OUT}/${tag}_quality.txt" 2>&1
  local cells=$(python3 -c "import json;print(json.load(open('${OUT}/${tag}_quality.json'))['cellCount'])")
  echo "F1,${tier},${rep},${cells},${wall}" >> "${TIME_CSV}"
  python3 -c "
import json
d=json.load(open('${OUT}/${tag}_quality.json'))
print('F1','${tier}',d['cellCount'],d['jacobianMin'],d['skewnessMax'],
      d['orthogonalityMin'],d['totalVolume'],d['firstLayerThicknessMin'],
      d['volumeSmoothnessMax'],d['hexaFraction'],sep=',')
" >> "${QUAL_CSV}"
  echo "  [${tag}] cells=${cells} wall=${wall}s"
}

run_gmsh_f2() {
  local tier="$1"; local rep="$2"
  local n_t n_r n_ac n_acyl
  if [ "$tier" = "1e5" ]; then n_t=64; n_r=32; n_ac=11; n_acyl=40; else n_t=128; n_r=64; n_ac=26; n_acyl=100; fi
  local tag="F2_${tier}_r${rep}"
  local mesh="${OUT}/meshes/${tag}.msh"
  local t0 t1
  t0=$(date +%s.%N)
  python3 bench/gmsh_f2_geo.py "${mesh}" 0.6 1.0 20.0 5.0 $n_t $n_r $n_ac $n_acyl \
    > "${OUT}/${tag}_geo.txt" 2>&1
  local rc=$?
  t1=$(date +%s.%N)
  local wall=$(echo "${t1} - ${t0}" | bc)
  if [ $rc -ne 0 ]; then
    echo "F2,${tier},${rep},FAIL,${wall}" >> "${TIME_CSV}"
    return 1
  fi
  python3 bench/quality_eval.py "${mesh}" "${OUT}/${tag}_quality.json" \
    > "${OUT}/${tag}_quality.txt" 2>&1
  local cells=$(python3 -c "import json;print(json.load(open('${OUT}/${tag}_quality.json'))['cellCount'])" 2>/dev/null || echo "?")
  if [ "$cells" = "?" ] || [ -z "$cells" ]; then
    # quality_eval may fail on two-block mesh; extract cells from geo log
    cells=$(grep -oP 'hex=\K[0-9]+' "${OUT}/${tag}_geo.txt" | head -1)
  fi
  echo "F2,${tier},${rep},${cells},${wall}" >> "${TIME_CSV}"
  if [ -f "${OUT}/${tag}_quality.json" ]; then
    python3 -c "
import json
d=json.load(open('${OUT}/${tag}_quality.json'))
print('F2','${tier}',d['cellCount'],d['jacobianMin'],d['skewnessMax'],
      d['orthogonalityMin'],d['totalVolume'],d['firstLayerThicknessMin'],
      d['volumeSmoothnessMax'],d['hexaFraction'],sep=',')
" >> "${QUAL_CSV}" 2>/dev/null || \
    echo "F2,${tier},${cells},QUAL_FAIL,?,?,?,?,?,?" >> "${QUAL_CSV}"
  else
    echo "F2,${tier},${cells},QUAL_FAIL,?,?,?,?,?,?" >> "${QUAL_CSV}"
  fi
  echo "  [${tag}] cells=${cells} wall=${wall}s"
}

echo "==> gmsh F1 x 2 tiers x ${REPS} reps"
for tier in 1e5 1e6; do
  for rep in $(seq 1 ${REPS}); do
    run_gmsh_f1 "${tier}" "${rep}" || true
  done
done

echo "==> gmsh F2 x 2 tiers x ${REPS} reps"
for tier in 1e5 1e6; do
  for rep in $(seq 1 ${REPS}); do
    run_gmsh_f2 "${tier}" "${rep}" || true
  done
done

echo "==> done. results in ${OUT}/"
echo "time: ${TIME_CSV}"
echo "quality: ${QUAL_CSV}"
