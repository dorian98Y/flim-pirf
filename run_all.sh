#!/usr/bin/env bash
# 一键跑完：解 p_IRF → 应用到两个 cube → 出相图 → 15 项自检
# 用法：  ./run_all.sh [输出目录]        默认 out/
#         PYTHON=/usr/bin/python3 ./run_all.sh
set -euo pipefail
cd "$(dirname "$0")"

PY="${PYTHON:-python3}"
OUT="${1:-out}"
REF=data/nadh_ref.sdt
CUBES=(data/kidney-lbtene-fiber-highphoto.sdt data/kidney-aki-lbtene-fiber-highphoto.sdt)

"$PY" - <<'EOF' || { echo "依赖缺失：$PY -m pip install numpy sdtfile matplotlib"; exit 1; }
import numpy, sdtfile, matplotlib
EOF

mkdir -p "$OUT"

echo "== stage 1: solve p_IRF =="
"$PY" scripts/solve_pirf.py --ref "$REF" --ch 0 --tau 0.434 \
      --b auto --bins 64 --out "$OUT/pirf.npz"

echo
echo "== stage 2: apply to cubes =="
ARGS=(scripts/apply_pirf.py --pirf "$OUT/pirf.npz" --out "$OUT/corrected"
      --block 0 --b auto --min-photons auto --tau-mode discrete)
for c in "${CUBES[@]}"; do ARGS+=(--cube "$c"); done
"$PY" "${ARGS[@]}"

echo
echo "== stage 3: phasor figures (raw vs p_IRF) =="
"$PY" scripts/plot_phasor.py --indir "$OUT/corrected" --out "$OUT/figs"

echo
echo "== verify =="
VARGS=(scripts/verify_pipeline.py --ref "$REF" --tau 0.434 --b auto --ch 0
       --workdir "$OUT/verify")
for c in "${CUBES[@]}"; do VARGS+=(--cube "$c"); done
"$PY" "${VARGS[@]}"

echo
echo "全部完成。输出在 $OUT/（pirf.npz、corrected/、figs/、verify/）"
