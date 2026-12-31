#!/usr/bin/env bash
# Exact actual Q240 fix-plain first and later stages; Q246/Q252 disposable packages.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?fresh scratch dir};test ! -e "$work";mkdir "$work";work=$(realpath "$work")
source=$(realpath "${3:?actual Q240 fix-plain cold+warm}")
late=$(realpath "${4:?actual Q240 fix-plain gen4 retained three}")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-252
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
python -B docs/research/Q-246/patch.py "$source" "$work/oracle" --mode plain >"$work/oracle.json"
for mode in control candidate;do python -B "$q/patch.py" "$source" "$work/$mode" --mode "$mode" >"$work/$mode.json";done
python -B "$q/patch.py" "$source" "$work/worker-plain" --mode plain >"$work/plain.json"
python -B "$q/patch.py" "$late" "$work/gen4" --mode plain >"$work/gen4.json"
python -B "$q/safety.py" "$work/worker-plain" "$work/safe-plain" >"$work/safe.json"
A=$(find "$source/releases" -name globe.js|head -n1);B=$(find "$work/candidate/releases" -name globe.js|head -n1)
node "$q/unit.mjs" "$(dirname "$A")" "$(dirname "$B")" >"$work/unit.json"
Q240_MODES=control,candidate node "$q/trace.cjs" "$work" "$work/results.json"
node "$q/guards.cjs" "$work" "$work/guards.json"
python -B "$q/reduce.py" "$work" "$q"
python -B "$q/stage-proof.py" "$work" "$source" "$late"
cp "$work/unit.json" "$q/unit.json"
cp "$work/guards.json" "$q/guards.json"
python -B "$q/verify.py"
python -B "$q/verify.py" "$work" "$source" "$late"
