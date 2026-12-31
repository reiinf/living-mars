#!/usr/bin/env bash
# Exact actual Q240 fix-plain first and later stages; research only, no deploy.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?fresh scratch dir};test ! -e "$work";mkdir "$work";work=$(realpath "$work")
source=$(realpath "${3:?actual Q240 fix-plain cold+warm}")
late=$(realpath "${4:?actual Q240 fix-plain gen4 retained three}")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-246
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
ln -s "$source" "$work/oracle"
python -B "$q/patch.py" "$source" "$work/control" --mode control >"$work/control.json"
python -B "$q/patch.py" "$source" "$work/worker" --mode worker >"$work/worker.json"
python -B "$q/patch.py" "$source" "$work/worker-plain" --mode plain >"$work/worker-plain.json"
python -B "$q/patch.py" "$late" "$work/gen4" --mode plain >"$work/gen4.json"
A=$(find "$source/releases" -name globe.js|head -n1);B=$(find "$work/worker/releases" -name globe.js|head -n1)
node "$q/unit.mjs" "$(dirname "$A")" "$(dirname "$B")" >"$work/unit.json"
Q240_MODES=control,worker node "$q/trace.cjs" "$work" "$work/results.json"
node "$q/guards.cjs" "$work" "$work/guards.json"
python -B "$q/reduce.py" "$work" "$q"
python -B "$q/stage-proof.py" "$work" "$source" "$late"
cp "$work/unit.json" "$q/unit.json"
cp "$work/guards.json" "$q/guards.json"
python -B "$q/verify.py"
python -B "$q/verify.py" "$work" "$source" "$late"
