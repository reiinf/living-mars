#!/usr/bin/env bash
# Exact actual Q234 two-generation stage; research only, no live write/deploy.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?fresh scratch dir};test ! -e "$work";mkdir "$work";work=$(realpath "$work")
source=$(realpath "${3:?actual Q234 candidate directory (cold+warm)}")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-240
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
ln -s "$source" "$work/oracle"
python -B "$q/instrument.py" "$source" "$work/control" >"$work/control.json"
Q240_MODES=control node "$q/trace.cjs" "$work" "$work/results.json"
node "$q/cpu.cjs" "$work" "$work/cpu-results.json"
python -B "$q/candidate.py" "$source" "$work/fix" >"$work/fix.json"
python -B "$q/candidate.py" "$source" "$work/fix-plain" --untraced >"$work/fix-plain.json"
A=$(find "$source/releases" -name globe.js|head -n1);B=$(find "$work/fix/releases" -name globe.js|head -n1)
node "$q/unit.mjs" "$(dirname "$A")" "$(dirname "$B")" >"$work/unit.json"
Q240_MODES=fix node "$q/trace.cjs" "$work" "$work/fix-results.json"
Q240_CPU_PAIR=1 node "$q/cpu.cjs" "$work" "$work/cpu-pair-results.json"
node "$q/layers.cjs" "$work" "$work/layers.json"
python -B "$q/reduce.py" "$work" "$q"
python -B "$q/cpu-reduce.py" "$work" "$q"
python -B "$q/cpu-reduce.py" "$work" "$q" cpu-pair-results.json cpu-pair.json.gz
python -B "$q/stage-proof.py" "$work" "$source"
cp "$work/unit.json" "$q/unit.json"
cp "$work/layers.json" "$q/layers.json"
python -B "$q/verify.py"
python -B "$q/verify.py" "$work" "$source"
