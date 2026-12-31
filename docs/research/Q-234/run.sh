#!/usr/bin/env bash
# Requires actual already validated Q228 stages (candidate with cold/warm, gen4 with day2/3/4).
# No live writes, no site changes. See Q228 run.sh/Q235 for actual locked producer recipe.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?fresh scratch dir}; test ! -e "$work"; mkdir "$work";work=$(realpath "$work")
source=$(realpath "${3:?actual Q228 stage directory}")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-234
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
python -B "$q/patch.py" "$source/candidate" "$work/baseline" --baseline >"$work/baseline.json"
python -B "$q/patch.py" "$source/candidate" "$work/candidate" >"$work/candidate.json"
python -B "$q/patch.py" "$source/gen4" "$work/gen4" >"$work/gen4.json"
A=$(find "$work/baseline/releases" -name globe.js|head -n1);B=$(find "$work/candidate/releases" -name globe.js|head -n1)
node "$q/unit.mjs" "$(dirname "$A")" "$(dirname "$B")" >"$work/unit.json"
node "$q/motion.cjs" "$work" "$work/motion.json"
node "$q/resources.cjs" "$work" "$work/resources.json"
node "$q/settle-guard.cjs" "$work" "$work/settle-guard.json"
node "$q/grace.cjs" "$work" "$work/grace.json"
python -B "$q/archive.py" "$work" "$source"
python -B "$q/verify.py" "$work" "$source"
