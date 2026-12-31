#!/usr/bin/env bash
# Exact actual Q210 producer, preview-only. Optional existing producer directory.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?fresh scratch dir}; test ! -e "$work"; mkdir "$work";work=$(realpath "$work")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-228
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
if [ "$#" -ge 3 ]; then producer=$(realpath "$3"); else
 producer="$work/producer";mkdir "$producer";prior=-
 for entry in 'cold 2026-12-31T09:36:34.000Z' 'warm 2027-01-01T09:36:34.000Z' 'day3 2027-01-02T09:36:34.000Z' 'day4 2027-01-03T09:36:34.000Z' 'day5 2027-01-04T09:36:34.000Z' 'day6 2027-01-05T09:36:34.000Z' 'day7 2027-01-06T09:36:34.000Z' 'day8 2027-01-07T09:36:34.000Z'; do
 read -r n date <<<"$entry"
 node docs/research/Q-210/produce.mjs "$producer/$n" "$date" "$prior" docs/research/Q-210/public-checkpoint >"$producer/$n.log"
 prior="$producer/$n/snapshots"
 done
fi
python -B "$q/assemble.py" "$work" "$producer"
staged=$(find "$work/candidate/releases" -path '*/src/detail-lod.js'|head -n1)
node docs/research/Q-223/unit.mjs "$staged" >"$work/unit-verification.json"
node "$q/resources.cjs" "$work" "$work/resources.json"
node "$q/motion.cjs" "$work" "$work/motion.json"
node "$q/settle-guard.cjs" "$work" "$work/settle-guard.json"
python -B "$q/archive.py" "$work"
python -B "$q/verify.py" "$work"
