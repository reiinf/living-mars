#!/usr/bin/env bash
# Research-only. Requires official locked runtime; no live writes/deploy.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?fresh workdir outside repo};test ! -e "$work";mkdir "$work";work=$(realpath "$work")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-223
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
mkdir "$work/producer"
prior=-
for entry in 'cold 2026-12-31T09:36:34.000Z' 'warm 2027-01-01T09:36:34.000Z' 'day3 2027-01-02T09:36:34.000Z' 'day4 2027-01-03T09:36:34.000Z' 'day5 2027-01-04T09:36:34.000Z' 'day6 2027-01-05T09:36:34.000Z' 'day7 2027-01-06T09:36:34.000Z' 'day8 2027-01-07T09:36:34.000Z'; do
 read -r n date <<<"$entry"
 node docs/research/Q-210/produce.mjs "$work/producer/$n" "$date" "$prior" docs/research/Q-210/public-checkpoint >"$work/producer/$n.log"
 prior="$work/producer/$n/snapshots"
done
python -B "$q/assemble.py" "$work" "$work/producer" >"$work/assembly.log"
staged=$(find "$work/candidate/releases" -path '*/src/detail-lod.js'|head -n1)
node "$q/unit.mjs" "$staged" >"$work/unit-verification.json"
node "$q/browser.cjs" "$work" "$work/browser.json"
python - "$work" <<'PY'
import gzip,pathlib,sys
p=pathlib.Path(sys.argv[1]);(p/'assembly.json.gz').write_bytes(gzip.compress((p/'assembly.json').read_bytes(),mtime=0));(p/'browser-verification.json.gz').write_bytes(gzip.compress((p/'browser.json').read_bytes(),mtime=0))
PY
