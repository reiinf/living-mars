#!/usr/bin/env bash
# Research-only. Requires exact Q210 public base; builds in fresh scratch, never deploys.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?fresh workdir outside repo};base=$(realpath "${3:?exact Q210 pinned base}")
test ! -e "$work"; mkdir "$work";work=$(realpath "$work")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-222
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
python -B docs/research/Q-210/source-tree.py --base "$base"
prior=-
for entry in 'cold 2026-12-31T09:36:34.000Z' 'warm 2027-01-01T09:36:34.000Z' 'day3 2027-01-02T09:36:34.000Z' 'day4 2027-01-03T09:36:34.000Z'; do
 read -r n date <<<"$entry"
 node docs/research/Q-210/produce.mjs "$work/$n" "$date" "$prior" docs/research/Q-210/public-checkpoint >"$work/$n.log"
 prior="$work/$n/snapshots"
done
python -B "$q/integrate.py" first "$work" "$base" >"$work/assembly-first.log"
python -B "$q/integrate.py" later "$work" >"$work/assembly-later.log"
for mode in baseline adaptive; do node docs/research/Q-217/legacy-smoke.mjs "$work/$mode" >"$work/$mode-legacy-smoke.json";done
node "$q/browser.cjs" "$work" "$work/browser-final.json"
node "$q/settle-guard.cjs" "$work" "$work/settle-guard.json"
python -B "$q/append-proof.py" "$work" "$work/append-verification.json"
python -B "$q/archive-evidence.py" "$work" "$work"
python -B - "$work" <<'PY'
import sys,gzip,pathlib
p=pathlib.Path(sys.argv[1]);(p/'browser-verification.json.gz').write_bytes(gzip.compress((p/'browser-final.json').read_bytes(),mtime=0))
PY
