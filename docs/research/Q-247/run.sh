#!/usr/bin/env bash
# Exact offline route audit. No live Pages, Git write or network required.
set -euo pipefail
root=$(realpath "${1:?actual pinned Git checkout}");runtime=$(realpath "${2:?locked runtime}");work=${3:?fresh external work dir}
test ! -e "$work";mkdir -p "$work";work=$(realpath "$work")
q=$(realpath "$(dirname "$0")");head=$(git -C "$root" rev-parse HEAD);test "$head" = 5279c474136ac9c83d8a57ffd8d2e63f78895c89
export NODE_PATH="$runtime/node_modules" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
python -B "$root/docs/research/Q-229/archive.py" gitbase "$root" "$head" "$work/base"
if [[ "$#" -ge 5 ]]; then stage=$(realpath "$4");cp=$(realpath "$5")
else
 mkdir "$work/producer";prior=-
 for entry in 'cold 2026-12-31T09:36:34.000Z' 'warm 2027-01-01T09:36:34.000Z'; do
  read -r n date <<<"$entry"
  node "$root/docs/research/Q-210/produce.mjs" "$work/producer/$n" "$date" "$prior" "$root/docs/research/Q-210/public-checkpoint"
  prior="$work/producer/$n/snapshots"
 done
 python -B "$q/produce-stage.py" "$root" "$work/producer" "$work/stages" --head "$head"
 python -B "$root/docs/research/Q-240/candidate.py" "$work/stages/q234" "$work/stages/fix-plain" --untraced
 stage="$work/stages/fix-plain";cp="$work/cp2";cp -r "$root/docs/research/Q-210/public-checkpoint" "$work/cpcache"
 node "$root/scripts/produce-checkpoints.mjs" build "$root" "$work/cpcache" 2027-01-01T09:36:34.000Z
 node "$root/scripts/produce-checkpoints.mjs" stage "$root" "$work/cpcache" "$cp"
fi
python -B "$q/harness.py" "$root" "$work/base" "$stage" "$cp" "$work/run" --head "$head"
node "$q/browser.cjs" "$work/run" "$work/browser-evidence.json"
python -B "$q/map-conscious.py" "$root" "$work/run" "$work/map-evidence.json.gz" --head "$head"
node "$q/migration-browser.cjs" "$work/run" "$work/migration-browser.json"
python -B "$q/verify.py" "$work/run" "$root"
