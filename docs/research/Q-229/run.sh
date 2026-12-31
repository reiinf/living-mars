#!/usr/bin/env bash
# No network or deploy. Provide exact pinned public base and Q223's actual data stages.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}");work=${2:?fresh external work dir};base=$(realpath "${3:?exact pinned public base}");stages=$(realpath "${4:?Q223 work stages}")
test ! -e "$work";mkdir -p "$work";work=$(realpath "$work")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-229
export NODE_PATH="$runtime/node_modules" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
python -B docs/research/Q-210/source-tree.py --base "$base"
mkdir "$work/cp";cp -r docs/research/Q-210/public-checkpoint "$work/cp/cache"
for n in 2 3 8; do
 date=$(printf '2027-01-%02dT09:36:34.000Z' $((n-1)))
 node scripts/produce-checkpoints.mjs build . "$work/cp/cache" "$date"
 node scripts/produce-checkpoints.mjs stage . "$work/cp/cache" "$work/cp/cp$n"
done
python -B "$q/harness.py" "$work/run" "$base" "$stages" "$work/cp" "$runtime"
node "$q/exhaustion.cjs" "$work/run/site3" "$work/browser.json"
python -B "$q/supplement.py" "$work/run" "$work/cp" "$work/supplement.json"
python -B "$q/verify.py" "$work/run" "$stages"
