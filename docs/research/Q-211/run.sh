#!/usr/bin/env bash
# Isolated experiment. No deployment.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?new workdir outside repo}
test ! -e "$work"; mkdir "$work";work=$(realpath "$work")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-211
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
head=4cbe03f6f7f4189c2aa73cc4ea67a4f3d9798448
cp -a docs/research/Q-196/chrome-fixture "$work/cache"
node docs/research/Q-196/producer.mjs "$work/cache" 2027-01-01T07:00:00.000Z >"$work/warm-stats.json"
node docs/research/Q-196/producer.mjs stage "$work/cache" "$work/warm"
node docs/research/Q-204/produce.mjs "$work/warm" "$work/warm-rollups" "$work/warm-oracle.json" >"$work/rollup-stats.json"
python docs/research/Q-205/build.py docs/research/Q-196/chrome-fixture "$work/base" --bootstrap --head "$head" --rollups docs/research/Q-204/fixture
expected=$(sha256sum "$work/base/active.json"|cut -d' ' -f1)
python docs/research/Q-205/build.py "$work/warm" "$work/base" --expected "$expected" --head "$head" --rollups "$work/warm-rollups"
python "$q/state-patch.py" "$work/base" "$work/fixed"
node "$q/browser-test.cjs" "$work/base" "$work/baseline.json" baseline
node "$q/browser-test.cjs" "$work/fixed" "$work/fixed.json" fixed
node "$q/guards.cjs" "$work/fixed" "$work/guards.json"
node "$q/stress.cjs" "$work/fixed" "$work/stress.json"
