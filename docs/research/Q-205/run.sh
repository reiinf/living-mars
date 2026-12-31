#!/usr/bin/env bash
# Exact offline runnable research fixture. Never deploys, no source modification.
set -euo pipefail
runtime=$(realpath "${1:?pass locked runtime dir}")
work=${2:?pass new scratch directory outside project}
test ! -e "$work"
mkdir "$work";work=$(realpath "$work")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-205
head=4cbe03f6f7f4189c2aa73cc4ea67a4f3d9798448
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
cp -a docs/research/Q-196/chrome-fixture "$work/cache"
node docs/research/Q-196/producer.mjs "$work/cache" 2027-01-01T07:00:00.000Z >"$work/warm-stats.json"
node docs/research/Q-196/producer.mjs stage "$work/cache" "$work/warm"
node docs/research/Q-204/produce.mjs "$work/warm" "$work/warm-rollups" "$work/warm-oracle.json"
for mode in rollups plain;do
 args=();newargs=()
 if [[ "$mode" == rollups ]];then args=(--rollups docs/research/Q-204/fixture);newargs=(--rollups "$work/warm-rollups");fi
 python "$q/build.py" docs/research/Q-196/chrome-fixture "$work/$mode" --bootstrap --head "$head" "${args[@]}"
 expected=$(sha256sum "$work/$mode/active.json"|cut -d' ' -f1)
 python "$q/build.py" "$work/warm" "$work/$mode" --expected "$expected" --head "$head" "${newargs[@]}"
 node "$q/browser-test.cjs" "$work/$mode" "$work/browser-$mode.json"
done
python "$q/guard-test.py" "$work/warm" "$work/warm-rollups" "$work/guards.json"
python "$q/verify.py" --stage "$work/rollups"
