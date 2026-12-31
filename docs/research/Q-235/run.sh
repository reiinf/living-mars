#!/usr/bin/env bash
# No network or deployment. Reproduce from exact two actual Git checkouts and Q228 producer/stages.
set -euo pipefail
new=$(realpath "${1:?c81234c source checkout}");old=$(realpath "${2:?bbe900b source checkout}");runtime=$(realpath "${3:?locked runtime}");work=${4:?fresh scratch dir};producer=$(realpath "${5:?eight Q210 producer windows}");stages=$(realpath "${6:?Q228 artifact stages}")
test ! -e "$work";mkdir -p "$work";work=$(realpath "$work")
test "$(git -C "$new" rev-parse HEAD)" = c81234c296ab32ebd7cf55e59cddad7ee0efe661
test "$(git -C "$old" rev-parse HEAD)" = bbe900b878466704ef78cd122006e8214a5573f0
q=$(realpath "$(dirname "$0")")
export NODE_PATH="$runtime/node_modules" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
mkdir "$work/cp";cp -r "$new/docs/research/Q-210/public-checkpoint" "$work/cp/cache"
for n in 1 2 3 4 8; do
 if [[ "$n" = 1 ]]; then date=2026-12-31;else date=$(printf '2027-01-%02d' $((n-1)));fi
 node "$new/scripts/produce-checkpoints.mjs" build "$new" "$work/cp/cache" "${date}T09:36:34.000Z"
 node "$new/scripts/produce-checkpoints.mjs" stage "$new" "$work/cp/cache" "$work/cp/cp$n"
done
python -B "$q/hosted.py" "$work/run" "$old" "$producer" "$stages" "$work/cp" "$runtime" --source-root "$new"
python -B "$q/source-fetch-test.py" "$new" "$work/fetch" "$work/source-fetch-evidence.json" bbe900b878466704ef78cd122006e8214a5573f0 c81234c296ab32ebd7cf55e59cddad7ee0efe661
node "$q/playback.cjs" "$work/run/restored2" "$work/playback.json" "$work/run/restored8"
node "$q/../Q-229/exhaustion.cjs" "$work/run/restored2" "$work/exhaustion.json"
python -B "$q/verify.py" "$work/run" "$stages"
