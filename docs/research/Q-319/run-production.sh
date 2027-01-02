#!/usr/bin/env bash
# Q319 production-shaped local candidate: Q318 exact recipe plus stable first-paint slot. No upload.
set -euo pipefail
R=$(realpath "$1"); W=$(realpath -m "$2"); PREVIEW=$(realpath "$3"); ES=$(realpath "$4")
PW=$(realpath "$5"); CHROME=$(realpath "$6")
test ! -e "$W"; mkdir "$W"; export NODE_PATH="$(dirname "$PW")" MARS_CHECKPOINT_CHROMIUM="$CHROME" BROWSER_EXECUTABLE="$CHROME"
P="$R/docs/research/Q-318"
case "${Q325_MODE:-legacy}" in
  legacy) node "$P/cold-producer.mjs" "$R" "$W/producer" ;;
  seed|warm) node "$P/q325-warm-producer.mjs" "$R" "$W/producer" ;;
  *) exit 1 ;;
esac | tee "$W/cold.log"
# The Actions read token is never passed to rendering or packaging processes.
unset GH_TOKEN
PR=$(sha256sum "$W/producer/receipt.json" | cut -d' ' -f1)
bash "$P/build-runtime.sh" "$R" "$W/producer" "$PR" "$W/build" "$W/runtime-site" "$ES" "$PREVIEW" | tee "$W/runtime.log"
S="$W/runtime-site/docs/research/Q-308/view"
node "$R/docs/research/Q-319/stable-slot.mjs" "$S/index.html" "$S/style.css" "$W/stable-slot.html" > "$W/stable-slot-proof.json"
mv "$W/stable-slot.html" "$S/index.html"
UTC=$(node -p "require('$W/producer/receipt.json').presentation.currentUtcMs")
node "$P/capture-static.cjs" "$W/runtime-site" "$R" "$W/build" "$CHROME" "$UTC"
node "$P/integrate-bootstrap.mjs" "$W/runtime-site" "$W/build" "$W/producer"
node "$R/docs/research/Q-321/prepare-early-globe.mjs" "$R" "$W/runtime-site" "$W/build" "$ES" > "$W/early-globe-proof.json"
node "$R/docs/research/Q-322/prepare-shell.mjs" "$R" "$W/runtime-site" "$W/build" "$ES" > "$W/normal-shell-proof.json"
node "$R/docs/research/Q-323/prepare-first-frame.mjs" "$R" "$W/runtime-site" "$W/build" "$ES" "$PW" "$CHROME" > "$W/first-frame-proof.json"
python -B "$P/audit-graph.py" "$W/runtime-site" "$W/build" "$ES" "$W/graph-audit"
node "$P/direct-root.mjs" "$W/runtime-site/docs/research/Q-308/view/index.html" "$W/direct-root.html" > "$W/direct-root-proof.json"
node "$R/docs/research/Q-319/verify-status.cjs" "$W/direct-root.html" "$PW" "$CHROME" > "$W/status-filter-proof.json"
CHAIN=$(sha256sum "$W/build/chain.json" | cut -d' ' -f1)
python -B "$P/stage-preview.py" "$R" "$W/producer" "$PR" "$W/build" "$CHAIN" "$W/runtime-site" "$W/stage" --direct-root "$W/direct-root.html" --direct-root-proof "$W/direct-root-proof.json" --playwright "$PW" --chrome "$CHROME"

SITE=$(node -p "require('$W/stage/stage-receipt.json').previewSite")
node "$R/docs/research/Q-322/verify-lag.cjs" "$SITE" "$W/build/release/rows.json.gz" "$PW" "$CHROME" > "$W/lag-proof.json"
node "$R/docs/research/Q-323/verify-first-frame.cjs" "$SITE" "$PW" "$CHROME" > "$W/first-frame-browser.json"
