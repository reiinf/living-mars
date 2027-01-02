#!/usr/bin/env bash
# local only. Builds a new candidate and prints its verified path; no upload.
set -euo pipefail
R=$(realpath "$1"); W=$(realpath -m "$2"); PREVIEW=$(realpath "$3"); ES=$(realpath "$4")
PW=$(realpath "$5"); CHROME=$(realpath "$6")
test ! -e "$W"; mkdir "$W"; export NODE_PATH="$(dirname "$PW")" MARS_CHECKPOINT_CHROMIUM="$CHROME" BROWSER_EXECUTABLE="$CHROME"
P="$R/docs/research/Q-318"
node "$P/cold-producer.mjs" "$R" "$W/producer" | tee "$W/cold.log"
PR=$(sha256sum "$W/producer/receipt.json" | cut -d' ' -f1)
bash "$P/build-runtime.sh" "$R" "$W/producer" "$PR" "$W/build" "$W/runtime-site" "$ES" "$PREVIEW" | tee "$W/runtime.log"
UTC=$(node -p "require('$W/producer/receipt.json').presentation.currentUtcMs")
node "$P/capture-static.cjs" "$W/runtime-site" "$R" "$W/build" "$CHROME" "$UTC"
node "$P/integrate-bootstrap.mjs" "$W/runtime-site" "$W/build" "$W/producer"
python -B "$P/audit-graph.py" "$W/runtime-site" "$W/build" "$ES" "$W/graph-audit"
node "$P/direct-root.mjs" "$W/runtime-site/docs/research/Q-308/view/index.html" "$W/direct-root.html" > "$W/direct-root-proof.json"
CHAIN=$(sha256sum "$W/build/chain.json" | cut -d' ' -f1)
python -B "$P/stage-preview.py" "$R" "$W/producer" "$PR" "$W/build" "$CHAIN" "$W/runtime-site" "$W/stage" --direct-root "$W/direct-root.html" --direct-root-proof "$W/direct-root-proof.json" --playwright "$PW" --chrome "$CHROME"
