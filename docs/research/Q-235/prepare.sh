#!/usr/bin/env bash
# Inactive workflow build: read only; no publish, no browser physics in preview.
set -euo pipefail
q=docs/research/Q-229
q235=docs/research/Q-235
op=${OPERATION:?}; work=${RUNNER_TEMP:?}/lm09
test ! -e "$work"; mkdir -p "$work/control"
test "$(git rev-parse HEAD)" = "$GITHUB_SHA"
python -B "$q/remote.py" state "$work/control/state.json"
# State marker files must be packed canonical bytes, not a lossy external rendering.
python - "$q" "$work" "$op" "${BOOTSTRAP:-false}" <<'PY'
import sys,json
from pathlib import Path
sys.path.insert(0,sys.argv[1]);import archive as A
w=Path(sys.argv[2]);op=sys.argv[3];s=json.loads((w/'control/state.json').read_bytes());d=s['ledger'];p=d['current'] if d else None
if p:(w/'prior-marker.json').write_bytes(A.pack(p))
if op in ('advance','verify'):
 A.req((p is None)==(sys.argv[4]=='true'),'explicit first bootstrap or existing confirmed state')
elif op=='repair':
 A.req(p is not None,'repair confirmed only');(w/'control/marker.json').write_bytes(A.pack(p))
elif op=='rollback':
 A.req(d and d['previous'],'rollback previous confirmed only');(w/'control/marker.json').write_bytes(A.pack(d['previous']))
else:raise ValueError(op)
PY
# Every recovery is self-contained with an exact immutable asset and pinned Git source.
restore_archive() {
  local marker=$1 archive=$2 out=$3 base=$4
  local h t
  h=$(python -c 'import json,sys; print(json.load(open(sys.argv[1]))["sourceCommit"])' "$marker")
  t=$(python -c 'import json,sys; print("lm09-archive-"+json.load(open(sys.argv[1]))["archiveSha256"])' "$marker")
  python -B "$q/remote.py" download "$marker" "$archive"
  bash "$q235/fetch-source.sh" "$h" "$t"
  python -B "$q/archive.py" gitbase . "$h" "$base"
  python -B "$q/archive.py" restore "$archive" "$marker" "$base" "$out"
}
if [[ "$op" == rollback || "$op" == repair ]]; then
 restore_archive "$work/control/marker.json" "$work/control/lm09-archive.zip" "$work/site" "$work/restored-base"
else
 prior=-; priorArgs=(); expected=absent
 if [[ -f "$work/prior-marker.json" ]]; then
  restore_archive "$work/prior-marker.json" "$work/prior.zip" "$work/prior-site" "$work/prior-base"
  python -B docs/research/Q-210/release.py materialize "$work/prior-site/preview/lm09-full" "$work/prior-snapshots"
  prior="$work/prior-snapshots";priorArgs=(--prior "$work/prior-site/preview/lm09-full")
  expected=$(sha256sum "$work/prior-marker.json"|cut -d' ' -f1)
 fi
 # Exact current Git source and freshly generated existing legacy Q21 checkpoint.
 node .github/checkpoints/site.mjs . "$work/base"
 env -u MARS_CHECKPOINT_CHROMIUM npm test
 node --test .github/checkpoints/publication.test.mjs
 now=$(date -u +%Y-%m-%dT%H:%M:%S.000Z)
 # Fresh Q21 seed from the same runner, checked against prior tip; no public CDN dependency.
 node docs/research/Q-210/produce.mjs "$work/computed" "$now" "$prior" "$work/base/data/checkpoints"
 python -B "$q235/build.py" "$work/base" "$work/computed/snapshots" "$work/computed/rollups" "$work/site" --head "$GITHUB_SHA" --git-required "${priorArgs[@]}"
 python -B "$q/archive.py" seal "$work/site" "$GITHUB_SHA" "$expected" "$work/control/lm09-archive.zip" "$work/control/marker.json"
 # No need to compute twice; compare reconstructed site's full inventory against sealed stage.
fi
node "$q/exhaustion.cjs" "$work/site" "$work/browser.json"
node "$q235/playback.cjs" "$work/site" "$work/playback.json"
actualop=$op; [[ "$op" != verify ]] || actualop=advance
python -B "$q/remote.py" guard "$work/control/state.json" "$work/control/marker.json" "$actualop" "$GITHUB_SHA"
# A separately pinned checkout in deploy verifies these exact control files.
echo "control_sha=$(sha256sum "$work/control/marker.json"|cut -d' ' -f1)" >> "$GITHUB_OUTPUT"
echo "state_sha=$(sha256sum "$work/control/state.json"|cut -d' ' -f1)" >> "$GITHUB_OUTPUT"
