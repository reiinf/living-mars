#!/usr/bin/env bash
# Execute only in a local disposable build or verify-only Actions job.
set -euo pipefail
R=$(realpath "$1"); E=$(realpath "$2"); EXPECT=$3; A=$(realpath -m "$4"); SITE=$(realpath -m "$5"); ES=$(realpath "$6"); PREVIEW=$(realpath "$7")
P="$R/docs/research"
test "$(git -C "$R" rev-parse HEAD)" = "${Q318_SOURCE_COMMIT:-c3888bd6f06ceee62a2d12841b4d6a76094f13f8}"
test "$(sha256sum "$E/receipt.json" | cut -d' ' -f1)" = "$EXPECT"
python - "$E" <<'PY'
import sys,pathlib,json,hashlib
p=pathlib.Path(sys.argv[1]);r=json.loads((p/'receipt.json').read_text())
assert r['schema'] in ('q318-cold-producer-receipt-v1','q325-producer-receipt-v1') and r['status']=='PASS'
d=(p/'presentation/manifest.json').read_bytes();assert hashlib.sha256(d).hexdigest()==r['presentation']['manifestSha256']
assert r['presentation']['currentUtcMs']==r['plan']['now']
assert hashlib.sha256((p/'raw/proof.json').read_bytes()).hexdigest()==r['raw']['proofSha256']
PY
mkdir "$A"; mkdir -p "$SITE/docs/research/Q-295/pool"
if [[ "${Q325_MODE:-legacy}" == warm ]]; then
  node "$P/Q-204/produce.mjs" "$E/presentation" "$A/roll" "$A/roll-proof.json" "$E/raw" > "$A/roll.log"
else
  node "$P/Q-204/produce.mjs" "$E/presentation" "$A/roll" "$A/roll-proof.json" > "$A/roll.log"
fi
node "$P/Q-274/rollover.mjs" "$R" "$E/presentation" "$A/roll" "$P/Q-269" "$A/lean" "$(git -C "$R" rev-parse HEAD)" > "$A/lean.log"
node "$P/Q-269/provenance/series.mjs" "$A/lean" "$A/series" > "$A/series.log"
node "$P/Q-281/pack-progressive.mjs" "$A/series" "$A/q281" > "$A/q281.log"
node -e 'const fs=require("fs"),z=require("zlib"),t=JSON.parse(fs.readFileSync(process.argv[1]));fs.writeFileSync(process.argv[2],z.gzipSync(JSON.stringify({transports:{progressive:t}})))' "$A/q281/transport-proof.json" "$A/q281-proof.gz"
node "$P/Q-286/repack.mjs" "$A/q281" "$A/q281-proof.gz" "$A/q286" > "$A/q286.log"
node "$P/Q-295/normalize.mjs" "$A/q286" "$A/q286/transport-proof.json" "$SITE/docs/research/Q-295/pool" "$A/release" > "$A/normalize.log"
node "$P/Q-295/prepare-edition.mjs" "$R" "$A/release" "$SITE" "$ES" > "$A/edition.log"
node "$P/Q-308/prepare-release.mjs" "$SITE" "$A/release/pointer.json" "$A/release/prime-pointer.json" "$ES" > "$A/prime.log"
node "$P/Q-308/prepare.mjs" "$R" "$SITE" "$A/release" "$ES" > "$A/shell.log"
node "$P/Q-318/firstpaint.mjs" "$R" "$SITE/docs/research/Q-308/view/index.html" "$PREVIEW" "$A/firstpaint.html" > "$A/firstpaint.log"
mv "$A/firstpaint.html" "$SITE/docs/research/Q-308/view/index.html"
python - "$E" "$A" "$EXPECT" <<'PY'
import sys,pathlib,json,hashlib
E,A=map(pathlib.Path,sys.argv[1:3]);s=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
r=json.loads((E/'receipt.json').read_text());q=json.loads((A/'lean/rollover-proof.json').read_text());assert q['snapshots']==r['presentation']['manifestSha256']
p=json.loads((A/'release/prime-pointer.json').read_text())
e={'producerReceiptSHA':sys.argv[3],'presentationSHA':q['snapshots'],'rawProofSHA':r['raw']['proofSha256'],'rollupSHA':q['rollups'],'projectedRows':q['rows'],'pointerSHA':s(A/'release/prime-pointer.json'),'release':p['release'],'generatedUtc':p['generatedUtc']}
(A/'chain.json').write_text(json.dumps(e,indent=2))
print(json.dumps(e))
PY
