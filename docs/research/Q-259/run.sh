#!/usr/bin/env bash
# Isolated reproducible server producer and static demo; no live deployment.
set -euo pipefail
root=$(realpath "${1:?exact public ce3e89b source checkout}")
runtime=$(realpath "${2:?locked Q252 runtime}")
work=${3:?fresh scratch dir};test ! -e "$work";mkdir -p "$work";work=$(realpath "$work")
prior=$(realpath "${4:?Q253 real cold producer snapshots}")
prior_stage=$(realpath "${5:?Q253 actual cold Q246 stage}")
q21=$(realpath "${6:?Q253 actual cold Q21 root checkpoint package}")
q=$(realpath "$(dirname "$0")");head=$(git -C "$root" rev-parse HEAD);test "$head" = ce3e89b6283cf180a3acc46c8a0f5cb7e79e5af5
export MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" NODE_PATH="$runtime/node_modules" PYTHONDONTWRITEBYTECODE=1
cd "$root"
node docs/research/Q-210/produce.mjs "$work/producer" 2026-12-31T15:40:00.000Z "$prior" docs/research/Q-210/public-checkpoint >"$work/producer.log"
mkdir "$work/raw"
python -B - "$root" "$work" <<'PY'
import sys,importlib.util
from pathlib import Path as P
root,w=map(P,sys.argv[1:]);s=importlib.util.spec_from_file_location('q234',root/'docs/research/Q-234/patch.py');q=importlib.util.module_from_spec(s);s.loader.exec_module(q)
q.q210.create_release(root,w/'producer/snapshots',w/'producer/rollups',w/'raw','ce3e89b6283cf180a3acc46c8a0f5cb7e79e5af5',None,True,True)
q.q228.convert(w/'raw',w/'q228',True);q.convert(w/'q228',w/'q234',True)
PY
python -B docs/research/Q-240/candidate.py "$work/q234" "$work/q240" --untraced >"$work/q240.json"
python -B docs/research/Q-252/patch.py "$work/q240" "$work/q252" --mode plain >"$work/q252.json"
# Published safety.py assumes two editions. Adjust only scratch head serialization
# (the actual Q252 renderer patch and original published safety hash are unchanged).
python -B - "$root" "$work" <<'PY'
from pathlib import Path as P
import sys
root,w=map(P,sys.argv[1:]);p=root/'docs/research/Q-252/safety.py';s=p.read_text();a="'previous':a[1],";assert s.count(a)==1;(w/'safe-single.py').write_text(s.replace(a,"'previous':a[1] if len(a)>1 else None,"))
PY
PYTHONPATH="$root/docs/research/Q-252" python -B "$work/safe-single.py" "$work/q252" "$work/safe" >"$work/safe.json"
python -B "$q/project.py" "$work/safe" "$root" "$work/demo" >"$work/demo-proof.json"
python -B docs/research/Q-229/archive.py gitbase "$root" "$head" "$work/site"
cp -r "$q21" "$work/site/data/checkpoints"
mkdir -p "$work/site/docs/research/Q-259";cp -r "$work/demo" "$work/site/docs/research/Q-259/demo"
python -B "$q/proof.py" "$root" "$work/demo" "$work/safe" "$prior_stage" "$work/producer/proof.json" "$work/site" "$work/evidence.json.gz"
node "$q/browser.cjs" "$work/site" "$work/browser.json.gz" "$work/safe"
python -B "$q/verify.py" --root "$root" --demo "$work/demo" --evidence "$work/evidence.json.gz" --browser "$work/browser.json.gz" --site "$work/site" --canonical "$work/safe"
