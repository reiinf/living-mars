#!/usr/bin/env bash
# Q258 exact real Q252 study: use actual Q252 artifacts, never live site.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?fresh scratch dir};test ! -e "$work";mkdir "$work";work=$(realpath "$work")
srcTrace=$(realpath "${3:?actual Q252 traced benchmark candidate}")
srcPlain=$(realpath "${4:?actual Q252 separately tested safe-plain}")
srcGen4=$(realpath "${5:?actual Q252 gen4 plain}")
baseQ240=$(realpath "${6:?actual Q240 fix-plain input for independent unit}")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-258
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
python -B docs/research/Q-252/safety.py "$srcTrace" "$work/control" >"$work/control.json"
python -B docs/research/Q-252/safety.py "$srcGen4" "$work/safe-gen4" >"$work/safe-gen4.json"
ln -s "$srcPlain" "$work/oracle"
python -B "$q/patch.py" "$work/control" "$work/broad-candidate" >"$work/broad.json"
python -B "$q/patch.py" "$srcPlain" "$work/broad-plain" >"$work/broad-plain.json"
python -B "$q/patch.py" "$work/safe-gen4" "$work/broad-gen4" >"$work/broad-gen4.json"
for pair in 'broad-candidate candidate' 'broad-plain worker-plain' 'broad-gen4 gen4';do read -r a b <<<"$pair";python -B "$q/gate.py" "$work/$a" "$work/$b" >"$work/$b.json";done
ln -s "$work/worker-plain" "$work/safe-plain"
A=$(find "$baseQ240/releases" -name globe.js|head -n1);B=$(find "$work/candidate/releases" -name globe.js|head -n1)
node "$q/unit.mjs" "$(dirname "$A")" "$(dirname "$B")" >"$work/unit.json"
# Optional reproduction of broad rejected 390 branch, then final targeted.
if [[ ${Q258_REDO_BROAD:-0} == 1 ]];then
 mkdir "$work/broad-evidence";ln -s "$work/control" "$work/broad-evidence/control";ln -s "$work/broad-candidate" "$work/broad-evidence/candidate"
 Q258_WIDTHS=390 Q240_MODES=control,candidate node "$q/trace.cjs" "$work/broad-evidence" "$work/broad-evidence/results.json"
 python -B "$q/broad-reduce.py" "$work/broad-evidence" "$q"
fi
Q240_MODES=control,candidate node "$q/trace.cjs" "$work" "$work/results.json"
mkdir "$work/tier";for n in control candidate oracle;do ln -s "$work/$n" "$work/tier/$n";done
Q258_TIER_TEST=1 Q258_WIDTHS=1440 Q240_MODES=control,candidate node "$q/trace.cjs" "$work/tier" "$work/tier/results.json"
python -B "$q/tier-reduce.py" "$work/tier" "$q"
node "$q/guards.cjs" "$work" "$work/guards.json"
python -B "$q/reduce.py" "$work" "$q"
python -B "$q/stage-proof.py" "$work" "$srcTrace" "$srcPlain" "$srcGen4"
cp "$work/unit.json" "$q/unit.json";cp "$work/guards.json" "$q/guards.json"
python -B "$q/verify.py"
python -B "$q/verify.py" "$work" "$srcTrace" "$srcPlain" "$srcGen4"
