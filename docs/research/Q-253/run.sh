#!/usr/bin/env bash
# Full actual local run; no live deployment or source/model mutation.
set -euo pipefail
root=$(realpath "${1:?exact public Git checkout}")
runtime=$(realpath "${2:?locked Q246 runtime}")
work=${3:?fresh scratch dir};test ! -e "$work";mkdir -p "$work";work=$(realpath "$work")
q=$(realpath "$(dirname "$0")");head=$(git -C "$root" rev-parse HEAD);test "$head" = d4bac031da93b8a634d683678370a0eb8434a6aa
export MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" NODE_PATH="$runtime/node_modules" PYTHONDONTWRITEBYTECODE=1
cd "$root"
mkdir -p "$work"/{producer,q228,q234,stages,q246,cp}
python -B docs/research/Q-229/archive.py gitbase "$root" "$head" "$work/base"
cp -r docs/research/Q-210/public-checkpoint "$work/cpcache"
prior=-
for n in 1 2 3 4; do
 case "$n" in 1) day=cold;name=gen1;date=2026-12-31;; 2) day=warm;name=candidate;date=2027-01-01;; 3) day=day3;name=gen3;date=2027-01-02;; 4) day=day4;name=gen4;date=2027-01-03;; esac
 node docs/research/Q-210/produce.mjs "$work/producer/$day" "${date}T09:36:34.000Z" "$prior" docs/research/Q-210/public-checkpoint >"$work/producer/$day.log"
 prior="$work/producer/$day/snapshots"
 python -B docs/research/Q-241/produce-series.py "$root" "$work/producer" "$work/q228" "$work/q234" "$n" "$head"
 python -B docs/research/Q-240/candidate.py "$work/q234/$name" "$work/stages/$name" --untraced >"$work/stages/$name.json"
 qname="$name";test "$n" != 2 || qname=worker-plain
 python -B docs/research/Q-246/patch.py "$work/stages/$name" "$work/q246/$qname" --mode plain >"$work/q246/$qname.json"
 node scripts/produce-checkpoints.mjs build "$root" "$work/cpcache" "${date}T09:36:34.000Z" >"$work/cp/cp$n.log"
 node scripts/produce-checkpoints.mjs stage "$root" "$work/cpcache" "$work/cp/cp$n" >>"$work/cp/cp$n.log"
done
python -B "$q/harness.py" "$work" "$work/base" "$work/q246" "$work/cp" --head "$head"
node "$q/browser.cjs" "$work/run" "$work/browser.json.gz" "$work/q246/gen1"
# Compare newly generated evidence after review (do not overwrite repository automatically).
printf 'Generated evidence: %s/run/proof.json.gz and %s/browser.json.gz\n' "$work" "$work"
python -B "$q/verify.py" "$work/run" "$work/q246" --proof "$work/run/proof.json.gz" --browser "$work/browser.json.gz"
