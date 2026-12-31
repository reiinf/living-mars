#!/usr/bin/env bash
# Exact offline producer from stored public seed, no active model/workflow mutation.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}");work=${2:?fresh scratch dir};root=$(realpath "${3:?pinned current Git checkout}")
test ! -e "$work";mkdir -p "$work";work=$(realpath "$work")
q=$(realpath "$(dirname "$0")")
head=$(git -C "$root" rev-parse HEAD);test "$head" = 0b6addaff7ee6eacc0c69151ceb3926c8a12798d 
export NODE_PATH="$runtime/node_modules" MARS_CHECKPOINT_CHROMIUM="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
mkdir "$work/producer" "$work/stages" "$work/q228" "$work/cp"
cp -r "$root/docs/research/Q-210/public-checkpoint" "$work/cp/cache"
prior=-
for n in $(seq 1 8); do
 case "$n" in 1) name=cold;date=2026-12-31;; 2) name=warm;date=2027-01-01;; *) name=day$n;date=$(printf '2027-01-%02d' $((n-1)));;esac
 node "$root/docs/research/Q-210/produce.mjs" "$work/producer/$name" "${date}T09:36:34.000Z" "$prior" "$root/docs/research/Q-210/public-checkpoint"
 prior="$work/producer/$name/snapshots"
 python -B "$q/produce-series.py" "$root" "$work/producer" "$work/q228" "$work/stages" "$n" "$head"
 node "$root/scripts/produce-checkpoints.mjs" build "$root" "$work/cp/cache" "${date}T09:36:34.000Z"
 node "$root/scripts/produce-checkpoints.mjs" stage "$root" "$work/cp/cache" "$work/cp/cp$n"
done
