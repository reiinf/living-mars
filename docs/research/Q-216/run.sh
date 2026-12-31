#!/usr/bin/env bash
# Disposable local research build; no live workflow/file edits.
set -euo pipefail
runtime=$(realpath "${1:?locked runtime}")
work=${2:?fresh workdir outside repo}
test ! -e "$work"; mkdir "$work"; work=$(realpath "$work")
cd "$(dirname "$0")/../../.."
q=docs/research/Q-216
export NODE_PATH="$runtime/node_modules" BROWSER_EXECUTABLE="$runtime/chrome-headless-shell-linux64/chrome-headless-shell" PYTHONDONTWRITEBYTECODE=1
python -B docs/research/Q-204/build.py "$work/base"
for m in exact adaptive; do cp -a "$work/base" "$work/$m"; python -B "$q/patch.py" "$work/$m" "$m"; done
python -B "$q/patch.py" "$work/base" baseline
node "$q/sampling.mjs" "$work/exact" "$work/sampling.json"
node "$q/geometry-test.mjs" "$work/geometry.json"
node "$q/browser.cjs" "$work/browser.json" "$work/base" "$work/exact" "$work/adaptive"
python -B "$q/archive.py" "$work/browser.json" "$work" # all archive files only in scratch
