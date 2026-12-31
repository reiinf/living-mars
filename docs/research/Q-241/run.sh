#!/usr/bin/env bash
# No network or deploy; actual Q234 immutable stages and actual Q21 daily checkpoint outputs.
set -euo pipefail
work=${1:?new external work dir};stages=$(realpath "${2:?actual Q234 stages gen1,candidate,gen3..gen8}");cp=$(realpath "${3:?actual Q21 daily cp1..cp8}")
test ! -e "$work";mkdir -p "$work";work=$(realpath "$work")
q=$(realpath "$(dirname "$0")");source=$(realpath "${4:?pinned Git source checkout}")
python -B "$q/harness.py" "$work/run" "$stages" "$cp" --source-root "$source"
python -B "$q/supplement.py" "$work/run" "$work/supplement-evidence.json"
python -B "$q/selective.py" "$work/run" "$work/selective" "$work/selective-evidence.json"
python -B "$q/verify.py" "$work/run" "$work/selective"
