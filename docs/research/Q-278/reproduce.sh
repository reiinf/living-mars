#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python -B manifest_build.py
python -B controls.py
python -B continue.py 22
python -B compact.py
python -B observations.py
python -B audit.py
python -B settling.py
python -B caps.py
python -B pressure.py
python -B north.py
python -B pathway_audit.py
python -B retention.py
python -B provenance.py
python -B margin.py
python -B pressure_cause.py
python -B transition.py
python -B branch.py
python -B band_events.py
python -B turnover.py
python -B summarize.py

python -B extinction.py
python -B manifest_build.py
python -B verify.py
