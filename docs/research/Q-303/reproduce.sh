#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
# Run in a fresh Q-303 folder with code files only, exact pinned neighboring
# source folders. Existing running checkpoint resumes from its exact sol.
python -B manifest_build.py
python -B controls.py
python -B continue.py 12
python -B compact.py
python -B observations.py
python -B audit.py
python -B settling.py
python -B pathway_audit.py
python -B retention.py
python -B provenance.py
python -B branch.py
python -B events.py
python -B trend.py
python -B exchange_sign.py
python -B pressure_dip.py
python -B dip_sensitivity.py
python -B manifest_build.py
python -B verify_archive.py
