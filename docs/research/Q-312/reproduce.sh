#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python -B experiment.py
python -B verify.py
python -B summarize.py
python -B followthrough.py
python -B verify_follow.py
python -B pack_manifest.py
python -B check_package.py
