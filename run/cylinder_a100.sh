#!/usr/bin/env bash
# gpuq entry point for the deterministic cylinder calculation (CPU, no CUDA).
set -euo pipefail
out=${GPUQ_OUT:?submit through gpuq}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$out"
python -u analysis/stacking_tests.py "$@" --out "$out/cylinder.json"
