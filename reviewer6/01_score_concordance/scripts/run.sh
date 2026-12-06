#!/bin/bash
set -eu
mkdir -p cache runtime inputs logs ../02_annotation_sensitivity
export PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR="$PWD/runtime" OMP_NUM_THREADS=1 NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$PWD/runtime" XDG_CACHE_HOME="$PWD/runtime"
py="${PY:-python}"
case "$1" in
 Tu|Swahn) time "$py" -u scripts/score.py "$1";;
 summary) time "$py" -u scripts/summary.py ;;
 *) exit 2;;
esac
