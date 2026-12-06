#!/bin/bash
# Run this script from a NEW task directory containing scripts/ and no fitted results.
# Supply O as the path to the original project and PY as a scientific Python binary.
set -euo pipefail
: "$O" "$PY"
export PATH="$O/envs/sigxtalk_r/bin:$PATH" R_LIBS_USER="$O/envs/sigxtalk_r/lib/R/library"
export TMPDIR="$PWD/tmp" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 R_RANGER_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
mkdir -p scripts logs checkpoints tmp
run() {
  local name="$1" code=0
  shift
  if [[ -f "logs/$name.log" ]]; then name="$name.$(date -u +%Y%m%d_%H%M%S)"; fi
  { date -u; printf '%q ' "$@"; echo; time "$@" || code=$?; date -u; } > "logs/$name.log" 2>&1
  echo "$code" > "logs/$name.exit"
  return "$code"
}
case "$1" in
   baseline)
      run metrics_PA0.75 Rscript scripts/metrics.R 0.75
      run audit "$PY" -B scripts/audit.py ;;
   fit)
      run "fit_PA$2" Rscript scripts/fit.R "$2" ;;
   metrics)
      run "metrics_PA$2" Rscript scripts/metrics.R "$2" ;;
   collect)
      run pair_checks Rscript scripts/pair_checks.R
      run grid "$PY" -B scripts/grid.py
      run qc "$PY" -B scripts/qc.py ;;
   figure)
      run plot "$PY" -B scripts/plot_s6.py ;;
   *) echo 'Commands: baseline | fit PA | metrics PA | collect | figure'; exit 1 ;;
esac
