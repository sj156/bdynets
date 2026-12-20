#!/usr/bin/env bash
# Run from the original gls-linux installation with its existing R library.
set -euo pipefail
cd "$(dirname "$0")/../.."
if [[ $# -gt 1 ]]; then
  echo "Use bash GLS-paper/tools/study3-linux.sh [check|run|report]" >&2
  exit 2
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1 GOTO_NUM_THREADS=1
if [[ -d R-library ]]; then
  libs=$(Rscript --vanilla -e 'cat(paste(.libPaths(),collapse=.Platform$path.sep))')
  export R_LIBS_USER="$PWD/R-library"
  export R_LIBS="$R_LIBS_USER:$libs"
fi
exec Rscript --vanilla GLS-paper/tools/study3-publication.R --action="${1:-check}" \
  --bundle="${BUNDLE:-$PWD/inputs}" --cores="${CORES:-56}" --reserve="${RESERVE_GIB:-40}"
