#!/bin/bash
set -eu
cd "$(dirname "$0")"
out="$1"
[[ "$out" == /* ]] || exit 2
mkdir -p "$out"/{logs,gls/adaptive,competitors,reports}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 BLIS_NUM_THREADS=1
if [[ ! -f "$out/data.rds" ]]; then
 Rscript --vanilla prepare.R "$out"
fi
Rscript --vanilla -e 'x=readRDS(file.path(commandArgs(TRUE)[1],"data.rds"));stopifnot(x$config$iterations==15000L,x$config$burn==5000L,identical(x$workday$Y,readRDS("network225.rds")$values))' "$out"
here=$(cd .. && pwd)
adaptive(){
 if [[ ! -f "$out/gls/adaptive/predictions.csv" ]]; then
  Rscript --vanilla ../gls/model.R "$out" adaptive_gls 10 "$here" 10
 fi
}
adaptive >>"$out/logs/adaptive.log" 2>&1 &
a=$!
Rscript --vanilla competitors.R "$out" >>"$out/logs/competitors.log" 2>&1 &
c=$!
echo "Adaptive GLS $a competitors $c"
failed=0
for pid in "$a" "$c"; do wait "$pid" || failed=1; done
Rscript --vanilla score.R "$out"
exit "$failed"
