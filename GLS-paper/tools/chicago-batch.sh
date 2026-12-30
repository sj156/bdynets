#!/usr/bin/env bash
# Run both Chicago 2015 fits on the same checkout, then build the joint report.
set -euo pipefail
case "${1:-}" in
    smoke|short|full|publication) profile=$1 ;;
    *) echo "Usage: bash GLS-paper/tools/chicago-batch.sh {smoke|short|full|publication} [RESULTS_DIR] [CORES]" >&2; exit 2 ;;
esac
root=$(cd "$(dirname "$0")/../.." && pwd -P)
out=${2:-"$root/results"}
cores=${3:-10}
if [[ $# -gt 3 || ! "$cores" =~ ^[1-9][0-9]*$ ]]; then
    echo "Pass one profile, an optional results directory and a positive worker limit." >&2
    exit 2
fi
mkdir -p "$out"
out=$(cd "$out" && pwd -P)
log="$out/chicago-$profile-$(date +%Y%m%d-%H%M%S).log"
echo "Saving console output to $log"
driver="$root/GLS-paper/tools/chicago-study.R"
opts=("--profile=$profile" "--results-dir=$out" "--cores=$cores")
setup=("$root/GLS-paper/setup_environment.R")
if [[ -n "${CHICAGO_LIBRARY:-}" ]]; then
    setup+=("--library=$CHICAGO_LIBRARY")
    opts+=("--library=$CHICAGO_LIBRARY")
fi
run_logged() { "$@" 2>&1 | tee -a "$log"; }
run_chicago() { run_logged Rscript --vanilla "$driver" "${opts[@]}" "--action=$1"; }
echo "Chicago $profile. Results directory $out"
run_chicago plan
run_logged Rscript --vanilla "${setup[@]}"
run_chicago data
run_chicago run
run_chicago report
