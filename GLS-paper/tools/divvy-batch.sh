#!/usr/bin/env bash
# Launch from a checkout or the portable source distribution. Run in the foreground.
set -euo pipefail
case "${1:-}" in
    smoke|short|pilot|diagnostic|publication) profile=$1 ;;
    *) echo "Usage: bash GLS-paper/tools/divvy-batch.sh PROFILE [RESULTS_DIR] [CORES]" >&2; exit 2 ;;
esac
root=$(cd "$(dirname "$0")/../.." && pwd -P)
out=${2:-"$root/results/divvy-study"}
cores=${3:-10}
if [[ $# -gt 3 || ! "$cores" =~ ^[1-9][0-9]*$ ]]; then
    echo "Pass one profile, an optional results directory and a positive worker limit." >&2
    exit 2
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$out"
out=$(cd "$out" && pwd -P)
log="$out/divvy-$profile-$(date +%Y%m%d-%H%M%S).log"
echo "Saving console output to $log"
driver="$root/GLS-paper/tools/divvy-study.R"
opts=("--profile=$profile" "--results-dir=$out" "--cores=$cores")
if [[ -n "${DIVVY_LIBRARY:-}" ]]; then opts+=("--library=$DIVVY_LIBRARY"); fi
run_logged() { "$@" 2>&1 | tee -a "$log"; }
run_divvy() { run_logged Rscript --vanilla "$driver" "${opts[@]}" "$@"; }
echo "Divvy $profile. Results directory $out"
run_divvy --action=plan
run_divvy --action=setup --install-deps=yes
run_divvy --action=check
run_divvy --action=audit
for group in annual 3h 24h; do
    echo "Starting $group at $(date)"
    run_divvy --action=run "--jobs=$group"
done
run_divvy --action=export --jobs=all
run_divvy --action=report
