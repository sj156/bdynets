#!/usr/bin/env bash
# Full-panel Chicago burglary analysis. See README.md for the model specifications.
set -euo pipefail

script_dir=$(cd "$(dirname "$0")" && pwd -P)
data_dir="${CHICAGO_DATA_DIR:-$script_dir}"
output_dir="${CHICAGO_OUTPUT_DIR:-$script_dir/results/manuscript-10chains}"
action=run
iterations=12000
burn=6000
thin=5
chains=10
workers=10
jobs=1
seed=20261212
predictive_draws=2000

usage() {
  cat <<'HELP'
Run the Chicago burglary analysis on all 552 blocks.
  bash run.sh [--action=setup|run|plan|models|competitors|report] [--data=DIR] [--out=DIR]
              [--iterations=12000] [--burn=6000] [--thin=5] [--chains=10]
              [--workers=10] [--jobs=1|2] [--seed=20261212] [--predictive-draws=2000]

--action=setup installs the bundled bdynets source under .Rlibrary, installs missing
R dependencies there, and checks Pandoc. Later launcher calls use that library automatically.
--data points to the Chicago application directory containing data.
--out holds the vanilla and adaptive GLS fits, PNAR fits and combined report.
The default run fits vanilla GLS, then adaptive GLS, scores PNAR, sa-PGSS, Graph WaveNet and STGCN and builds the report.
--jobs=1 fits the GLS models sequentially. --workers limits concurrent chains per GLS fit
and concurrent PNAR models (up to six).
Repeat the same command to resume. For a different configuration, choose a new output directory.
HELP
}
for option in "$@"; do
  case "$option" in
    --action=*) action=${option#*=} ;;
    --data=*) data_dir=${option#*=} ;;
    --out=*) output_dir=${option#*=} ;;
    --iterations=*) iterations=${option#*=} ;;
    --burn=*) burn=${option#*=} ;;
    --thin=*) thin=${option#*=} ;;
    --chains=*) chains=${option#*=} ;;
    --workers=*) workers=${option#*=} ;;
    --jobs=*) jobs=${option#*=} ;;
    --seed=*) seed=${option#*=} ;;
    --predictive-draws=*) predictive_draws=${option#*=} ;;
    --help|-h) usage; exit 0 ;;
    *) echo "Unknown option: $option" >&2; usage >&2; exit 2 ;;
  esac
done
case "$action" in setup|run|plan|models|competitors|report) ;; *) echo "Unknown action: $action" >&2; exit 2 ;; esac
if [[ "$action" == setup ]]; then
  exec Rscript --vanilla "$script_dir/setup.R"
fi
if [[ -d "$script_dir/.Rlibrary" ]]; then
  case "${OSTYPE:-}" in msys*|cygwin*) path_separator=';' ;; *) path_separator=: ;; esac
  export R_LIBS="$script_dir/.Rlibrary${R_LIBS:+$path_separator$R_LIBS}"
fi
[[ -n "$output_dir" && -n "$data_dir" ]] || { echo "Both paths must be nonempty." >&2; exit 2; }
# Normalize against the caller's current directory. Paths may contain spaces.
[[ "$output_dir" = /* ]] || output_dir="$PWD/$output_dir"
[[ "$data_dir" = /* ]] || data_dir="$PWD/$data_dir"

if [[ "$action" == run || "$action" == models || "$action" == plan ]]; then
  [[ "$workers" =~ ^[1-9][0-9]*$ && "$chains" =~ ^[1-9][0-9]*$ ]] || { echo "Workers and chains must be positive integers." >&2; exit 2; }
  case "$jobs" in 1|2) ;; *) echo "Use --jobs=1 or --jobs=2." >&2; exit 2 ;; esac
fi

if [[ "$action" == plan ]]; then
  cat <<PLAN
Full-panel Chicago one-month-ahead forecasts
2010 lag history, 2011–2013 training, 2014 validation, 2015 evaluation
Models: vanilla GLS and adaptive GLS, plus sa-PGSS, Graph WaveNet, STGCN and six PNAR fits (up to $((workers < 6 ? workers : 6)) concurrent)
GLS settings: $chains chains, $iterations iterations, $burn warmup, thinning $thin
Prediction: $predictive_draws draws, seed $seed, up to $workers chain workers per fit, maximum concurrent fits $jobs
Data: $data_dir
Results: $output_dir
PLAN
  exit 0
fi
if [[ "$action" != report && ! -f "$data_dir/data/counts_monthly.csv" ]]; then
  echo "Missing $data_dir/data/counts_monthly.csv. Use --data=<Chicago application directory>." >&2
  exit 2
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 BLIS_NUM_THREADS=1

if [[ "$action" == run || "$action" == models ]]; then
  pids=()
  names=()
  for model in gls adaptive_gls; do
    Rscript --vanilla "$script_dir/gls/model.R" "--model=$model" "--data=$data_dir" "--out=$output_dir" \
      "--iterations=$iterations" "--burn=$burn" "--thin=$thin" "--chains=$chains" "--workers=$workers" \
      "--seed=$seed" "--predictive-draws=$predictive_draws" &
    pids+=("$!")
    names+=("$model")
    if (( ${#pids[@]} == jobs )) || [[ "$model" == adaptive_gls ]]; then
      status=0
      for i in "${!pids[@]}"; do
        if ! wait "${pids[$i]}"; then
          echo "Fit failed: ${names[$i]}" >&2
          status=1
        fi
      done
      (( status == 0 )) || exit "$status"
      pids=()
      names=()
    fi
  done
fi
if [[ "$action" == run || "$action" == competitors ]]; then
  Rscript --vanilla "$script_dir/competitors.R" "--data=$data_dir" "--out=$output_dir/competitors/pnar" "--cores=$workers"
  Rscript --vanilla "$script_dir/competitors/run.R" "$data_dir" "$output_dir" full "$workers"
fi
if [[ "$action" == run || "$action" == report ]]; then
  Rscript --vanilla "$script_dir/report.R" "$output_dir"
fi
