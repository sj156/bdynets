# Application results

Use a fresh absolute results parent for new benchmarks. For example, set
`RESULTS="/Volumes/SSD-1/GLS/runs/replication-01"`. Keep this path unchanged
when resuming the same run. Keep one profile, seed and source revision per
results parent. Existing runs should finish with the checkout that created
them. These commands never require a separate indexing service or symbolic
links.

From the repository root, after the [shared setup](../README.md#install-from-github),
select a Python interpreter with NumPy, pandas and PyTorch through
`BDYNETS_PYTHON`. Divvy uses R torch. Run the relevant commands below.
An arm can resume with the same command. On a 12-core workstation, the GLS
and competitor commands for a single application can run concurrently in
separate terminals. Run the report once the two arms finish.

```bash
mkdir -p "$RESULTS"
Rscript GLS-paper/tools/divvy-gls.R --action=run --cores=10 --results-dir="$RESULTS"
Rscript GLS-paper/tools/divvy-competitors.R --action=run --cores=2 --results-dir="$RESULTS"
Rscript GLS-paper/tools/divvy-case-study.R --action=report --results-dir="$RESULTS"

Rscript GLS-paper/tools/chicago-gls.R --action=run --cores=10 --results-dir="$RESULTS"
Rscript GLS-paper/tools/chicago-competitors.R --action=run --cores=2 --results-dir="$RESULTS"
Rscript GLS-paper/tools/chicago-gls.R --action=report --results-dir="$RESULTS"

Rscript GLS-paper/tools/pems-gls.R --action=run --cores=10 --results-dir="$RESULTS"
Rscript GLS-paper/tools/pems-competitors.R --action=run --cores=2 --results-dir="$RESULTS"
Rscript GLS-paper/tools/pems-gls.R --action=report --results-dir="$RESULTS"
```

Each of `divvy-summer`, `divvy-summer-24h`, `chicago-crime` and `pems`
contains the following outputs as their stages finish.

```text
gls/fit/
adaptive-gls/fit/
competitors/
  pnar/
  sa_pgss/
  neural/
    Graph_WaveNet/
    STGCN/
  scores.csv
reports/
```

Divvy saves annual fits in `divvy-summer/{gls,adaptive-gls}/annual/`
and Threshold-NAR under `competitors/threshold_nar/`. Chicago saves
`forecasts.rds` beside each fit directory. Preserve model-specific
manifests, logs and checkpoints for verification and restart.

The competitor table has one test row per method. It records model, cells,
RMSE, MAE, NLPD and coverage95 (fraction). Divvy uses the whole August
window, Chicago uses 2015, and PeMS counts only quality-approved test
cells. Neural metrics in Chicago and Divvy average over seeds. Chicago
reports NA for neural likelihood and coverage because these predictions
are point estimates. Applications differ in time resolution, targets and
available predictors. Compare models within an application and horizon.

The three GLS study drivers retain their profile and experiment boundaries.
They use the same model directories and keep compact exports, projections
and reports with the relevant study. These GLS-only studies do not fit the
external benchmarks. Historical workstation reproductions and archived
pilot files retain their original conventions. Never point a new run at
a linked view of older results.
