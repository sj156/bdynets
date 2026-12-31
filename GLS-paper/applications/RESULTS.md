# Earlier application results

For the current eight-chain comparisons, use the [application launcher guides](README.md). Each guide explains where to find its reports.

Use a fresh absolute results parent for new benchmarks. For example, set
`RESULTS="/Volumes/SSD-1/GLS/runs/replication-01"`. Keep this path unchanged
when resuming the same run. Keep one profile, seed and source revision per
results parent. Existing runs should finish with the checkout that created
them. These commands never require a separate indexing service or symbolic
links.

These benchmarks compare vanilla GLS with **Pooled GLS**, the simplified working model. The scripts and archived results retain the label `adaptive` for Pooled GLS.
The [application batches](../WORKFLOWS.md#local-checks-and-formal-application-runs) use
posterior amplitude screening for the network and continuous GLS for
forecasting. Run these batches for Divvy and Chicago when comparing the
two parent models. The competitor commands below serve the separate
benchmark workflow.

Optional GLSS is a sparse projection of fitted draws. Chicago and PeMS studies
store this comparison in `gls/glss/`. Divvy keeps projections with
their parent fit. Each application shares code across variants in `gls/`.

Run `Rscript GLS-paper/setup_environment.R --neural` from the repository
root to install R torch and LibTorch. Start a fresh directory when migrating
from older neural trainers. Their checkpoint formats and RNG streams differ.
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
gls/
  adaptive/
  vanilla/
  glss/          (when saved separately)
competitors/
  pnar/
  sa_pgss/
  Graph_WaveNet/
  STGCN/
  scores.csv
reports/
```

Divvy saves annual fits in `divvy-summer/gls/{adaptive,vanilla}/annual/`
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
external benchmarks. Historical workstation reproductions retain their original conventions. Never point a new run at
a linked view of older results.
