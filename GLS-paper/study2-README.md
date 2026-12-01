# Study 2 — Manuscript Sections 5.1 and 5.2

Study 2 uses the [directed-grid manuscript driver](experiments/directed-grid/run_replicates.py)
for both subsections. Generate each replicate once, fit GLS and benchmarks
independently on the saved panels, then summarize matched results. The default
range is 1–10 in each subsection. IDs up to 50 remain available through an
explicit last ID or R replicate range.

| Subsection | Conditions | GLS arm | Benchmark arm |
| --- | --- | --- | --- |
| 5.1, `signal` | Signals 0, 0.10 and 0.15 | GLS and GLSS | PNAR(1), PNAR(2), sa-PGSS, STGCN and Graph WaveNet |
| 5.2, `paired` | One-hop or mixed-distance support crossed with static or smooth dynamic effects at each of 0.10 and 0.15, giving eight conditions | Dynamic physical, static physical and dynamic constant-affinity GLS, with two DSS decisions | Poisson lasso and the same five external benchmarks |

Section 5.1 uses 0, 0.10 and 0.15 in the current replicated design. Its
archived single-panel table used 0, 0.10 and 0.20. Section 5.2 has two
strength groups, 0.10 and 0.15, each with the complete four-cell design.

Both subsections have 24 directed road links, 576 candidate pairs and consecutive
1,200 / 300 / 300 training, validation and test windows. Section 5.1 generates
dynamic factors using the covariance-discount model. Section 5.2 uses a bounded
sinusoidal path and paired innovations across conditions. Ten independent
calibration pilots are shared across the two strength groups and fixed across
replicates. The four cells are RMS-matched separately within each strength. See the
[scientific design and archived panels](experiments/directed-grid/README.md).

All physical GLS fits use learned Graph-Laplace affinity. The precision on the
undirected road-link incidence graph is `I + D - 0.9 A`. Correlations from its
inverse are standardized over candidate pairs and receive a learned positive
weight. The constant-affinity fit is the flat comparison. The global shrinkage
scale is learned. Each formal GLS fit uses three chains of 5,000 iterations,
including 4,000 warmup iterations, with thinning 1.

## Install once

Use a Linux terminal with R 4.1+, C/C++17 tools and Python 3.9+.

```sh
git clone --depth 1 --filter=blob:none --sparse https://github.com/sj156/bdynets.git
cd bdynets
git sparse-checkout set bdynets GLS-paper

Rscript --vanilla GLS-paper/setup_environment.R --directed-grid
python3 -m venv "$HOME/.venvs/gls-grid"
. "$HOME/.venvs/gls-grid/bin/activate"
python -m pip install -r GLS-paper/experiments/directed-grid/benchmarks/requirements.txt
```

Run subsequent commands from the repository root. Store results outside the
checkout and activate the same Python environment in each benchmark terminal.

## Generate 10 shared replicates

```sh
GRID=GLS-paper/experiments/directed-grid
OUT="$HOME/bdynets-results/study2-section5-r10-two-strengths"

python "$GRID/run_replicates.py" plan --study both --arm all --workers 3 --cores 9
python "$GRID/run_replicates.py" data --study both --first 1 --last 10 \
  --output "$OUT" --workers 3 --cores 3 --unstable redraw
```

This creates 30 signal-strength panels and 80 paired-design panels. Both arms
read the same saved counts, truth and splits. Inputs are checksummed. An arm
can also generate a missing replicate under the shared data lock.

Only explicit generator rejections invoke `--unstable`. The `redraw` policy
replaces an entire subsection replicate using the next reserved seed. The
`record` policy retains the assigned seed and records the rejected replicate.
Generation attempts and accepted seeds accompany the summaries. Fitting and
software errors stop the affected invocation and remain visible in its logs.

## Run GLS independently

```sh
GRID=GLS-paper/experiments/directed-grid
OUT="$HOME/bdynets-results/study2-section5-r10-two-strengths"

python "$GRID/run_replicates.py" run --arm gls --study both \
  --first 1 --last 10 --output "$OUT" --workers 3 --cores 9 --unstable redraw
```

This arm fits and scores GLS/GLSS in Section 5.1 and the three GLS models in
Section 5.2. All sparse decisions use validation before test scoring.
Section 5.1 uses the 0.7% tolerance. Section 5.2 uses the paired one-standard-error
rule as primary and the 0.7% tolerance as a sensitivity.

## Run benchmarks independently

After data generation, this command can run in another terminal while GLS fits.
It allocates three CPU workers to benchmarks.

```sh
GRID=GLS-paper/experiments/directed-grid
OUT="$HOME/bdynets-results/study2-section5-r10-two-strengths"

python "$GRID/run_replicates.py" run --arm benchmarks --study both \
  --first 1 --last 10 --output "$OUT" --workers 3 --cores 3 \
  --device cpu --unstable redraw
```

This arm fits PNAR(1), PNAR(2), sa-PGSS, STGCN and Graph WaveNet in both
subsections, plus Poisson lasso in Section 5.2. It can run first on the frozen
panels. Neural methods supply point forecasts. Distributional scores and
intervals apply to methods that provide predictive distributions.

With CUDA-enabled PyTorch, use `--device cuda`. Neural GPU stages are serialized
across workers and commands sharing the output root.

## Parallelism, subsets and recovery

`--workers` limits simultaneous independent replicates. Within a replicate,
the selected subsections run in sequence. GLS and combined invocations allocate
up to three CPU workers per replicate and reduce active replicates to fit the
`--cores` budget. Benchmark and data invocations allocate one worker per
replicate. BLAS uses one thread. Windows retains serial chains for the Section
5.1 study kernel and allows independent replicates in parallel.

For simultaneous GLS and benchmark commands, add their core budgets. The
examples allocate at most 9 + 3 = 12 compute workers. Use `--study signal` for
Section 5.1, `--study paired` for Section 5.2, or `--first 1 --last 1` for one
formal replicate. Supply `--rscript /path/to/Rscript` if needed.

Repeat the same command and output path to reuse completed stages. Inputs,
settings, code and software identities are verified. Section 5.1 reuses
completed per-signal fits and restarts interrupted fits. Section 5.2 reuses
completed chains. Each arm has its own lock and completion record. The
generator and collector use shared locks. Concurrent attempts on the same
arm and replicate are rejected.

Use a fresh root for this eight-condition Graph-Laplace workflow. Historical RMS-target
`02-sparse-grid` runs and the older combined driver have different identities.

## Collect both arms

The last completing arm joins a replicate when both arms are ready.
After the requested range finishes, rebuild and verify the summaries.

```sh
GRID=GLS-paper/experiments/directed-grid
OUT="$HOME/bdynets-results/study2-section5-r10-two-strengths"

python "$GRID/run_replicates.py" summary --study both \
  --first 1 --last 10 --output "$OUT"
```

Open `$OUT/summaries/rep-001-010/`. The `signal_forecast_*` and
`paired_forecast_*` tables compare forecasts. The `paired_fitted_*` and
`paired_recovery_*` tables describe sparse decisions and coefficient recovery.
Each has individual replicate records and summaries with mean, SD, defined
replicate count and Monte Carlo standard error. Independent panels supply
Monte Carlo uncertainty.

Per-replicate outputs are under `rep-001/signal/results/` and
`rep-001/paired/results/`. Inspect chain diagnostics and support stability
alongside forecast accuracy. Section 5.1 exports diagnostics and the DSS path in
its per-replicate tables directory. A failed or incomplete arm prevents that
replicate from being counted as complete in the joint summary.

## R entry points

The existing R entry points delegate to the same Python driver.

```sh
export BDYNETS_PYTHON="$(command -v python)"
OUT="$HOME/bdynets-results/study2-section5-r10-two-strengths"

Rscript GLS-paper/tools/study2-gls.R --action=data --profile=full \
  --study=both --replicate=1:10 --workers=3 --cores=3 --output="$OUT"
Rscript GLS-paper/tools/study2-gls.R --action=run --profile=full \
  --study=both --replicate=1:10 --workers=3 --cores=9 --output="$OUT"
Rscript GLS-paper/tools/study2-competitors.R --action=run --profile=full \
  --study=both --replicate=1:10 --workers=3 --cores=3 --output="$OUT"
Rscript GLS-paper/tools/study2-gls.R --action=report --profile=full \
  --study=both --replicate=1:10 --output="$OUT"
```

The historical `--method`, `--scenario` and `--data-root` protocol options are
replaced by the named arm, `--study` and one shared external output root.
The formal workflow accepts the full profile.
