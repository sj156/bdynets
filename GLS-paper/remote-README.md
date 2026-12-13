# Running adaptive GLS on a second machine

Use the same revision of the repository on both machines. From its root, run
`Rscript GLS-paper/setup_environment.R` once on each destination. This builds the
local package with R 4.1 or later and a C++17 toolchain. Keep that installation
and the results directory unchanged when resuming.

## Studies 2–4 on Linux

The transfer contains the frozen panels, completed grid scores and published
references. It excludes posterior archives and machine-specific checkpoints.
If you received an exported bundle, go directly to the plan command.

On the source Mac, after stopping the grid workers, export to a **new** folder.
This exporter expects the split Study 2 archive and unstarted full Studies 3
and 4. It checks individual signal strengths even when the replicate is unfinished.

```sh
Rscript GLS-paper/tools/remote-gls.R --action=export --archive=/Volumes/MCMC/GLS --bundle=inputs
```

Copy the entire inputs directory to a writable disk with room for posterior draws.
On Linux, from the repository root, run

```sh
Rscript GLS-paper/tools/remote-gls.R --action=plan --bundle=inputs --cores=56
Rscript GLS-paper/tools/remote-gls.R --action=run --bundle=inputs --cores=56
```

The launcher checks SHA-256 digests, then processes Studies 2, 3 and 4 in order.
Use `--study=2`, `--study=3` or `--study=4` to run a single study. One launcher
owns a bundle at a time. The 56-core budget allows up to 14 simultaneous
four-chain fits. Reduce it to a multiple of four if memory or disk throughput
limits concurrency. Each fit uses 15,000 iterations per chain with 5,000 warm-up.
Only adaptive fits are scheduled. Each DSS projection uses its continuous fit.

Repeat the run command in place after interruption. Completed fits are reused.
An unfinished Mac fit starts afresh on Linux. Keep the whole directory for
restart and return the results under study2-directed-grid, study3 and
study4-sign-reversal. Reports run after fitting and can be rebuilt with
`--action=report`. The grid report combines the archived and Linux scores.
The full surge study is separate from the published pilot. Sign reversal
uses the published comparison for its 200 panels.

## PeMS on the Mac mini

The Orange County workday panel ships with the checkout. The adaptive fit
uses ten chains with 20,000 iterations each and 15,000 warm-up. Fewer cores
run the chains in batches. This command needs no CUDA or neural models.

```sh
Rscript GLS-paper/tools/pems-gls.R --action=run --profile=full --model=adaptive_gls --cores=10 --results-dir="$PWD/pems-results"
```

Keep pems-results for diagnostics and scoring. The separate [joint PeMS
report](applications/pems/README.md) also requires the other models.

## Hierarchical calendar revision

Use a fresh export with specification.txt set to adaptive-hierarchical-calendar-v3.
The older transfer contains shared-slope fits. It cannot contribute adaptive
rows to the new comparison. Retain the old results separately. The new export
reuses all vanilla scores and schedules 270 hierarchical Study 2 fits when
no full hierarchical fits exist. The short pilot fits have separate roots.

Adaptive GLS partially pools every seasonal coefficient, learning a mean
and between-series variance for each term. The adaptive rank-one sampler integrates the factor
path when drawing the discount. Check rank-normalized R-hat, bulk and tail
ESS and discount transitions before interpreting results. A constant
discount does not establish mixing.

The launchers always run the hierarchical specification. To request a
sensitivity analysis explicitly, pass `seasonal_pooling = "shared"` or
`seasonal_pooling = "independent"` together with
`baseline_pooling = "adaptive"` to `gls_control()` or `gls_study_control()`.
Use a separate output directory for each specification.
