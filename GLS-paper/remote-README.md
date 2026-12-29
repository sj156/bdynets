# Running GLS on another machine

In this workflow `--model=adaptive` selects **Pooled GLS**, the simplified working model.

Use the same repository revision on each machine. From the repository root, follow the [shared setup](README.md#install-from-github) once on the destination. Check the installation before starting a long run.

```sh
Rscript --vanilla GLS-paper/setup_environment.R --check
```

## Applications on a Mac mini or Linux workstation

The checkout contains the prepared inputs for all three studies. Use the application commands directly on the destination. The frozen simulation bundle described below is only for Studies 2–4.

| Application | Full schedule | Splitting work |
| --- | --- | --- |
| [Divvy](applications/divvy/study/README.md#run-the-full-study) | `--profile=publication --jobs=all` on the run command | Assign disjoint job sets. The [transfer guide](applications/divvy/study/README.md#optional-transfer) explains how to combine compact results. |
| [Chicago burglaries](applications/chicago-crime/study/README.md#run-the-full-study) | `--profile=full` | Run both parents together or use `--model=vanilla` and `--model=adaptive` separately. See [reporting on another machine](applications/chicago-crime/study/README.md#report-on-another-machine). |
| [PeMS](applications/pems/study/README.md#run-the-full-study) | `--profile=full` | Give each profile and seed its own results parent. Both parent fits and GLSS must be available under it for the joint report. |

Use `--action=plan` to inspect the schedule. Repeat the same `--action=run` command after an interruption. Keep the installation, checkout and absolute results path fixed until the run completes. Render the joint report with `--action=report`, omitting job and model selectors.

### PeMS on the Mac mini

To run only Pooled GLS in the full study, run the following command. The ten chains run in batches when fewer workers are available.

```sh
RESULTS="$PWD/results/pems/full"
Rscript --vanilla GLS-paper/tools/pems-study.R --action=run --profile=full --model=adaptive --results-dir="$RESULTS" --cores=10
```

To complete the comparison, run the [full study](applications/pems/study/README.md#run-the-full-study) with the same parent. The driver verifies and reuses the completed Pooled GLS fit.

## Studies 2–4 on Linux

The transfer contains the frozen panels, completed grid scores and published
references. It excludes posterior archives and machine-specific checkpoints.
If you received an exported bundle, go directly to the plan command.

On the source machine, set `ARCHIVE` to the absolute path of the split Study 2 archive. After stopping the grid workers, export to a **new** folder.
The exporter assumes that the full runs of Studies 3 and 4 have yet to start. It checks individual signal strengths even when the replicate is unfinished.

```sh
Rscript --vanilla GLS-paper/tools/remote-gls.R --action=export --archive="$ARCHIVE" --bundle=inputs
```

Copy the entire inputs directory to a writable disk with room for posterior draws.
On Linux, from the repository root, run

```sh
Rscript --vanilla GLS-paper/tools/remote-gls.R --action=plan --bundle=inputs --cores=56
Rscript --vanilla GLS-paper/tools/remote-gls.R --action=run --bundle=inputs --cores=56
```

The launcher checks SHA-256 digests, then processes Studies 2, 3 and 4 in order.
Use `--study=2`, `--study=3` or `--study=4` to run a single study. One launcher
owns a bundle at a time. The 56-core budget allows up to 14 simultaneous
four-chain fits. Reduce it to a multiple of four if memory or disk throughput
limits concurrency. Each fit uses 15,000 iterations per chain with 5,000 warm-up.
Only Pooled GLS fits are scheduled. Each DSS projection uses its continuous fit.

Repeat the run command in place after interruption. Completed fits are reused.
An unfinished Mac fit starts afresh on Linux. Keep the whole directory for
restart and return the results under study2-directed-grid, study3 and
study4-sign-reversal. Reports run after fitting and can be rebuilt with
`--action=report`. The grid report combines the archived and Linux scores.
The full surge study is separate from the published pilot. Sign reversal
uses the published comparison for its 200 panels.

## Hierarchical calendar revision

Use a fresh export with specification.txt set to adaptive-hierarchical-calendar-v3.
The older transfer contains shared-slope fits. It cannot contribute Pooled GLS
rows to the new comparison. Retain the old results separately. The new export
reuses all vanilla scores and schedules 270 hierarchical Study 2 fits when
no full hierarchical fits exist. The short pilot fits have separate roots.

Pooled GLS partially pools every seasonal coefficient, learning a mean
and between-series variance for each term. The Pooled GLS rank-one sampler integrates the factor
path when drawing the discount. Check rank-normalized R-hat, bulk and tail
ESS and discount transitions before interpreting results. A constant
discount does not establish mixing.

The launchers always run the hierarchical specification. To request a
sensitivity analysis explicitly, pass `seasonal_pooling = "shared"` or
`seasonal_pooling = "independent"` together with
`baseline_pooling = "adaptive"` to `gls_control()` or `gls_study_control()`.
Use a separate output directory for each specification.
