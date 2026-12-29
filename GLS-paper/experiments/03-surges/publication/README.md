# Study 3 on the original Linux machine

The archived label `adaptive` identifies **Pooled GLS**, the simplified working model.

Use the existing `gls-linux` directory and the original `inputs` and `R-library` paths. The add-on contains only the new scripts, this guide and a test. It leaves the original fitting code, packages, data and checkpoints in place.

## Prepare the scripts from Git

From the checkout root, build the add-on with

```sh
tar -czf study3-publication.tar.gz GLS-paper/tools/study3-publication.R GLS-paper/tools/study3-linux.sh \
  GLS-paper/experiments/03-surges/publication GLS-paper/experiments/tests/study3-publication.R
```

If earlier results and inputs were deleted, start in a fresh directory with the original Git LFS archive. The following commands are for a new run from the repository root. Never unpack the base archive over a live run.

```sh
git lfs pull --include="gls-linux.tar.gz"
mkdir -p "$HOME/study3-fresh"
tar -xzf gls-linux.tar.gz -C "$HOME/study3-fresh"
cp study3-publication.tar.gz "$HOME/study3-fresh/gls-linux/"
cd "$HOME/study3-fresh/gls-linux"
bash run-linux.sh plan 3
```

This prepares the private library and checks the frozen inputs. A fresh archive contains 200 panels and no completed jobs.

## Check the current run

Put `study3-publication.tar.gz` in the original `gls-linux` directory. From that directory run

```sh
tar -xzf study3-publication.tar.gz
RESULTS="$PWD/inputs"
Rscript --vanilla GLS-paper/tools/study3-publication.R --action=data --results-dir="$RESULTS" --cores=1
Rscript --vanilla GLS-paper/tools/study3-publication.R --action=plan --results-dir="$RESULTS" --cores=56
```

The data action validates the 200 frozen panels. The plan checks the job records for both methods, prints completed pairs by condition and writes `inputs/study3/publication/inventory.csv`. Every row identifies a condition, replicate and method. The current inventory determines the work. Expect 400 new fits on a fresh start. If you expected saved results, check the bundle path before running.

| Status | Meaning |
| --- | --- |
| complete | Verified job with all three downstream MAEs. Reuse it. |
| busy | A process holds the per-fit lock. |
| resume | A checkpoint has a draw store at the original path. The sampler checks chunk integrity on resume. |
| rescore | The worker can check its existing scored-posterior cache. |
| retry | Interrupted or failed job without a committed checkpoint or score cache. |
| new | No fit record or checkpoint. |
| invalid | Inspect the detail column for a mismatch or unreadable record. |

A suspended run can still own `inputs/remote.lock`. On Linux, inspect your active and stopped jobs with `ps -u "$USER" -o pid,ppid,stat,etime,args | grep -E '[r]emote-gls|[s]tudy3-gls|[r]un-linux|[s]tudy3-publication'`. A state containing T indicates a stopped process. Resolve a paused launcher through its original job manager before starting another. Leave lock files in place. An old multi-study launcher may continue to other studies if resumed.

## Finish and report

```sh
Rscript --vanilla GLS-paper/tools/study3-publication.R --action=run --results-dir="$RESULTS" --cores=56
```

The command runs only unfinished full-profile Pooled GLS fits for `gls-own` and `gls`. Run it again in place after an interruption. It locks the same bundle as the previous launcher, verifies the runtime and batch identities and gives priority to cached or interrupted fits. The existing sampler uses four chains of 15,000 iterations, including 5,000 warmup iterations, with checkpoints every 100 iterations. Its built-in projections may still be computed. Only the continuous forecasts enter the comparison.

The physical core allocation and disk space cap concurrency. The default CPU cap is 56 cores, four per fit. The default disk reserve is 40 GiB plus 2 GiB of starting headroom per concurrent fit. Below 42 GiB free no batch starts. If space falls below the reserve during a batch, the launcher stops its own workers. Free space on the results volume and repeat `run`. No completed fits or draw stores are pruned. To specify another reserve, add a positive integer option such as `--reserve=50`. For an existing bundle elsewhere, set `RESULTS` to the absolute path of its original `inputs` directory for every command.

The run generates the final report automatically after all 400 fits verify. To regenerate it without fitting, run

```sh
Rscript --vanilla GLS-paper/tools/study3-publication.R --action=report --results-dir="$RESULTS" --cores=1
```

The original `study3-linux.sh` launcher remains available. Its `check` action is equivalent to `--action=plan`. The earlier `--bundle` spelling is accepted as an alias for `--results-dir`.

## Results to bring back

Copy the printed `inputs/study3/publication/study3-results-<id>.tar.gz` to the Mac. It contains the table, all 1,200 window MAEs, replicate contrasts, fit identities, runtime and diagnostic summaries. Keep posterior draws on Linux.

* `study3-table.tex` requires booktabs. The first downstream forecast after source onset is primary. Early includes offsets 1–3. Quiet excludes offsets 0–12 and local surges. The first two windows include coincident local events.
* `study3-summary.csv` gives the two MAEs and their paired difference, own history minus network. Positive gains favor the network.
* `study3-adjusted.csv` subtracts the transmission-off gain from the transmission-on gain separately for each local condition. An adjusted gain can be positive even if the network has higher error. Read both gains.
* `study3-by-replicate.csv` preserves the pairings. Each standard error uses 50 independent replicate differences. The 40 first responses per panel are scored together.
* `diagnostics-summary.csv` and `diagnostics-by-fit.csv` retain missing checks and warnings, including network RMS. Inspect these before publication. A completed table alone does not establish convergence.

This report is separate from the December manuscript snapshot, which pools the entire test window across three conditions. The original manuscript build remains unchanged.

## Local workflow test

```sh
Rscript --vanilla GLS-paper/experiments/tests/study3-publication.R inputs
```

The test uses synthetic job records in a temporary directory and copies only the frozen Study 3 inputs. It does not fit any models.
