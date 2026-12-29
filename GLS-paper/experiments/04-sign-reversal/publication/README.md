# Study 4 on Linux

The archived label `adaptive` identifies **Pooled GLS**, the simplified working model.

Can a rank-one GLS model recover a shared reversal without inventing reversals on steady links? The default comparison uses 50 matched pairs at signal strength 0.25. Each panel gets one Pooled GLS fit. Continuous GLS and validation-selected GLSS share that fit. Starting empty costs **100 fits**, or 400 chains. The study needs no external competitors or saved MCMC results.

## Start from a checkout

Run from the repository root containing `bdynets/` and `GLS-paper/`. Use a directory with space for the retained draws. For a fresh installation, run setup once.

```sh
Rscript --vanilla GLS-paper/setup_environment.R
RESULTS="$PWD/results"
Rscript --vanilla GLS-paper/tools/study4-publication.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript --vanilla GLS-paper/tools/study4-publication.R --action=data --results-dir="$RESULTS" --cores=1
Rscript --vanilla GLS-paper/tools/study4-publication.R --action=run --results-dir="$RESULTS" --cores=12
Rscript --vanilla GLS-paper/tools/study4-publication.R --action=report --results-dir="$RESULTS" --cores=1
```

Planning works on an empty directory. It checks all 200 original Pooled GLS jobs and 50 mixed jobs and writes `study4-sign-reversal/publication/inventory.csv` below the results parent. Only rows marked `required` count toward completion. The data action regenerates or verifies requested inputs offline. Running does this automatically, finishes outstanding work, and exports the report. Use the report action alone to regenerate the export without fitting.

Add `--grid=full` to each command to include all four original strengths plus the mixed panels (250 fits from scratch). The two grids share their 100 common jobs. Additional strengths appear in the CSVs. The main table always compares matched panels at 0.25. The original [multi-method benchmark](../../../study4-README.md#run-study-4) remains available separately.

## Resume an existing run

Use the same results parent, absolute paths, checkout and installed R package. Repeat the plan and run commands. The inventory distinguishes missing data, new fits, incomplete chains, ready-to-score fits and verified outputs. It checks the input values, job identity, chain schedule and all registered output hashes. A failed or mismatched check leaves the original files in place. Look in the reported `adaptive-gls/` directory for `publication-worker.log`, `fit.log`, `score.log` and `audit.log`.

The original sampler saves each completed chain. A stopped chain restarts from its seed, preserving the previous partial draw directory. A completed fit awaiting scoring reuses its posterior. Each full fit uses four chains of 15,000 iterations with 5,000 warmup iterations. The launcher budgets four physical cores per fit. Keep at least 40 GiB free plus 2 GiB of starting space per concurrent fit. The reserve can be changed with `--reserve=50`. This guard limits concurrency and stops workers if free space falls below the reserve. Draws accumulate across fits and remain on Linux.

If using an **existing frozen gls-linux installation**, copy just the add-on into that directory. Build it from the checkout with

```sh
tar -czf study4-publication.tar.gz GLS-paper/tools/study4-publication.R \
  GLS-paper/experiments/04-sign-reversal/publication GLS-paper/experiments/tests/study4-publication.R
```

From the original `gls-linux` directory, extract the add-on with `tar -xzf study4-publication.tar.gz`, set `RESULTS="$PWD/inputs"`, and use the same four actions. The driver recognizes the original `R-library`. Keep the installed package and the fitting scripts in place. The frozen bundle and a fresh checkout can have different runtime identities. The driver uses the original `remote.lock` to prevent simultaneous launches against the same inputs.

## Design and interpretation

The common panel reproduces the original count generator and five-stream allocation. Two sources drive the remaining 28 series. All signs reverse at response 151. For the mixed panel, the unused fifth stream selects seven odd and seven even downstream targets to retain their initial coefficients. We simulate their post-switch counts conditional on the two unchanged source histories. The other rows and the first 150 observations agree exactly across the pair. The source equations still reverse in both designs. Neither the active sources, the steady rows nor the switch time enter fitting or selection.

The primary endpoint is the fraction of reversing links retained with both training-regime average signs correct. The matched contrast compares the same 28 reversing links in each panel. In Mixed we also measure correct steady signs and erroneous reversals over **all** 28 steady links. Exclusion uses the 756 inactive cross-links into downstream targets. The original 58-link chain diagnostic includes both source equations. The 300/75/75 training, validation and test split and paired one-standard-error GLSS rule are unchanged. All forecast metrics cover 30 series in the post-switch test window. They cannot measure anticipation of a switch.

## Results and checks

Copy back the printed `study4-results-<id>.tar.gz`. It contains a booktabs table, per-panel estimates, means and paired contrasts with standard errors across 50 replicates, fit identities and diagnostic summaries. CSV rates are fractions. The table shows percentages. Review R-hat, ESS, chain sign agreement and support overlap before publication. Warnings never remove panels. A partial run cannot produce a final table.

The first check below uses synthetic records. The second runs two short fits in a separate smoke directory and produces only test scores.

```sh
Rscript --vanilla GLS-paper/experiments/tests/study4-publication.R
Rscript --vanilla GLS-paper/tools/study4-publication.R --action=run --results-dir="$RESULTS" --cores=4 --profile=smoke
```
