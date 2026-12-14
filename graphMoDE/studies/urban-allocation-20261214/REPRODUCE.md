# Reading and reproducing the comparison

Run commands from the repository root. The [version I guide](../urban-lagged-20261213/REPRODUCE.md) remains independent. This comparison reuses its public synthetic inputs. The ten lag orders, starting states, graph settings, seeds and prior bounds are recorded in [config](config/). The [source register](provenance/runs.csv) gives research commits and hashes of the archived files. English tables remove the translated group names and retain the numerical identifiers.

## Read-only checks

The release contains saved classification, parameter and diagnostic tables. The following checks and plots require no fit. Plot rendering uses ragg.

```sh
S=graphMoDE/studies/urban-allocation-20261214
I=graphMoDE/studies/urban-lagged-20261213
OUT=$(mktemp -d)
(cd "$S" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$S/provenance/core-sha256.txt"
Rscript --vanilla "$S/scripts/check-tables.R" "$S"
Rscript --vanilla "$S/scripts/plot-comparison.R" "$S" "$OUT/figures"
```

The table check compares the six pooled partitions and the 24 within-chain representatives with the saved traces. It reads the original diagnostics. Full latent states, local logs and checkpoints are excluded. The supplementary PDFs show all coefficients at the selected hours and Exp-W fields at the selected sites, using iterations 2,001 through 4,000. Scalar traces cover all 4,000 sweeps.

## Implementation checks on fixed inputs

Use an R toolchain with Rcpp, RcppEigen, Matrix, jsonlite and digest. The native build reuses the version I package library. The version III solver is compiled separately by the loader. No sampler starts during these checks.

```sh
Rscript --vanilla "$I/scripts/build-core.R" "$I" "$OUT/build"
DLL="$OUT/build/src/bdynets.so"
Rscript --vanilla "$S/scripts/check-fixed.R" "$S" "$DLL"
Rscript --vanilla "$S/scripts/check-transport.R" "$S" "$DLL"
```

The first check compares 48 directed moves with physical target differences. The second compares sparse and block calculations with dense references, verifies reverse moves, probability flow, Jacobians, rejection and sequential updates under both gates. See [saved run checks](results/validation-by-chain.csv) for the joint fits.

## Optional fresh runs

The following commands launch long MCMC jobs and need a new external destination. These jobs were not used to prepare the comparison. The fits additionally require BayesLogit and the partition summaries require mclust and clue. A working compiler and library extension appropriate to the host are needed. Numerical results can vary across systems.

```sh
set -e
for version in v2 v3
do
  for arm in graph mode
  do
    run="$OUT/$version/$arm"
    Rscript --vanilla "$S/scripts/register-run.R" "$S" "$version" "$arm" "$run"
    for ch in 1 2 3 4
    do
      Rscript --vanilla "$S/scripts/chain-$arm.R" "$run" "$ch" "$S" "$DLL"
    done
    Rscript --vanilla "$S/scripts/summarize-partitions.R" "$S" "$run" "$run-summary"
  done
  Rscript --vanilla "$S/scripts/prepare-parameter-input.R" "$S" "$OUT/$version" "$OUT/$version-view"
  Rscript --vanilla "$S/scripts/parameter-pages.R" bdynets/R/gmde-urban-parameter-traces.R "$OUT/$version-view" "$version" "$OUT/$version-traces"
done
```

The view directory links to the completed chain folders and contains copies of scalar tables and registration information. This adapter requires symbolic links. Version II selects the fixed-path branch of the shared sweep. The additional switch in the same implementation selects version III. No generating labels enter fitting. Pooled representatives minimize squared distance to the empirical pairwise co-membership matrix, breaking ties in chain and iteration order.
