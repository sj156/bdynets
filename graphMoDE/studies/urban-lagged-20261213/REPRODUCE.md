# Reproduction guide

Run the examples from the repository root. Use a new external directory for each build, run and report. The results in this release were collected from the completed December 12 experiment. Publication involved deterministic checks and rendering from saved results. No chain was run for publication.

## Inspect the saved results

The following commands verify the release and rebuild the maps and two scalar overviews. They read the supplied tables. The deterministic table check verifies the initial, pooled and chain-specific partitions, acceptance totals and near-boundary counts. It does not recompute convergence diagnostics.

```sh
S=graphMoDE/studies/urban-lagged-20261213
OUT=$(mktemp -d)
(cd "$S" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$S/provenance/core-sha256.txt"
Rscript --vanilla "$S/scripts/check-results.R" "$S"
Rscript --vanilla "$S/scripts/plot-baseline.R" "$S" "$OUT/figures"
```

The [synthetic input](data/) includes 24 hours of prehistory. The original [generator](../../../bdynets/R/gmde-urban-population.R) and its [configuration](config/data-generation.json) document the construction. Fitting reads the supplied counts directly. The drivers do not load the [evaluation labels](truth/groups.csv).

## Check the implementation without sampling

Use an existing R toolchain with Rcpp, jsonlite and digest. The table check and plots use mclust, clue and ragg. The fit also requires BayesLogit. The source build uses a separate copy of the native code and headers. The example uses the shared-library extension for macOS and Linux.

```sh
Rscript --vanilla "$S/scripts/build-core.R" "$S" "$OUT/build"
DLL="$OUT/build/src/bdynets.so"
Rscript --vanilla "$S/scripts/check-core.R" "$S" "$DLL"
```

The [recorded checks](provenance/core-checks.json) cover 9,240 lag entries for each convention, empty groups, insufficient prehistory, 40 transition-density cases, 270 directed balance checks and 100 sequential site updates with deterministic choices. These tests concern the conditional update with fixed observation vectors. They do not prove invariance across design refreshes.

## Optional fresh fits

The following block launches eight chains and may require substantial time and storage. It is independent of the checks above except for the build and shell variables. Each registration records the configuration, seeds, publication commit, file hashes and output destination. Existing run directories are refused.

```sh
for arm in graph mode
do
  Rscript --vanilla "$S/scripts/register-run.R" "$S" "$arm" "$OUT/$arm" || exit 1
  for chain in 1 2 3 4
  do
    Rscript --vanilla "$S/scripts/chain-$arm.R" "$OUT/$arm" "$chain" "$S" "$DLL" || exit 1
  done
  Rscript --vanilla "$S/scripts/summarize-partitions.R" "$S" "$OUT/$arm" "$OUT/$arm-summary" || exit 1
done
```

The summary calls [gmde_partition](../../../bdynets/R/gmde-partition.R) on sweeps 2,001–4,000 from each chain, pooling in chain order. The first minimum breaks ties. Generating labels enter only after representative selection. The script writes site labels, ARI, occupied groups and selected sweep and chain. The [published diagnostics](results/) are archived outputs of the original analysis. A fresh fit can differ across computing environments.

## Provenance and trace coverage

[Source identifiers](provenance/source.json) and [trace metadata](provenance/parameter-traces.json) describe the research run. The source commit identifies the research checkout. The publication commit identifies the portable wrappers and public package. Input totals, prehistory and roads were matched to the original run. Original files and English exports can have different hashes because of translated labels, formatting and compression.

The compressed CSV files in [graph](results/graph/) and [mode](results/mode/) contain per-sweep scalar summaries. The high-dimensional trace PDFs were rendered with [render-traces.R](scripts/render-traces.R) from the original registered archive, including its recovery tables and saved state blocks. That script requires the original archive layout. The public CSV files alone support the maps and scalar overviews. Full state paths, private logs, checkpoints and caches are excluded.
