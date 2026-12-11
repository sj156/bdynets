# Reproduce the publication

Run commands from the repository root. Use new, empty external output directories. The commands below are examples for a reader who explicitly chooses to build or fit; the publication itself did not rerun any chain.

```sh
STUDY=graphMoDE/studies/urban-mh-20261211
Rscript "$STUDY/scripts/build-core.R" "$STUDY" /tmp/urban-build-new
Rscript "$STUDY/scripts/check-core.R" "$STUDY" /tmp/urban-build-new/src/bdynets.so
Rscript "$STUDY/scripts/plot-comparison.R" "$STUDY" /tmp/urban-figures-new
```

The shared-library extension is platform-dependent (`.so` on Linux/macOS, `.dll` on Windows). Building uses an existing R toolchain and Rcpp installation; it does not install a package. `check-core.R` compares fixed-input native scores to the existing guide-based density and checks the actual sequential allocation implementation with deterministic choices, without random draws.

To launch a fresh reproduction deliberately:

```sh
Rscript "$STUDY/scripts/register-run.R" "$STUDY" new_graph /tmp/urban-new-graph
Rscript "$STUDY/scripts/chain-graph.R" /tmp/urban-new-graph 1 "$STUDY" /tmp/urban-build-new/src/bdynets.so
```

Repeat the chain command with chain IDs 2, 3 and 4. Use `old_graph`, `new_mode` or `old_mode` with a distinct output directory for the other configurations; use `chain-mode.R` for either MoDE configuration. Registration records the source commit, source/input hashes, configuration, seeds, destination and role before a run. Each chain refuses an existing chain directory. Failed-chain objects are retained. There is no automatic continuation or overwrite.

The public drivers use portable paths and remove only the original private-checkpoint equality assertion. They preserve the fitting loop and call the same core functions. The original completed fits were run using the source identities in `provenance`; portable drivers were statically checked for publication and were not used to produce new numerical results. Bit-for-bit reproduction across R versions, BLAS libraries and compilers is not assumed.

`config/data-generation.json` and `bdynets/R/gmde-urban-population.R` document the original generator. The exact aggregate input is already supplied in `data/`; fitting does not regenerate it. Generating labels are never loaded by either fitting driver.

For full saved-chain parameter reporting, source `bdynets/R/gmde-urban-parameter-traces.R` and call `countdlm_urban_parameter_traces(root, out)`, where `root` contains the original graph/mode chain blocks and registration files and `out` is new. Alternatively supply `cache=` pointing to the existing selected-parameter cache. Neither the full chain payload nor that cache is distributed in Git. The complete rendered selected-parameter PDFs are distributed in `figures/`.
