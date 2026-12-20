# Experiment 2 on one network

Can the model distinguish a steady association from a changing one on the same map? One simulated panel has 20 active cross-links. Five are persistent, five vary around zero, and ten have both components. The remaining 532 are inactive. Each active cross-link has training RMS 0.15 in the generating model. All four fits see the same counts.

In the unpacked bundle, run the following from its root with R and a C++17 toolchain. Setup builds a private copy of bdynets. Add `--install-deps=yes` to setup if you need to install missing R dependencies from CRAN.

```sh
Rscript --vanilla GLS-paper/tools/study2-pilot-machine.R --action=setup
RESULTS="$PWD/results"
Rscript --vanilla GLS-paper/tools/study2-demo.R --action=data --results-dir="$RESULTS" --cores=1
Rscript --vanilla GLS-paper/tools/study2-demo.R --action=plan --results-dir="$RESULTS" --cores=4
Rscript --vanilla GLS-paper/tools/study2-demo.R --action=run --results-dir="$RESULTS" --cores=4
Rscript --vanilla GLS-paper/tools/study2-demo.R --action=report --results-dir="$RESULTS" --cores=1
```

In the source checkout, install the local bdynets package and skip the setup line. The run action prepares missing input and generates the figure. The report action reuses all four saved summaries without sampling. The `--cores` option caps simultaneous chains at four. The example uses four chains with 1,000 iterations each and discards the first 500. It uses the first partial-overlap panel. The bundle supplies this input, and a plain checkout regenerates it from the same seed.

Open `results/study2-demo/trajectories.pdf` to compare the first link of each kind with the fitted coefficients. The table in `scores.csv` summarizes all active and inactive cross-links. The reusable estimates are in `paths.csv`.

| Question | Comparison |
| --- | --- |
| What does time variation add? | M4 against M2, adding a common factor to the static graph model |
| What does sharing a scale add? | M6 against M4, tying each loading's local scale to its persistent effect |
| What does the graph add? | M6 against M5, restoring cross-link graph scores while preserving self-lag weights |

Lower trajectory RMSE means closer reconstruction over the 720 training times. Average precision ranks activity among all cross-links and temporal variation among the 20 active links. M2 has no dynamic ranking. The last 900 times give rolling one-step count MAE, with 80 draws and a 180-period validation history. This demonstration omits DSS selection. Network R-hat and bulk ESS describe chain agreement for the RMS network contribution. The short chains and single panel support illustration only.
