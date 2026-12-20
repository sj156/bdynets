# PeMS Orange County weekday forecasts

This workstation case forecasts 15-minute mainline detector counts on I-5 and State Routes 22, 55, 57 and 91. It contains the selected data, the two-lag model source, terminal entry points and the completed seven-method comparison. [Forecast figure](reference/pems-five-measures.pdf) · [Full-precision scores](reference/pems-five-measures.csv) · [Edgewise decisions](reference/edgewise_validation.csv)

## 1. Inspect the data and published results

From the root of a full checkout, run the following commands. These three actions require only R. The figure command redraws the published comparison from the reference CSV.

```bash
Rscript GLS-paper/tools/pems-case-study.R --action=data
Rscript GLS-paper/tools/pems-case-study.R --action=plan
Rscript GLS-paper/tools/pems-case-study.R --action=figure
```

The archive contains 1,344 local timestamps for 184 detectors in Caltrans District 12. June 1–18, 2026 supplies 14 workdays after excluding weekends and the June 19 holiday from the three-week window. The split uses eight training days, three validation days and three test days (June 16–18). The directed physical network has 254 connections, including 46 between freeways. The 51,544 quality-approved test counts form the common denominator for every metric.

| File in the data archive | Contents |
|---|---|
| `workday-input.rds` | Model counts, raw counts, quality mask, graph, calendar covariates, split, settings and lag matrices including May prehistory |
| `benchmark-input.rds` | Original benchmark panel and calendar-lag inputs for PNAR, sa-PGSS and Graph WaveNet |
| `counts.csv`, `quality.csv`, `timeline.csv` | Observed counts, validity indicators (1 = valid) and split labels. Columns are series identifiers and rows follow local time. |
| `selected_segments_city.csv`, `network_adjacency.csv` | Detector-to-segment identifiers, directions, coordinates, city labels and directed connections |
| `network_summary.json`, `network_map_basemap.png` | Network construction and map. Road context © OpenStreetMap contributors, OpenFreeMap. |
| `source-manifest.csv` | Names and MD5 hashes of the monthly flow and detector/segment metadata files used to construct the panel |

The source is [Caltrans PeMS](https://pems.dot.ca.gov/). A count measures passages at a detector during one interval. The workday clock joins Friday to the next retained day. Lag 1 is the preceding retained interval and lag 480 is the same slot five retained workdays earlier. Invalid cells are masked for scoring. Historical working inputs include causal imputations. PNAR keeps its calendar-lag specification and Graph WaveNet receives 12 retained intervals.

## 2. Install and run

Install R (4.1 or later) and a C/C++17 toolchain compatible with R. Setup installs the bundled PeMS build of `bdynets` under the workstation's `library/`. The two-lag API, quality-mask handling and workday transitions match those used to fit this case. Graph WaveNet also requires Python 3.11 or later with NumPy, pandas and PyTorch. Pass `--python=/path/to/python` to the competitors action to select an interpreter.

Graph WaveNet automatically uses CUDA when available and otherwise runs on the CPU. It uses up to four CPU threads within the `--cores` budget. CPU training uses float32 and can yield different scores from the archived mixed-precision run. Use a fresh results directory for a new run on a different device or with a different trainer version.

```bash
Rscript GLS-paper/tools/pems-case-study.R --action=setup
Rscript GLS-paper/tools/pems-case-study.R --action=smoke
results="$PWD/results-pems"
Rscript GLS-paper/tools/pems-case-study.R --action=run --cores=4 --results-dir="$results"
Rscript GLS-paper/tools/pems-case-study.R --action=competitors --cores=4 --results-dir="$results"
Rscript GLS-paper/tools/pems-case-study.R --action=score --results-dir="$results"
```

Run `data` before fitting. The smoke run uses short chains and its own output directory. The full run uses three chains of 20,000 iterations with 15,000 burn-in iterations, estimates the global scale, and assigns equal prior mass to the eight discounts from 0.2 through 0.9. Rerunning in the same output directory reuses checkpoints and cached validation candidates. Keep the checkout, package installation and results paths stable across a resumed run. `--cores` controls candidate-validation and competitor workers (1–24); production MCMC uses three chains.

GLSS is reported with two selection rules. Path selection retained 337 of 876 source–target–lag terms. Edgewise selection scored all 876 singleton and all 876 delete-one candidates, the 102 path candidates and two joint candidates against held-out validation counts. The training-only joint refit retained 655 terms. The test set was scored after freezing the choice. [Candidate scores](reference/all_candidate_validation.csv)

## 3. Read the scores

The score action recalculates PNAR predictions and combines the posterior forecasts, particle forecasts and Graph WaveNet rates. Open `workday_lag1_480_grid8_n20000_b15000/paper_figure/pems-five-measures.csv` or the PDF beside it under the chosen results directory. The five columns are RMSE, MAE, mean negative log predictive probability (nats), inclusive central 90% coverage (percent), and mean upper-minus-lower width (vehicles). Graph WaveNet and PNAR use Poisson observation distributions at their predicted means.

The edgewise GLSS row has RMSE 104.61, MAE 65.75, NLP 8.99, coverage 61.12% and width 128.28. Only three days are held out. The network RMS coefficient had rank-normalized R-hat 3.05 and bulk ESS 3.4, and all retained discounts equalled 0.2. [Chain diagnostic summary](reference/rank_diagnostic_summary.csv)
