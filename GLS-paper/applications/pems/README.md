# California PeMS

The June 2026 study compares four GLS models on traffic counts from 184 Orange County detectors.

| Step | Launcher guide |
| --- | --- |
| 1 | [Set up the study](../four-models/PEMS.md#step-1-set-up-the-study) |
| 2 | [Check the plan](../four-models/PEMS.md#step-2-check-the-plan) |
| 3 | [Run and review the forecasts](../four-models/PEMS.md#step-3-run-and-review-the-forecasts) |

**Included data.** The [Orange County archive](workstation/pems-orange-county-workdays.zip) contains prepared counts and adjacency for 184 detectors. The [Bay Area panel](bay-area/network225.rds) covers 225 groups. The [mapping tutorials](../../../data/raw/) require separate local inputs.

The [Bay Area study](bay-area/README.md) uses 225 monitored road groups. Its README documents selection, zero screening, directed interchanges and data checks.

## Earlier Orange County analysis

The Orange County driver uses `adaptive_gls` for **Pooled GLS**, the simplified working model.

**GLS and Pooled GLS** fit negative binomial counts with a sampled global size parameter in both Orange County launchers. See the [GLS family code](gls/) and [shared results guide](../RESULTS.md).

Use the [three-method study](study/README.md) to forecast 15-minute freeway counts with GLS, Pooled GLS and GLSS. The [R driver](../../tools/pems-study.R) runs on CPUs, selects GLSS using quality-checked observations from the validation days and reports 95% predictive intervals.

| Task | Guide |
| --- | --- |
| Check the workflow on 12 detectors | [Pilot commands](study/README.md#run-the-pilot) |
| Fit all 184 detectors | [Full study commands](study/README.md#run-the-full-study) |
| Review the earlier 90% interval analysis | [Archived workstation](workstation/README.md) |

## Separate comparison with external benchmarks

The benchmark drivers fit both GLS variants and external competitors on the full panel by default.

<details>
<summary>Benchmark commands, model specification and checks</summary>

From the repository root, run `Rscript GLS-paper/setup_environment.R --neural`. Use the current bdynets checkout and install `posterior` for diagnostics.

Graph WaveNet and STGCN use R torch with float32 on CUDA when available or on CPU. Each uses up to four threads within the core budget.

## Reproduce the 12-detector pilot

```sh
RESULTS="$PWD/results-pilot"
Rscript GLS-paper/tools/pems-gls.R --action=data --profile=pilot --results-dir="$RESULTS" --cores=1
Rscript GLS-paper/tools/pems-gls.R --action=plan --profile=pilot --results-dir="$RESULTS" --cores=3
Rscript GLS-paper/tools/pems-competitors.R --action=plan --profile=pilot --results-dir="$RESULTS" --cores=6
Rscript GLS-paper/tools/pems-gls.R --action=run --profile=pilot --results-dir="$RESULTS" --cores=3
Rscript GLS-paper/tools/pems-competitors.R --action=run --profile=pilot --results-dir="$RESULTS" --cores=6
Rscript GLS-paper/tools/pems-gls.R --action=report --profile=pilot --results-dir="$RESULTS" --cores=1
```

Use `--model=adaptive_gls` for just Pooled GLS or `--model=gls` for vanilla GLS. The default runs both in sequence. Planning is the default action and prepares missing data. The results parent must be absolute. Use a separate parent per profile and seed. Both arms can run concurrently. Repeat the original run command to verify completed jobs and resume missing jobs from checkpoints. Keep the package, code and absolute paths stable.

Resume with the same device, settings and code. Use a new results directory when switching trainers or devices.

| Profile | Detectors | Valid test cells | Chains | Iterations per chain | Warmup | Predictive draws |
|---|---:|---:|---:|---:|---:|---:|
| smoke | 12 | 3,455 | 3 | 24 | 12 | 12 |
| pilot | 12 | 3,455 | 3 | 15,000 | 5,000 | 300 |
| pilot-long | 12 | 3,455 | 8 | 15,000 | 5,000 | 300 |
| full (default) | 184 | 51,544 | 10 | 20,000 | 15,000 | 800 |

Smoke and both pilots use the fixed detector indices in [data.R](data.R). The extended pilot keeps the same split and competitor budgets and retains 80,000 draws per GLS model. Each full GLS fit runs ten chains and keeps 5,000 draws per chain after warmup, for 50,000 retained draws per model. The 800 predictive draws are sampled from this pool. Use --cores=10 to run all chains concurrently. Smaller CPU budgets still run all ten chains in batches.

```sh
RESULTS="$PWD/results-full"
Rscript GLS-paper/tools/pems-gls.R --action=plan --profile=full --results-dir="$RESULTS" --cores=10
Rscript GLS-paper/tools/pems-gls.R --action=run --profile=full --results-dir="$RESULTS" --cores=10
```

The GLS seed defaults to 20260904. If overriding --seed, use the same value for data, both arms and reporting. Competitor seeds remain fixed by their original implementations. The smoke profile checks execution only.

## Model and data

The packaged workday panel has 1,344 rows of 15-minute counts. It uses eight training days, three validation days and three test days (June 16–18, 2026). Both GLS models use one factor, self and directed neighbor terms at workday lags 1 and 480, a graph-Laplace prior and an equal-weight discount grid from 0.2 through 0.9. Both fit the supplied working counts with causal imputations. Scoring uses the original valid observations. Vanilla GLS retains loading initialization SD 0.05 and conditional discount updates.

Pooled GLS partially pools detector intercepts and all eight detector-specific Fourier slopes. Its single shared history slope multiplies

```
R[i,t] = log1p(mean(Y[i,t-96], Y[i,t-192], Y[i,t-288], Y[i,t-384], Y[i,t-480])) - center
```

Here mean denotes the average of those five values. The center is the global mean of the transformed predictor over training rows only. The first five workdays of history come from the bundled May lag-480 records. Forecasts use earlier observed workdays, including earlier test days as they become available. Each harmonic has its own learned mean and between-detector variance. Use [model.R](gls/model.R) and its private sampler for prediction so that the last design column indexes the history matrix correctly.

The separate benchmark panel supplies standard PNAR(1), PNAR(2), sa-PGSS, Graph WaveNet and STGCN. None receives the five-workday mean. Pilot sa-PGSS uses 80 tuning and 500 forecast particles, and each neural model uses 12 past intervals with a 45-epoch cap and patience 8. Full uses the original 300/2,000 particles and 180/24 schedule. The probability scores for PNAR and the neural networks use Poisson distributions at their predicted means.

<a id="adaptive-gls-sampling"></a>

## Pooled GLS sampling

The [model driver](gls/model.R) uses the same [count model](../../WORKFLOWS.md#likelihood-and-chain-schedules) for both GLS models in every profile. The default is negative binomial with Kowal's prior. Set `GLS_COUNT_MODEL=epinow2` to change the size prior or `GLS_COUNT_MODEL=poisson` for Poisson forecasts without size draws. All options retain the Poisson Laplace reference covariance and single-sweep rolling state update.

Under NB, each predictive draw uses its own sampled size for state updates and counts. Log scores average predictive masses before taking logs. Integer interval endpoints invert the mixture CDF. The `nb_size` row in `diagnostics.csv` includes posterior quantiles, R-hat and bulk and tail ESS. Read all retained sizes with `bdynets::gls_read_general_draws(fit, "nb_size")`. GLSS inherits the matched size draws from vanilla GLS.

Install the package from the same checkout. Use a fresh results directory after changing sampler code. To run the extended check from the repository root, use

```sh
RESULTS="$PWD/results-pilot-long"
Rscript GLS-paper/tools/pems-gls.R --action=run --model=adaptive_gls --profile=pilot-long --results-dir="$RESULTS" --cores=8
Rscript GLS-paper/tools/pems-gls.R --action=report --profile=pilot-long --results-dir="$RESULTS"
Rscript GLS-paper/applications/pems/check-discount.R "$RESULTS/pems"
Rscript GLS-paper/applications/pems/check-edges.R "$RESULTS/pems"
```

The training-only start uses alternating weighted ridge fits to log counts with a residual singular vector and independent loading jitter (SD 0.0025). The ridge penalties affect initialization only. A joint Gaussian proposal eliminates detector-specific intercept and calendar deviations and static lag coefficients by a Schur complement and samples them back conditional on the shared effects. Its Metropolis correction accounts for the change in factor innovation variances.

Only the local detector blocks tune the pCN step during warmup. Each sweep groups consecutive detectors into blocks of size ceiling(K/6), giving two detectors per block in the pilot. The sampler uses two state updates and two loading rescalings per iteration, a factor translation with compensating static coefficients, collapsed discount sampling, global-scale interweaving and transport. The hybrid sampler already refreshes selected local scales and edges.

Pooled GLS also enables `local_scale_transport`. This adds a Pólya–Gamma sweep. It integrates each target's static and loading coefficients out of the Gaussian likelihood, proposes local scales and maps the same standardized Gaussian draw back to the coefficients. A reference-density correction follows. Additional global and graph updates hold the total prior variance of each edge fixed. The package defaults for both `factor_shift` and `local_scale_transport` are off.

Read `reports/acceptance.csv` alongside the chain diagnostics. The joint and detector acceptance columns cover retained iterations, and `shift_all` includes warmup. The optional discount check writes `gls/adaptive/discount_weights.csv` using up to ten retained states per chain and fresh Pólya–Gamma weights. Concentration on a grid boundary can make the sampled discount constant. The conditional weights describe only the states visited.

Before interpreting individual edges, check `gls/adaptive/edge_diagnostics.csv` for the time-averaged coefficient, amplitude, static coefficient and raw loading by directed pair and lag. A stable network RMS can coexist with poor mixing for individual coefficients. Factor sign and scale can also affect raw loading comparisons.

## Outputs

Open pems/reports/pems.html under the results parent. Before fitting, the report shows the split and job status. After fitting, it includes all completed methods. The reports folder contains comparison95.csv, by_date.csv, by_station.csv, diagnostics.csv, jobs.csv, split.csv and history_dates.csv. Check the job list for partial runs. Lower MAE, RMSE and NLPD are better. Read 95% coverage in percent alongside mean interval width. Inspect R-hat, bulk ESS and frozen chains before interpreting short fits. Short pilot runs are diagnostic and may still have low effective sample sizes.

The [archived GLSS workstation](workstation/README.md) uses a different package build and 90% comparison. Its original commands remain available through pems-case-study.R without a profile or arm. For the new workflow that entry point also accepts --arm=gls or --arm=competitors. The independent US-101 walkthrough keeps its existing prepare.R.

## Regression check

From the repository root run `Rscript GLS-paper/applications/pems/check-launchers.R`. This checks CLI validation, time alignment, both short-chain fits, completed-job reuse and the joint report in a temporary results parent. To include the competitors, append `--neural`. To exercise the CPU fallback on a CUDA machine, run `CUDA_VISIBLE_DEVICES=-1 Rscript GLS-paper/applications/pems/check-launchers.R --neural`.

Run `Rscript GLS-paper/applications/pems/check-sampler.R` to compare the joint draw with a dense Gaussian solve and verify exact checkpoint recovery after a simulated interruption.

</details>

## Detector quality sensitivity analysis

Keep the full 184-detector benchmark as the primary comparison. The optional
`--profile=clean` retains the 165 detectors with no invalid flags in the
supplied June mask. This retrospective subset uses test-period availability
and should not be interpreted as a prospective fault detector. A single
invalid flag excludes a station from this sensitivity subset only.

Zero counts never trigger exclusion or replacement. The original May
working lags are preserved. Their raw validity flags are unavailable in
this input. The detector audit and zero-run CSVs cover all 184 detectors.
A run ends at a gap in clock time. Neither file classifies a zero as an
outage. Independent sensor diagnostics or incident records are needed
before recoding ambiguous readings.

Use a fresh results parent for both arms. The data command prepares the
panel and audits without fitting. Use the same profile and parent with
the GLS and competitor launchers for any subsequent comparisons.

```sh
Rscript GLS-paper/tools/pems-gls.R --profile=clean --action=data --results-dir="$PWD/quality-review"
Rscript GLS-paper/applications/pems/check-clean.R
```

[Replication inputs and provider terms](../../../data/RIGHTS.md)
