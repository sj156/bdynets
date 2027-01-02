# Run the GLS applications

## Two-discount reruns

Use the [two-discount launcher](applications/two-discounts/README.md) for Chicago, annual Divvy and PeMS with bdynets 0.3.0.9025. Each full model runs eight parallel chains with 300 warmup sweeps and 20,000 retained draws per chain. One command runs both Poisson and negative binomial GLS and RE-GLS.

## Earlier single-discount studies

The [application guides](applications/README.md) cover three datasets and four launchers. Each full Bayesian model uses **eight chains**.

### Step 1. Choose a launcher

| Guide | Forecast target | Default comparison |
| --- | --- | --- |
| [Divvy](applications/four-models/DIVVY.md) | August 2026 workdays on 24 bike routes | Four GLS models and benchmarks |
| [PeMS](applications/four-models/PEMS.md) | June 2026 traffic at 184 Orange County detectors | Four GLS models |
| [Chicago Poisson](applications/chicago-workstations/README.md) | 2017 monthly burglaries in 552 census block groups | Two Poisson models and benchmarks |
| [Chicago negative binomial](applications/four-models/CHICAGO-NB.md) | Same sites and months | Two negative binomial models |

### Step 2. Preview the schedule

Start in the repository root, the folder containing `GLS-paper/` and `bdynets/`. If you extracted a standalone ZIP, start with the README in that folder.

Use R 4.1 or later. If needed, run `install.packages("digest")` once in R. In a terminal, run **one** command to see the jobs and output folder without starting a fit.

```sh
# Divvy
Rscript --vanilla GLS-paper/applications/four-models/run-divvy.R --action=plan

# PeMS
Rscript --vanilla GLS-paper/applications/four-models/run-pems.R --action=plan

# Chicago negative binomial
Rscript --vanilla GLS-paper/applications/four-models/chicago-nb.R --action=plan

# Chicago Poisson
Rscript --vanilla GLS-paper/applications/chicago-workstations/run-mac.R --action=plan
```

### Step 3. Run and review

Follow the guide in Step 1 to install dependencies, check the machine and start the full run. Repeat the run command to resume. The report command reads saved results without refitting.

For [all four Chicago models](applications/four-models/CHICAGO-NB.md#compare-all-four-chicago-models), use the common scorer after both launchers finish. For [earlier releases](WORKFLOWS.md#resume-an-earlier-release), keep the original source revision and absolute output path.

## Other workflows

- **Fit your own panel** with the [R package example](../bdynets/README.md) or the [prepared-data workflow](REPLICATION.md#prepared-data-application).
- **Run a simulation** using [Study 1 · Graph error](study1-README.md), [Study 2 · Directed grid](study2-README.md), [Study 3 · Upstream surges](study3-README.md) or [Study 4 · Sign reversal](study4-README.md).
- **Reproduce an earlier application** using [annual Divvy](applications/divvy/study/README.md), [Chicago 2015](applications/chicago-crime/study/README.md), [Orange County PeMS](applications/pems/study/README.md) or [Bay Area data checks](applications/pems/bay-area/README.md).
- **Rebuild the paper tables** with the [manuscript guide](manuscript/README.md).

<a id="install-from-github"></a>
<a id="linux-installation"></a>

### Set up the shared package for simulations and earlier studies

If you already have a checkout, skip the first two lines. Run setup once on each machine. The application launchers above build private libraries.

```sh
git -c core.autocrlf=false clone https://github.com/sj156/bdynets.git
cd bdynets
Rscript --vanilla GLS-paper/setup_environment.R
Rscript --vanilla GLS-paper/setup_environment.R --check
```

<a id="adaptive-gls-pilots"></a>
<a id="directed-grid-simulation"></a>
<a id="reproduce-the-experiments"></a>
<a id="prepared-data-application"></a>
<a id="cases-for-collaborator-review"></a>
<a id="divvy-experiment-archive"></a>

[Adaptive GLS pilots](WORKFLOWS.md#adaptive-gls-pilots) · [Simulation commands](WORKFLOWS.md#reproduce-the-experiments) · [PeMS walkthrough](WORKFLOWS.md#earlier-examples-and-archives) · [Prepared data](REPLICATION.md#prepared-data-application) · [Historical Divvy](applications/divvy/README.md)
