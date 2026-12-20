# Directed-grid simulation

The manuscript uses a bidirectional 3 × 3 road grid: 24 directed segments,
576 candidate lag relationships and chronological windows of 720 / 180 / 900.
Each test forecast conditions on counts observed through the preceding time.
Both subsections report count MAE, count RMSE, 95% predictive count interval
coverage and mean width, and mean negative log predictive probability on the
same held-out cells. The Study 2 guide defines the predictive distributions,
paired comparisons and structural recovery diagnostics.

## Run Study 2

Follow the [Study 2 guide](../../study2-README.md) for setup, then run the
following commands from the repository root in the same terminal.

~~~sh
RESULTS="$PWD/results"

# 1. Generate shared data
Rscript GLS-paper/tools/study2-gls.R --action=data --results-dir="$RESULTS" --cores=1

# 2. Print the plans for both arms
Rscript GLS-paper/tools/study2-gls.R --action=plan --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study2-competitors.R --action=plan --results-dir="$RESULTS" --cores=40

# 3. Fit both arms
Rscript GLS-paper/tools/study2-gls.R --action=run --results-dir="$RESULTS" --cores=12
Rscript GLS-paper/tools/study2-competitors.R --action=run --results-dir="$RESULTS" --cores=40

# 4. Build the joint report
Rscript GLS-paper/tools/study2-gls.R --action=report --results-dir="$RESULTS" --cores=1
~~~

Both arms use shared fixed-seed inputs and default to ten replicates.
Generation, fitting, scheduling and summaries are native R.

Full GLS fits use four chains of 15,000 iterations, discard the first 5,000,
and retain every subsequent draw (`thin=1`): 10,000 draws per chain. With
12 cores the GLS driver runs up to three tasks with four chain workers each.

## Signal strength and predictive benchmarking

Section 5.1 uses signals 0, 0.10 and 0.15. The rank-one generating factor
follows the covariance-discount model. Nonzero cases have 24 self effects
and 20 cross effects at mixed distances. Compare GLS, its DSS projection
GLSS, PNAR(1), PNAR(2), sa-PGSS, STGCN and Graph WaveNet on the same panel.
The physical GLS fit learns Graph-Laplace affinity and global shrinkage.
DSS selects the smallest support within one paired standard error of the minimum validation loss. Both subsections default to mean negative log predictive probability and optionally use Poisson deviance.

Add `--study=signal` to both R commands to select this subsection.
The [archived forecast table](signal-strength/paper-scores.csv) used an earlier
single panel at 0, 0.10 and 0.20, distinct from the current design. It retains
its original sampling budget and is not a result from the current longer runs.

## Propagation distance and coefficient dynamics

Section 5.2 crosses physical or mixed-distance support with static or smoothly
varying coefficients at each of 0.10 and 0.15: eight conditions per replicate.
The same innovations are used within a replicate. Independent pilot panels
calibrate relative lag contributions separately within each strength group.

Compare static physical, dynamic physical and dynamic constant-affinity GLS.
Physical models learn Graph-Laplace affinity and all three learn tau.
Poisson lasso and the five external methods use identical inputs. Primary DSS
uses the paired one-standard-error rule; 0.7% gives a sensitivity summary.
Score prediction, support, coefficient trajectories and chain agreement.
Select this subsection with `--study=paired`.

The [paired-panel guide](paired-panel/README.md) documents generators and
historical one-panel outputs. The archive has six conditions, including a
stronger mixed-dynamic case at 0.20, and retains its original sampling budget.
It remains available for historical figures:

~~~sh
Rscript GLS-paper/experiments/directed-grid/paired-panel/run.R report
~~~

[Archived comparison](paired-panel/reference/benchmark_comparison.csv) ·
[Neural training records](paired-panel/reference/neural-training.csv) ·
[Benchmark models and references](benchmarks/README.md)

