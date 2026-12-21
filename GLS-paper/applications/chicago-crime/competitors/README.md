# Chicago competitors

Run Rscript GLS-paper/setup_environment.R --neural from the repository root. Set RESULTS to a fresh absolute results parent.

```bash
mkdir -p "$RESULTS/chicago-crime"
root="$PWD/GLS-paper/applications/chicago-crime"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

Rscript GLS-paper/tools/chicago-competitors.R --results-dir="$RESULTS" --cores=2 --action=run
```

The driver writes PNAR, sa-PGSS, Graph WaveNet and STGCN under competitors/. Resume with the same command to reuse completed chunks and neural seeds.

Use 2010 as lag history, 2011–13 for training, 2014 for selection and 2015 for rolling one-month-ahead testing on 552 blocks. The filter tunes 84 settings by validation log score per block with 300 particles and evaluates with 2,000. Neural models use the archived pilot architectures and seeds, 12 monthly lags, training-only scaling and validation MAE early stopping. Neural scores are means of five per-seed metrics. No neural predictive interval or likelihood is assumed. scores.csv summarizes the 6,624 test cells per method. seed-scores.csv reports individual runs. design.rds records block and time order for the prediction matrices.
