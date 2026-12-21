# Chicago competitors

From the repository root, set BDYNETS_PYTHON to a Python interpreter with NumPy, pandas and PyTorch. Use R with bdynets, filelock and jsonlite installed. Pass an existing absolute results parent as RESULTS.

```bash
mkdir -p "$RESULTS/chicago-crime"
root="$PWD/GLS-paper/applications/chicago-crime"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla "$root/formal/competitors/run.R" "$root" "$RESULTS/chicago-crime" smoke 2
Rscript GLS-paper/tools/chicago-competitors.R --results-dir="$RESULTS" --cores=2 --action=run
```

The driver writes all results under chicago-crime/competitors, with pnar, sa_pgss, neural and checks subdirectories. Repeat to reuse finished 12-block filter chunks and finished neural seeds.

Use 2010 as lag history, 2011–13 for training, 2014 for selection and 2015 for rolling one-month-ahead testing on 552 blocks. The filter tunes 84 settings by validation log score per block with 300 particles and evaluates with 2,000. Neural models use the archived pilot architectures and seeds, 12 monthly lags, training-only scaling and validation MAE early stopping. Neural scores are means of five per-seed metrics. No neural predictive interval or likelihood is assumed. scores.csv summarizes the 6,624 test cells per method. neural/scores.csv reports individual runs. design.json records block and time order for the prediction matrices.
