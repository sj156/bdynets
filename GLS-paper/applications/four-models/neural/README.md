# Divvy and PeMS neural benchmarks

Follow the [R setup instructions](../README.md), then run these commands from `four-models/`.

## Step 1. Choose a Python environment

If you already have NumPy and PyTorch, set `BDYNETS_PYTHON` to the full path of that Python executable. Otherwise install the [requirements](requirements.txt) once in a virtual environment.

```sh
python3 -m venv "$HOME/.venvs/bdynets-gls"
export BDYNETS_PYTHON="$HOME/.venvs/bdynets-gls/bin/python"
"$BDYNETS_PYTHON" -m pip install -r neural/requirements.txt
```

Repeat the `export` line in each new terminal. If unset, the launcher uses `python3`.

## Step 2. Check the setup, then run

The first command checks the inputs and Python installation without fitting. The second runs the Divvy benchmarks. Replace `run-divvy.R` with `run-pems.R` throughout for PeMS.

```sh
Rscript --vanilla run-divvy.R --profile=full --methods=neural --action=check
Rscript --vanilla run-divvy.R --profile=full --methods=neural --action=run
```

The launcher fits three models at three seeds each, using one CPU thread per job. Repeat the run command to resume. For a quick installation test only, use `--profile=smoke` with `--methods=mlp` for one short fit.

## Step 3. Review the scores

```sh
Rscript --vanilla run-divvy.R --profile=full --methods=neural --action=report
```

Open the CSV printed by the launcher under `~/bdynets-four-9023/divvy-summer-workdays-8chains/full/reports/` or `~/bdynets-four-9023/run-pems-8chains/full/reports/`. These models produce point forecasts. Check the MAE and any warning that the best epoch reached the training limit.

For a failed job, read its `neural/train.log`. Successful jobs save predictions in `pred.csv`, model weights in `weights.pt` and training details in `metadata.csv` and `fit.json` alongside the exported inputs.

<details>
<summary>Training, models and source credits</summary>

Divvy uses physical three-hour offsets 1, 2, 3, 4, 8 and 56. It tunes on 248 workday slots through July 15 with 96 validation slots on July 16–31, 2026. The refit uses all 344 June–July slots and forecasts 168 August slots. PeMS uses workday quarter-hour offsets 1 and 480 with 192 validation rows. Batch sizes are 32 for Divvy and 64 for PeMS, capped at eight time rows for the full PeMS graph models.

R keeps test outcomes for scoring. Python receives the training observations and quality flags, the graph, calendar, history where available and aligned lags. Each fit standardizes `log1p` lags using its training rows and sets constant columns to zero. Tuning recenters history on the fitting prefix. Validation and test scores use the corresponding quality masks.

Training minimizes MAE on counts standardized by series. Adam uses a learning rate of 0.001, weight decay of 0.0001 and gradient norm clipping at 5. Full runs allow 180 epochs with patience 24. Short checks stop after two epochs. The first epoch with the lowest validation MAE on the count scale determines the refit length. The model resets the same seed, refits on all training rows and predicts one step ahead with fixed weights, using observed lagged counts. Forecasts are bounded below by zero.

- `mlp` shares two ReLU layers of 64 and 32 units across receivers. It uses own lags, calendar and any history with dropout 0.10 after the first layer.
- `stgcn` uses two blocks, three Chebyshev supports from symmetrized normalized adjacency with self-loops, and dropout 0.30.
- `gwn` uses four two-layer Graph WaveNet blocks, 32 residual and dilation channels, 256 skip and 512 end channels, and dropout 0.30. It combines fixed forward and reverse diffusion with learned adjacency.

Both graph methods place short lags at their actual offsets in a 12-position window and long lags in separate channels. Unused positions are zero. Rows of the graph represent receivers and columns represent sources.

The [R interface](engine.R) calls [train.py](train.py). The bundled [architectures](architectures.py) and [Graph WaveNet](gwn.py) adapt bdynets experiment code at `d31287236dc746d75ba6cc06f6617aa79fa8f26e`. See the [Graph WaveNet MIT notice](LICENSE-Graph-WaveNet) for revision `6b162e80c59a1d494809252eca055cff93dc66b1` and the [STGCN BSD notice](LICENSE-STGCN) for revision `4ab75ab69af354d6a0ab86aefa082d389b187127`.

</details>
