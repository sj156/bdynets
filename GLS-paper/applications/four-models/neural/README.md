# Neural workstation engine

[engine.R](engine.R) supplies `run_neural(d, method, profile, seed, cores, folder, root)`. The launcher supplies the panel already loaded from its chosen data root. Pass the absolute bundle root and a writable job folder unique to this fit. The return value contains a test-row by receiver forecast matrix `mu` and scalar fields in `metadata`. Job files stay under `folder/neural/`. The result is usable only when the R wrapper returns successfully. A nonzero Python exit or an invalid prediction shape raises an error.

The only Python dependencies are [NumPy and PyTorch](requirements.txt). Choose the interpreter by setting `BDYNETS_PYTHON` to its executable. The default is `python3` from the search path. The default is one neural CPU thread per job. The engine allows `BDYNETS_NEURAL_THREADS` to request more threads up to the `cores` limit. A check before launching can use

```sh
"${BDYNETS_PYTHON:-python3}" -c 'import numpy, torch; print(numpy.__version__, torch.__version__)'
```

## Training and scoring

Python receives the training outcomes and quality indicators, plus already aligned baseline and lagged inputs for the training and test rows. R keeps the test outcomes for later scoring. Only the supplied A, Q, history and count lag slices enter the models. A row is the receiver and a column is the source in A. Targets are predicted one step ahead with fixed fitted weights. Later forecasts use actual past counts through the aligned inputs.

| Application | Lag offsets | Inner validation rows at end of training | Base batch |
| --- | --- | ---: | ---: |
| Divvy | 1, 2, 3, 4, 8, 56 physical three-hour intervals | 96 (July 16–31, 2026) | 32 |
| PeMS | 1, 480 workday quarter-hour intervals | 192 | 64 |
| Chicago | 1, 2 months | 8 | Entire training window |

Divvy uses 248 workday slots through July 15 to select the epoch on the 96 validation slots. It then refits on all 344 June–July workday slots before the 168 August forecasts.

The input for each source and lag is log of one plus its count, centered and scaled using the current fit period and sample standard deviation. Constant columns are zero. Q enters unchanged. The supplied history, where present, is recentered by subtracting its average over the inner fit rows and all receivers during epoch selection. The final fit uses the original training-centered history exactly as supplied. The loss uses all cleaned training cells. The inner validation and final scoring exclude cells flagged by the corresponding quality mask.

All models minimize mean absolute error of counts standardized by series during optimization. Adam has learning rate 0.001, weight decay 0.0001 and gradient norm clipping at 5. Validation and forecasting use the original count scale with a zero lower bound. Select the first epoch attaining minimum validation MAE. Then reset the same seed and refit on all training rows through that epoch. The returned point forecasts have no predictive intervals. Compare MAE with posterior medians as well as posterior means.

| Profile | Epoch cap | Patience |
| --- | ---: | ---: |
| smoke | 2 | 8 |
| pilot | 15 | 8 |
| full | 180 | 24 |

Short runs can be undertrained. The fit log and metadata record whether the best epoch reaches the cap. The pilot cap is now common across methods. Earlier exploratory runs used different caps and retained the full training-period history centering during inner tuning.

## Architectures and computational limits

- `gwn` uses Graph WaveNet with four two-layer blocks, 32 residual and dilation channels, 256 skip and 512 end channels, dropout 0.30, fixed forward and reverse diffusion supports, and a learned adjacency. The graph supports are transposed after row normalization to match the author's multiplication convention. Only the last column of each pointwise skip projection reaches the one-step output. Computing that column directly saves memory.
- `stgcn` uses the archived two-block PyTorch implementation, dropout 0.30 and three Chebyshev supports from symmetrized normalized adjacency with self loops.
- For both graph methods, short lags fill their actual offsets within the twelve model positions. Unused slots are zero. The long lag, if present, occupies its own channel in the last position. The target calendar and history are repeated across positions. This preserves the specified observations while allowing the networks to combine information across receivers. Graph batches are limited to 1,536 receiver-time pairs on PeMS and 5,184 elsewhere. The full PeMS and Chicago panels therefore use at most eight and nine time rows per graph batch, respectively.
- `mlp` shares two ReLU hidden layers with 64 and 32 units across receivers. It uses dropout 0.10 after the first layer. The inputs are the receiver's own lags, calendar and available history. It is the non-graph control.

## Source and output checks

The bundled definitions come from the local bdynets checkout at `d31287236dc746d75ba6cc06f6617aa79fa8f26e` in `GLS-paper/experiments`. The model builder adapts `study1_neural.py`. [architectures.py](architectures.py) retains the seed, graph helper and STGCN definitions from `directed-grid/benchmarks/run_deep_benchmarks.py` (lines 85–184). [gwn.py](gwn.py) is the project's archived Graph WaveNet source including the convolution compatibility fix. No external checkout or network access is required.

- Graph WaveNet revision `6b162e80c59a1d494809252eca055cff93dc66b1`, [MIT notice](LICENSE-Graph-WaveNet).
- STGCN revision `4ab75ab69af354d6a0ab86aefa082d389b187127`, [BSD 2-Clause notice](LICENSE-STGCN).

Each successful job saves `train.log`, the exported input matrices, `weights.pt`, `pred.csv`, `metadata.csv` and `fit.json`. The JSON includes validation history, the runtime versions and SHA-256 hashes of model code, exported inputs, weights and predictions. Use a distinct job folder for each profile, panel, method and seed.
