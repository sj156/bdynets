# Forecast benchmarks on saved directed-grid data

PNAR(1) and PNAR(2) in the signal-strength subsection use the target-specific Poisson regressions in bdynets. They receive each target's calendar, self lag and row-normalized physical predecessor average. [Package implementation](../../../../bdynets/R/gls-benchmark-pnar.R)

The sa-PGSS script implements Irie, Glynn and Aktekin's edgewise state-augmented Poisson–Gamma filter. This paper-based implementation tunes each edge's discount-process parameters on validation over 84 candidates with 300 particles and uses 2,000 particles for final forecasts. Pass `--cores=4` to the R script to distribute the candidates across four workers; a fixed seed per candidate preserves the validation scores. [Model reference](https://doi.org/10.1214/21-AOAS1505)

The neural runner implements STGCN as a PyTorch translation of the two spatiotemporal convolution blocks. Graph WaveNet loads the authors' network definition; three convolution constructors in the bundled snapshot use Conv2d for four-dimensional input. Both methods use 12 observed lags and calendar channels, train on the training window and select epochs by validation count MAE. They supply point forecasts. [STGCN source and version](https://github.com/VeritasYin/STGCN_IJCAI-18/tree/4ab75ab69af354d6a0ab86aefa082d389b187127) · [STGCN license](external/STGCN_IJCAI-18/LICENSE) · [Graph WaveNet source and version](https://github.com/nnzhan/Graph-WaveNet/tree/6b162e80c59a1d494809252eca055cff93dc66b1) · [Graph WaveNet license](external/Graph-WaveNet/LICENSE)

Install the Python dependencies in the environment used for training. From the repository root on Linux or macOS:

```sh
python3 -m venv "$HOME/.venvs/gls-grid"
. "$HOME/.venvs/gls-grid/bin/activate"
python -m pip install -r GLS-paper/experiments/directed-grid/benchmarks/requirements.txt
```

The CPU runner is the default. A CUDA-enabled PyTorch build also accepts `--device cuda`. Results on different hardware can vary. Each run saves its validation history, chosen epochs, test predictions and numerical metrics. [Run both subsections](../README.md)
