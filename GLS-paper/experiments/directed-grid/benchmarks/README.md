# Forecast benchmarks on saved directed-grid data

The current [Study 2 workflow](../../../study2-README.md) runs all comparators
in R on the same fixed-seed inputs as GLS. Use its separate entry point:

~~~sh
Rscript GLS-paper/tools/study2-competitors.R --action=plan --cores=12
~~~

Replace `plan` with `run`. Install once with
`Rscript GLS-paper/setup_environment.R --directed-grid --neural`.
Study 2 does not call the historical Python training scripts.

PNAR(1) and PNAR(2) fit target-specific Poisson regressions using calendars,
self lags and row-normalized physical predecessor averages. The paired-panel
Poisson lasso considers all ordered lag pairs, leaves calendars and intercepts
unpenalized and selects a common penalty by validation.

sa-PGSS uses bdynets' native implementation of Irie, Glynn and Aktekin's
edgewise state-augmented Poisson–Gamma filter. Validation selects its
discount-process parameters. [Model reference](https://doi.org/10.1214/21-AOAS1505)

STGCN and Graph WaveNet reuse Study 1's
[R torch architectures](../../01-graph-error/neural-models.R) and
[training code](../../01-graph-error/neural-training.R). They use 12 observed
lags, calendar channels, training-only standardization, validation count MAE
for epoch selection and one CPU thread per task. Their point forecasts are
scored without constructing predictive coverage.

Architectures follow the pinned source versions below. The native
[regression test](../../tests/study1-neural-models.R) checks forward predictions
against fixed upstream references and checks backpropagation. Each run saves
validation history, selected epoch, predictions, weights and R torch / LibTorch
runtime identity.

- [STGCN source](https://github.com/VeritasYin/STGCN_IJCAI-18/tree/4ab75ab69af354d6a0ab86aefa082d389b187127) · [License](external/STGCN_IJCAI-18/LICENSE)
- [Graph WaveNet source](https://github.com/nnzhan/Graph-WaveNet/tree/6b162e80c59a1d494809252eca055cff93dc66b1) · [License](external/Graph-WaveNet/LICENSE)

Bundled source snapshots and old training scripts preserve provenance for
archived results and other historical drivers. They are not dependencies of
the current Study 2 entry points.

