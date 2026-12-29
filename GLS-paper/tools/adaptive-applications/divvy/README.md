# Divvy one-step working forecast

Install the current local package from the repository root with `R CMD INSTALL bdynets`. Use a separate output directory for each experiment. The default action is a read-only plan. These examples use the bundled 24-route calendar. Set `--data-root` to the directory containing the ZIP and October lag history if they are stored elsewhere.

```sh
driver=GLS-paper/tools/adaptive-applications/divvy/run.R
Rscript --vanilla "$driver" --action=plan --panel=mar
for month in mar jun oct
do
  Rscript --vanilla "$driver" --action=run --panel="$month" --cores=4 --output="$HOME/divvy-study"
  Rscript --vanilla "$driver" --action=report --panel="$month" --output="$HOME/divvy-study"
done
```

Profiles use four chains with half of each chain discarded. The default `--profile=pilot` uses 800 sweeps and retains every fourth draw. The `repeat` profile changes the seed by 100000. The `long` check adds 200000 to the initial seed, uses 2400 sweeps and retains every twelfth draw. The `smoke` profile uses 24 sweeps and checks execution only. Limit workers with `--cores=1` through `--cores=4`. Repeat an interrupted run with the same arguments to resume chain checkpoints. The report action reads only the saved forecast.

## Joint demand and allocation

Choose `--model=split` for a native count forecast. The default `--model=legacy` reproduces the earlier benchmark. The two models have separate output directories. Use the same model option when reading a completed run.

```sh
driver=GLS-paper/tools/adaptive-applications/divvy/run.R
for month in apr jul sep
do
  Rscript --vanilla "$driver" --model=split --panel="$month" --action=plan
  Rscript --vanilla "$driver" --model=split --panel="$month" --action=run --cores=4 --output="$HOME/divvy-study"
  Rscript --vanilla "$driver" --model=split --panel="$month" --action=report --output="$HOME/divvy-study"
done
```

The total follows a negative binomial distribution with size 12 and a slot-specific softplus regression. Its coefficients use penalized Huber estimation with cutoff 0.20 in units of the training mean. Use `--model=split-nb` for a penalized negative binomial likelihood fit. In either case the slot regression is updated from completed observations. Allocation is a multinomial with adaptive graph-shrunk logits, the clock design and one learned slope on the difference between discounted and longer-run shares. The lag factor uses a discounted multinomial Laplace reference. The mean in `points$native` is the package prediction directly. The runner checks that route means add to the forecast total. Neither adjustment from the legacy run is applied. The application saves compact forecasts and diagnostics. For prediction arrays use the package interface described in `bdynets/GLS.md`.

## Shared setup and legacy benchmark

Each 2026 panel uses the preceding two months of weekdays. Six lags come from the full calendar, including weekends. The negative binomial model retains 636 incoming and own lag terms. It estimates common persistence and fixes graph persistence at zero. Monday and Friday commute terms and slot-specific recent network demand augment the calendar. See `model.R` for the precise design.

For the exploratory graph-persistence sensitivity include `--graph=estimate` in every action. This uses a separate output directory with suffix `-estimate`. Check the graph coefficient and other chain diagnostics before interpreting this fit. The prespecified default is `--graph=zero`.

For the legacy model, the saved `forecast.rds` contains timestamps, observations, diagnostics, settings, and three point forecasts. The native forecast uses the model mean. The total adjustment assigns a separate robust network-total forecast in proportion to these means. The final adjustment also updates route shares with discounted observed and expected counts within each slot. The forecast at each step uses only earlier outcomes. Both adjustments are point procedures. Apply `divvy_allocate(d, mu)` to any comparator's matrix of native forecasts with exactly the same row and route order. Evaluate predictive distributions separately using native draws. The original application driver in the parent directory remains available.
