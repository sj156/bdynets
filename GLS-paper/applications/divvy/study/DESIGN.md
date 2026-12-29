# Divvy study design

The workstation label “Adaptive GLS/GLSS” refers to **Pooled GLS**, the simplified working model, and its projection.

## Purpose and scope

Which incoming routes have stronger associations with later departures from Desplaines to Fairbanks, and how do these associations change during the year? How much of the fitted network can be summarized with fewer route–lag terms? How well do the models forecast individual route counts three hours and one day ahead?

These questions concern recorded departures. The data do not track the transfer of individual bicycles, unserved demand or the effect of interventions. A conditional association can reflect shared weather or demand. A larger standardized coefficient does not establish incremental forecast value. That claim would require a matched comparison omitting the relevant histories, which lies outside this three-method analysis.

## What can be reused

| Evidence | Reuse | New work |
|---|---|---|
| 24 directed routes, endpoints, calendar, graph, lag history and data-only maps | Keep fixed. Validate both input archives against the same 4,032 August observations. | No new station selection, geocoding or map generation. |
| Annual vanilla GLS and descriptive GLSS | The saved means support the original plots. The earlier annual GLSS retained 270 of 636 terms at 4.81% error. A ten-chain archive can be replayed separately where available. | Fit both current parent models, compare seasonal contrasts within draws and recompute the annual vanilla projection. Do not infer joint probabilities from pointwise limits. |
| August vanilla GLS and GLSS | Keep the earlier 4,500-draw scores and full-support decision as the historical comparison. | Recompute both horizons using the current sampler alongside Pooled GLS. The comparison is a new run and can differ from the archived scores. |
| August Pooled GLS | Use the full workstation comparison for both horizons. August outcomes informed development. | Estimate both horizons with the same budget as GLS, including count intervals and matched day-level comparisons. |
| External benchmarks | Reuse the seven historical methods at each horizon as context. The neural scores average five seeds. Infinite log scores are preserved. | No competitor refits. Historical aggregates alone cannot supply day-level paired differences. |
| Earlier citywide inferred links and historical filter | Leave the different response definition and training era in the earlier analyses. | Neither enters this study. |

The frozen input manifest identifies files relative to `GLS-paper/`. The audit recomputes summaries from those exports. No exact MCMC reconstruction is implied by matching an exported number. The [public Divvy trip archive](https://divvybikes.com/system-data) is the original data source. This workflow starts from the repository's released aggregate counts.

## Models and common information

Use the 24 directed routes selected from between-area trip volumes in April 2020. Station assignments use geographic representatives within 1.5 km. The fixed sample has 770,335 departures over 260 weekdays including holidays from November 2025 through October 2026. Each trip is counted once in its three-hour departure slot. Compute lags on the full local calendar before restricting responses to weekdays. October 2025 supplies the initial history. Monday forecasts can use weekend counts.

Admit the route's own history and routes ending at its origin. These 24 own and 82 incoming ordered pairs give 636 terms across six lags. Symmetrize endpoint adjacency only for the prior. Use the graph-Laplacian correlation with proximity parameter 0.9, a learned graph coefficient, a global scale and a local scale shared by the persistent coefficient and loading of each route–lag term. Each predictor is the log of one plus a lagged count, centered and scaled on training rows. The one-factor specification imposes a common curve with a different signed loading and shift for each term.

1. **GLS** uses independent route-specific baseline priors.
2. **Pooled GLS** uses hierarchical intercept and calendar priors. The eligibility rule, calendar variables, lag dictionary, forecast origins and sampling budget are otherwise matched.
3. **GLSS** is a decision based on vanilla GLS draws. Its coefficients are reweighted to approximate the full fitted network contribution. It has no separate posterior sampling stage.

Both parent models use the package's finite-shape count approximation, native kernels, collapsed discount update, hybrid sampler, factor translation and global-scale interweaving. The common discount grid is 0.90, 0.95, 0.98 and 0.995 with equal prior mass. Check occupancy and movement. A constant discount on a boundary warrants sensitivity analysis before interpreting the rate of adaptation.

## 1. Annual smoothing and the seasonal contrast

Fit to all 2,080 weekday slots with a route intercept, slot and weekday indicators, annual sine and cosine terms, and lags of 3, 6, 9, 12, 24 and 168 hours. Smoothing uses observations on both sides of each date. It cannot measure prospective forecast performance.

The target e01 runs from Desplaines to Fairbanks. Incoming routes start at Fairbanks (e02), Clark (e07), Wabash (e12) and Loomis (e17). For each posterior draw form D(S), the three-hour Clark coefficient minus the Fairbanks coefficient averaged over weekday slots of period S. The unit is the log expected trip count per one source-specific standard deviation of the transformed lag. Equal standardized changes can represent different raw counts.

- **Primary contrast** is D(December–February) minus D(June–August). Equal weighting of the 520 winter and 528 summer slots within their seasons gives historical point estimates of +0.104 and −0.023 for the two gaps and +0.127 for their difference.
- **Stronger secondary claim** is simultaneous D(winter) > 0 and D(summer) < 0 within one draw. Report the event fraction separately by chain. Its binary quantiles are not probability intervals.
- **Other evidence** includes the annual Clark minus Wabash difference, four monthly trajectories and seasonal summaries for all 82 incoming three-hour effects and all six lags into e01. Treat the broader screen as exploratory. Changes in individual terms can offset one another when histories are correlated.

The routes and periods were motivated by an inspected year. Independent confirmation requires a new year with the contrast specified in advance. A single common factor cannot establish that distinct seasonal patterns were discovered without constraints.

## 2. What the DSS decision means

The decision assigns each route–lag term a nonnegative multiplier fixed across draws and time. Each multiplier scales both parts of the coefficient trajectory and can exceed one. A penalty on the sum of multipliers encourages zeros. For each candidate, evaluate the discrepancy between the original and projected sums of lagged log-intensity contributions. This is a dynamic adaptation of the posterior-summary idea of [Hahn and Carvalho](https://doi.org/10.1080/01621459.2014.993077).

The annual path uses fitted-intensity weights, with log rates bounded at −10 and 10. These give a local quadratic approximation to Poisson deviance. To match the original retrospective rule choose the fewest terms **on that path** with unweighted squared discrepancy no greater than 5% of the unweighted squared magnitude of the full lag contribution. This two-stage rule is a descriptive tolerance, with no universal statistical meaning. It does not control the fraction of missed links, predictive error or uncertainty in a selected submodel.

The legacy calculation uses up to 120 balanced draws to build the path, up to 450 for term summaries and 40 for evaluating reconstruction. Record weighted and unweighted error, chain-specific error of the common decision, terms by lag, distinct incoming pairs and sensitivity at 1%, 2.5%, 5% and 10%. A large reduction in lag terms can leave nearly every physical source represented. Qualify the result if it is sensitive to the tolerance or the chains. Read association estimates from the continuous parent model.

For August, preserve the historical selection. The six-lag validation fit trained through July 15 and scored July 16–31 on one-step MAE. The best of the seven saved candidates retained all 636 terms (5.8222 trips versus 5.8446 for 560). The supplied `july-selection.csv` records the validation scores, including auxiliary deviance-based columns. Use the July MAE column to verify the selected endpoint. All multipliers are one. The direct 24-hour comparison inherited this choice without a separate validation exercise. The launcher labels the resulting identical GLS and GLSS forecasts explicitly. It does not estimate a new tuning path on August or use the annual support to forecast August.

## 3. Rolling forecasts and comparisons

Train each horizon on 360 June–July weekday slots with weekday and slot indicators. Forecast the common 168 August weekday slots, giving 4,032 route–slot observations at each horizon. Keep model parameters fixed during August. Assimilate counts for subsequent predictions only when available at issuance. Slot times in the exports label the beginning of the slot. Horizons are between slot ends.

- Three-hour predictions use target-relative offsets 1, 2, 3, 4, 8 and 56 on the full calendar.
- Direct day-ahead predictions use offsets 8, 9, 10, 11, 15 and 63. Advance the factor from the last available weekday observation over unobserved weekday slots using the discount variance. Intervening future counts are unavailable.
- Use a negative binomial mixture, pairing each intensity with its sampled size. Compute log probabilities by averaging probabilities before applying the negative logarithm. Record any intensity hitting the log bounds of −15 or 12.

Primary forecast performance is mean absolute error (MAE) in trips per route and three-hour slot. Report RMSE, negative log predictive probability, inclusive central 95% count coverage and mean interval width. Compare Pooled GLS minus GLS on aligned records, separately for the network and e01. Evaluate all 21 days individually. Resample five-weekday circular blocks 2,000 times keeping all routes and slots together. Interpret the central 95% range as sensitivity to the observed days. Only about four workweeks are represented. These ranges exclude MCMC uncertainty. Check MAE differences across all pairs of chains separately. August outcomes were inspected during development.

## Interpretation before publication

Use the [execution guide](README.md) for the run budgets and report files. Inspect within-chain changes, between-chain differences, effective sample size and the forecast sensitivity to individual chains. Use rank-normalized split R-hat near or below 1.01 and bulk and tail ESS of at least 400 as screening targets for continuous quantities supporting a claim. These checks are quantity-specific and do not guarantee calibration. See [Vehtari et al.](https://arxiv.org/abs/1903.08008).

Separated modes are plausible. High R-hat alone cannot distinguish them from slow drift. Simultaneous sign changes of loadings and factor leave the fitted effect and network contribution unchanged, so inspect these invariant quantities. With persistent separation, summarize chain-specific ranges and label an equal-chain forecast as an ensemble. Frequencies of initialization in different regions cannot establish their posterior masses. Avoid a pooled posterior probability of reversal in that case. See [Yao, Vehtari and Gelman](https://arxiv.org/abs/2006.12335).

The main proposed displays are a route map with the four monthly associations and direct seasonal contrast, a DSS support-versus-loss summary showing distinct pairs as well as lag terms, and a two-horizon table with paired differences. A larger winter gap can hold without a reliable reversal. A well-reconstructed training fit can coexist with no forecast gain from sparsification.
