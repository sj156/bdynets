# Historical Divvy rolling forecasts

The [current 24-route study](../study/README.md) uses different forecasts and evaluation dates. This earlier experiment compares GLSS with Graph WaveNet. Reproducing it requires the original external revisions archive, including the frozen count panel, package library and fitting scripts. That archive is separate from this repository.

Run from the repository root. Supply a new output directory, the revisions directory, a Python interpreter with NumPy and PyTorch, and the authors’ Graph WaveNet model.py matching the archived checksum. The runner refits both count models and all six neural networks, then writes weekday-mae.csv in its short-rolling subdirectory.

    python3 GLS-paper/applications/divvy/legacy-rolling/run.py OUTPUT --revisions REVISIONS --python PYTHON --model MODEL_PY

Each forecast covers the next three-hour slot. Parameters are estimated from January 8 through March 31. April weekday MAE selects the GLSS penalty and the WaveNet checkpoint for each lag set. Use all May and June weekdays for scoring, updating observations after each bin including weekends. Report both lag sets, each neural initialization, and paired five-weekday block intervals. The short specification preferred in April is the primary short-lag comparison. The two-lag restriction measures what each model can do with yesterday’s and last week’s same-slot counts. The three-lag model adds the immediately preceding count. GLSS’s filtered latent state also carries information forward.

## Lessons from development

- Giving each link separate weekday and weekend profiles at the eight daily slots accounted for most of the improvement over the smooth-calendar GLSS. The weekly lag made a smaller contribution on the 12-lag path.
- Learn the global scale from training counts. Select any additional edge pruning on April counts. April retained every candidate term in the best long-lag fit. Its gain therefore cannot be attributed to pruning.
- Give WaveNet the same observed lags and known calendar. Average losses across independent initializations and pair errors by date. The long-lag matched WaveNet won on average in both development months.
- Report the two-lag comparison alongside the April-preferred short specification. A win under the two-lag restriction does not establish the best overall forecast. Both May and June have already informed our interpretation. A repeated run tests reproducibility on these dates.
- Examine chain diagnostics alongside MAE. The global scale mixed poorly in both short fits. Forecasting comparisons alone do not establish reliable posterior uncertainty or edge recovery.

The main comparison in rolling-horizon-mae.csv scores 1, 3 and 8 successive three-hour bins. Within each monthly test set, start every complete path whose first target is Monday through Friday. Paths can extend into weekends. Average the cellwise absolute errors across all leads and links, then across origins. Only the next origin can use newly observed counts. WaveNet feeds its point predictions into unavailable lagged inputs. GLSS propagates its latent factor and samples future counts for its lagged inputs and reference evolution. April selection uses the original one-step criterion for all horizons.
