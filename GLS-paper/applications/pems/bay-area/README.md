# Bay Area freeway counts

The response is the number of vehicles passing a representative mainline station in 15 minutes. The [R panel](network225.rds) contains 960 time points for 225 monitored groups in Caltrans District 4. [Road geometry](network225.geojson) uses longitude and latitude. Read the panel with `p <- readRDS("network225.rds")`. The columns of `p$values` match `p$unit_ids`. Time labels preserve local wall time, with UTC used only for storage. Weekends are absent.

**This is a retrospective sensitivity study.** Both availability and zero screening used the assessment week. The scores describe this selected panel. A prospective study should fix the panel before collecting the final evaluation period.

![Directed network and example cycle](cycle-map.png)

## How the panel was constructed

1. **Availability.** Require a mainline station with all 2,880 five-minute timestamps on the ten weekdays of March 9–20, 2026, finite nonnegative total flow and 100% reported observation on each record (PeMS fields 10 and 9 respectively). Sum three successive flows within each station. This retained 919 stations. Reported completeness cannot establish that the counts are correct.
2. **Road groups.** Order stations within freeway and direction by absolute postmile. Screen tied endpoints and gaps over five miles. Match station geometry and direction to one-way road arcs. Of 841 proposed links, 758 had a same-route path with consistent length. Their endpoints covered 813 stations. Group successive stations where no junction was detected, preserving the more detailed southbound US 101 boundary checks. Select the station nearest the midrange of group postmiles, breaking ties by source order. Summing serial counters would double-count vehicles. Keep opposite directions separate. The [crosswalk](crosswalk.csv) records all 919 stations, 651 initial groups and the initial component membership. The largest component ignoring direction represented 277 stations with 232 groups. Freeze this membership before the interchange recheck.
3. **Zero review.** For each consecutive run of zeros, compare each clock slot with its median on the other nine workdays. Flag runs of at least four intervals when the median of those reference counts is at least 100 and at least 90% of available comparison readings are positive. Use the nearest same-direction station on each side within three postmiles on the same freeway. [Nine flagged runs](zero-runs.csv) account for 319 of 337 zero readings. Samples and zero lane occupancy were present even during these runs. A real interruption, a closure and a reporting error may all produce zeros.
4. **Sensitivity panel.** Exclude the entire groups represented by stations 400429, 400451, 400678, 401534, 408133, 409892 and 410163. Keep the [remaining 18 zeros](remaining-zeros.csv), including 14 in assessment. No interpolated or substituted targets. The 225 groups have 216,000 counts. See [nodes](nodes.csv) and [exclusions](excluded.csv).
5. **Directed connectivity.** Trace from each representative to the next observed point on each candidate branch. Check the ordering of road nodes, direction, access and mapped turn restrictions. Before exclusion, keep adjacent mainline links and direct cross-route paths up to five miles with at most one contiguous connector block, no third mapped freeway and no same-route detours. The [transfer audit](interchanges.csv) retained 27 previous pairs, excluded four and added 12. Reconnect across the seven exclusions along existing paths. One reconnected link spans 8.86 km on northbound I-880. Applying the five-mile screen again after exclusion would separate two nodes.
6. **Graph checks.** The final 252 directed links comprise 213 mainline links, 36 connectors and three direct route transitions. The 225 nodes form one component when ignoring direction. The largest strongly connected component has 40 nodes. [One eight-link loop](cycle.csv) includes SR 85 southbound, SR 17 northbound and I-280 northbound. Six time-dependent HOV flags remain in [edges](edges.csv). Use the section IDs in from and to to identify endpoints. The i and j fields refer to the earlier 232-row order. The graph models possible movements and may omit lane restrictions, temporary closures and unobserved connections.

## Pilot design

| March 2026 | Purpose | Rows |
|---|---|---:|
| 2–6 | Initial lag history only | 480 |
| 9–12 | Training | 384 |
| 13 | Validation | 96 |
| 16–20 | Rolling one-step assessment | 480 |

The [history file](history.csv) retains the supplied counts and the mean observed percentage across each three-record interval. Of the 108,000 history values, 2,132 are below complete observation, including 1,626 at 0% observed. The supplied history includes 245 zero counts. This weaker history quality matters when interpreting the five-workday predictor. No history row is scored.

Adaptive GLS uses a self term and incoming neighbors at lags 1 and 480. The eight calendar terms use daily and weekly harmonics. Adaptive GLS includes a training-centered log transform of one plus the mean at the same clock time on the five previous workdays. Competitors follow the PeMS benchmark specification without this feature. The comparison evaluates complete forecasting specifications. Observed lags update as the test week unfolds.

## Run from this folder

Install the repository's bdynets package, data.table, posterior, R torch and its runtime. Use a new absolute output path. The shared R code is relative to this folder.

```sh
Rscript --vanilla verify.R
bash run.sh "$HOME/bay225-results"
```

An optional argument to verify.R is the local PeMS source root containing raw_data/5min/D04. It verifies the 15 weekdays against the original five-minute records. The packaged input suffices to run the models. history.R can regenerate history.csv from the same source root in a working copy.

The adaptive GLS fit uses ten chains in parallel, 15,000 iterations per chain, 5,000 warm-up iterations and 300 predictive draws. The competitor queue shares two workers across PNAR(1), PNAR(2), sa-PGSS, STGCN and Graph WaveNet. Neural training uses at most 45 epochs and patience eight. sa-PGSS uses 80 tuning and 500 forecast particles. The runner skips saved predictions when resuming the same inputs. Use a fresh directory if any input or setting changes.

The reports folder contains scores over 108,000 test cells per method and breakdowns by day, section and zero status. Neural and PNAR interval scores assume Poisson variation at the fitted mean. Check GLS diagnostics before interpreting pilot differences.

## Sources

Counts and station metadata are derived from [Caltrans PeMS](https://dot.ca.gov/programs/traffic-operations/mpr/pems-source). Road topology and geometry © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright), distributed under the Open Database License. Overpass queries requested March 8, 2026. The region-wide graph is an exploratory reconstruction.
