# Divvy station panel

The panel counts recorded departures from the 100 station IDs with the most starts in May 2026. Selection, station coordinates and the graph use May records only. All times are Chicago local clock times. The response excludes trips without a start station ID, which account for 137,282 of 653,747 May records and 158,756 of 762,595 June records. Trips with a known start ID and unknown end ID remain eligible. Each ride ID appears once across the departure dates used.

## Reproduction

The compact panel is ready to use. The second command verifies the included panel with R and digest. To rebuild from the original CSVs, install data.table and run the first command before verification. It replaces the local panel and manifest and adds three audit CSVs. Different serialization versions can change the file hash, so use the included panel to check the original results.

```sh
Rscript --vanilla input/prepare.R /path/to/monthly-csvs
Rscript --vanilla input/verify.R
```

The raw input comprises the May, June and July 2026 trip CSV files from the [Divvy archive](https://divvybikes.com/system-data). Dates use the recorded departure clock. This includes 78 May records present in the June file and 123 June records in the July file. No July departures enter the data. The optional rebuild writes `coverage.csv` with counts by source and departure month. The SHA-256 values in `manifest.csv` identify the raw files and the saved panel.

## Reading panel.rds

- `Y` contains 100 station rows and 744 consecutive hourly columns. Each column begins at the local clock time in `time`. The first 24 columns cover May 31, providing lag history. Columns 25–192 cover June 1–7, 193–360 cover June 8–14 and 361–744 cover the rest of June.
- `sites` contains the station IDs in matrix order, May departure totals in `n`, station names, and May median start coordinates. The optional rebuild writes `stations.csv` with graph degrees and June summaries for auditing. These June summaries do not determine station eligibility or graph construction.
- `D` contains approximate direct distances in kilometres using 111.2 km per degree latitude and 82.8 km per degree longitude. `C` contains the symmetric union of five nearest neighbours per station, breaking ties by row order. Both diagonals are zero. The connected graph has 309 edges with median length 0.607 km. Five edges extend about 8–9 km between the five southern stations and Adler Planetarium because those five stations have just four nearby peers. The edges represent geographic relationships among sampled stations, with no implied cycling route.

## Interpreting zeros

A zero means no station-assigned departure was recorded during the hour. The trip files alone cannot distinguish idle time, vehicle shortages, temporary closures and reporting gaps. The panel preserves these zeros, with no interpolation. No station had a 24-hour zero spell in the history or first week. Clinton St & Madison St had 25 consecutive zero hours starting June 10 at 10 am. Five stations had spells lasting 28–61 hours during June 26–30. The optional rebuild also writes `long-zero-runs.csv` listing these spells with inclusive hour labels. Four stations had at least one full June day with zero starts.

## Attribution

The City of Chicago owns the [Divvy data](https://divvybikes.com/system-data). The compact panel contains derived counts and geographic summaries as source material for this noncommercial study. The [Divvy Data License Agreement](https://divvybikes.com/data-license-agreement) applies to the data, which are excluded from the MIT code licence.
