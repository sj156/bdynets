"""Read manuscript Section 5 tables and aggregate independent panels."""
import csv
from collections import defaultdict
from itertools import product
import math
from pathlib import Path
import statistics


PAIRED_SIGNALS = dict(physical_static=.10, physical_dynamic=.10, mixed_static=.10,
                      mixed_dynamic=.10, physical_static_q015=.15,
                      physical_dynamic_q015=.15, mixed_static_q015=.15,
                      mixed_dynamic_q015=.15)
CASES = tuple(PAIRED_SIGNALS)
SIGNALS = ("0.00", "0.10", "0.15")
EXTERNAL = ("PNAR(1)", "PNAR(2)", "sa-PGSS", "STGCN", "Graph WaveNet")
GRID_MODELS = ("static_physical", "dynamic_constant", "dynamic_physical", "lasso")
GROUPS = ("all", "active", "inactive", "cross", "self", "one_hop", "two_hop",
          "distant", "positive", "negative")
FORECAST = ("test_deviance", "count_MAE", "intensity_RMSE")
RECOVERY = ("pairs", "active_pairs", "selected_pairs", "TP", "FP", "FN", "TN",
            "precision", "recall", "F1", "trajectory_RMSE", "amplitude_bias",
            "amplitude_ratio", "trajectory_correlation", "correlation_pairs", "sign_accuracy")


def read_rows(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def export(file, fields, rows):
    pending = file.with_suffix(".tmp")
    with pending.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    pending.replace(file)


def verify_keys(rows, keys, expected, file):
    ids = [tuple(row[k] for k in keys) for row in rows]
    if len(ids) != len(set(ids)) or set(ids) != set(expected):
        raise ValueError(f"Missing, duplicate or unexpected conditions/methods in {file}")


def tables(folder, study):
    if study == "signal":
        file = folder / "tables/all_benchmark_performance.csv"
        rows = []
        for raw in read_rows(file):
            rows.append(dict(condition=f"{float(raw['signal']):.2f}", method=raw["Model"],
                             test_deviance=raw["PoissonDeviance"], count_MAE=raw["MAECount"],
                             intensity_RMSE=raw["RMSEIntensity"]))
        conditions, methods = SIGNALS, ("GLS", "GLSS") + EXTERNAL
    else:
        file = folder / "evaluation/benchmark_comparison.csv"
        rows = read_rows(file)
        for row in rows:
            row["condition"] = row["case_id"]
            expected = PAIRED_SIGNALS[row["case_id"]]
            if float(row["signal"]) != expected:
                raise ValueError(f"Wrong signal for {row['case_id']} in {file}")
            if int(row["observations"]) != 7200:
                raise ValueError(f"Wrong test window in {file}")
        for case in CASES:
            hashes = {r["input_md5"] for r in rows if r["condition"] == case}
            if len(hashes) != 1 or not all(hashes):
                raise ValueError(f"Methods used different inputs for {case} in {file}")
        conditions, methods = CASES, GRID_MODELS + EXTERNAL
    for row in rows:
        row["method"] = row["method"].removesuffix(", physical W")
        if row["method"] == "sa-PGSS (paper-based reproduction)":
            row["method"] = "sa-PGSS"
        if not all(math.isfinite(float(row[m])) for m in FORECAST):
            raise ValueError(f"Nonfinite forecast score in {file}")
    keys = ("condition", "method")
    verify_keys(rows, keys, product(conditions, methods), file)
    yield "forecast", keys, FORECAST, rows

    if study == "paired":
        rules = [(case, method, rule) for case in CASES for method in GRID_MODELS
                 for rule in (("validation_min",) if method == "lasso" else
                              ("continuous", "paired_1se", "tolerance_007"))]
        keys = ("case_id", "method", "summary")
        file = folder / "evaluation/scores.csv"
        scores = read_rows(file)
        verify_keys(scores, keys, rules, file)
        metrics = FORECAST + ("retained_pairs",)
        if not all(math.isfinite(float(row[m])) for row in scores for m in metrics):
            raise ValueError(f"Nonfinite fitted-model score in {file}")
        yield "fitted", keys, metrics, scores
        file = folder / "evaluation/recovery.csv"
        recovery = read_rows(file)
        keys += ("group",)
        verify_keys(recovery, keys, (r + (g,) for r in rules for g in GROUPS), file)
        yield "recovery", keys, RECOVERY, recovery


def summarize(study, panels, target):
    target.mkdir(parents=True, exist_ok=True)
    datasets = defaultdict(list)
    for rep, seed, folder in panels:
        for name, keys, metrics, rows in tables(folder, study):
            for row in rows:
                record = {"replicate": rep, "seed": seed, **{k: row[k] for k in keys}}
                for metric in metrics:
                    value = row[metric]
                    record[metric] = None if value in ("", "NA", "NaN") else float(value)
                    if record[metric] is not None and not math.isfinite(record[metric]):
                        raise ValueError(f"Invalid {metric} in {folder}")
                datasets[name, keys, metrics].append(record)
    for (name, keys, metrics), rows in datasets.items():
        prefix = target / f"{study}_{name}"
        export(Path(f"{prefix}_by_replicate.csv"), ("replicate", "seed") + keys + metrics, rows)
        groups = defaultdict(list)
        for row in rows:
            groups[tuple(row[k] for k in keys)].append(row)
        stats = []
        for group, records in sorted(groups.items()):
            for metric in metrics:
                x = [r[metric] for r in records if r[metric] is not None]
                sd = statistics.stdev(x) if len(x) >= 2 else None
                stats.append(dict(zip(keys, group), metric=metric, n_panels=len(records),
                                  n_defined=len(x), mean=statistics.mean(x) if x else None,
                                  sd=sd, mcse=sd / math.sqrt(len(x)) if sd is not None else None))
        export(Path(f"{prefix}_summary.csv"),
               keys + ("metric", "n_panels", "n_defined", "mean", "sd", "mcse"), stats)
