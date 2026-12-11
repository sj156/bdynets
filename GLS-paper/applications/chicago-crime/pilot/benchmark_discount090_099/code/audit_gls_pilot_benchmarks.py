from pathlib import Path
import csv
import json
import hashlib
from collections import defaultdict
import numpy as np

root=Path(r"D:\research\work\BDCN\divvy simulation")
out=root/"results/gls_pilot_benchmarks_20261211"
def rows(path):
    with path.open(newline="",encoding="utf-8") as stream:return list(csv.DictReader(stream))
scores=rows(out/"comparison_2015.csv");cells=rows(out/"all_test_predictions.csv")
assert len(scores)==8 and len(cells)==2304
groups=defaultdict(lambda:defaultdict(list));truth={}
for row in cells:
    assert row["date"].startswith("2015-")
    key=(row["date"],row["region"]);observed=float(row["observed"])
    if key in truth:assert truth[key]==observed
    truth[key]=observed
    groups[row["model"]][row["seed"]].append(row)
assert len(truth)==144
for row in scores:
    values=[]
    for seed,data in groups[row["model"]].items():
        assert len(data)==144 and len({(d["date"],d["region"]) for d in data})==144
        observed=np.array([float(d["observed"]) for d in data])
        pred=np.array([float(d["prediction"]) for d in data])
        assert np.isfinite(pred).all() and (pred>=0).all()
        mu=np.maximum(pred,1e-8);positive=observed>0
        dev=mu-observed;dev[positive]+=observed[positive]*np.log(observed[positive]/mu[positive])
        values.append([np.abs(pred-observed).mean(),np.sqrt(((pred-observed)**2).mean()),2*dev.mean()])
    assert len(values)==int(row["seeds"])
    assert np.allclose(np.mean(values,axis=0),[float(row[k]) for k in ("MAE","RMSE","Poisson_deviance")],atol=1e-9)
manifest=json.loads((out/"neural_manifest.json").read_text())
assert manifest["all_training_features_future_invariant"]
assert len(manifest["records"])==10
assert hashlib.sha256((out/"code/fixed_deep_architectures.py").read_bytes()).hexdigest()==manifest["architecture_sha256"]
assert hashlib.sha256((out/"code/graph_wavenet_model.py").read_bytes()).hexdigest()==manifest["gwn_sha256"]
for record in manifest["records"]:
    assert 1<=record["selected_epoch"]<=record["epochs_run"]<=180
    assert record["train_targets"]==36 and record["validation_targets"]==12 and record["test_targets"]==12
    checkpoint=out/"neural"/record["model"].replace(" ","_")/str(record["seed"])/"weights.pt"
    assert checkpoint.exists()
selection=rows(out/"PNAR_validation_selection.csv")
chosen=[r for r in selection if r["selected"]=="TRUE"]
assert len(chosen)==1 and float(chosen[0]["validation_NLPD"])==min(float(r["validation_NLPD"]) for r in selection)
audit=dict(passed=True,common_test_cells=144,score_rows=8,neural_runs=10,
    neural_training_future_invariant=True,PNAR_selected_on_validation_only=True,
    all_point_metrics_independently_recomputed=True)
(out/"output_integrity_audit.json").write_text(json.dumps(audit,indent=2),encoding="utf-8")
paths=[p for p in out.rglob("*") if p.is_file() and p.name!="manifest_sha256.json"]
external=root/"results/gls_lags_1_3_12_chi5_20261211/B_chi5"
hashes={str(p.relative_to(out)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
references={str(external/name):hashlib.sha256((external/name).read_bytes()).hexdigest()
    for name in ("fit.rds","plan.rds","diagnostics_globals.csv")}
(out/"manifest_sha256.json").write_text(json.dumps(dict(files=hashes,referenced_GLS_artifacts=references),indent=2),encoding="utf-8")
print(json.dumps(audit))
