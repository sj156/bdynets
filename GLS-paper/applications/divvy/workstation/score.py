from pathlib import Path
import json
import sys
from zipfile import ZipFile
import numpy as np
import pandas as pd

out=Path(sys.argv[1])
with ZipFile(Path(__file__).with_name("divvy-summer-common-inputs.zip")) as z:
    obs=pd.read_csv(z.open("evaluation.csv"))
    ids=pd.read_csv(z.open("edges.csv")).Edge.to_list()
ts=obs.timestamp.unique()
assert len(ts)==168 and np.array_equal(obs.edge,np.tile(ids,168))
assert np.array_equal(obs.timestamp,np.repeat(ts,24))
y=obs.observed.to_numpy().reshape(168,24)
seeds=json.loads((out/"configuration.json").read_text())["seeds"]
rows=[]
for arm in ["reference","no_recent"]:
    folder=out/arm
    files=[("GLSS",0,folder/f"{arm}-glss-1.csv")]
    if json.loads((out/"configuration.json").read_text())["matched_refits"]:
        pieces=[pd.read_csv(folder/f"{arm}-glss-1.csv").iloc[:56]]
        for block in (2,3):
            pieces.append(pd.read_csv(folder/f"block-{block}"/f"{arm}-glss-{block}.csv"))
        path=folder/"matched-refits.csv"
        pd.concat(pieces).to_csv(path,index=False)
        files.append(("GLSS matched refits",0,path))
    if arm=="reference":
        files.extend((m,0,out/"counts"/(m+".csv")) for m in ["PNAR1","PNAR2","Ridge-PNAR2","Threshold-NAR","sa-PGSS"])
    else:
        files.append(("GLSS open-loop",0,folder/"open-loop.csv"))
    for model in (["Graph-WaveNet","STGCN"] if arm=="reference" else ["Graph-WaveNet"]):
        files.extend((model,s,folder/f"{model}-{s}.csv") for s in seeds)
    for model,seed,path in files:
        df=pd.read_csv(path)
        assert list(df.columns)==["timestamp",*ids] and np.array_equal(df.timestamp,ts)
        pred=df[ids].to_numpy()
        assert np.isfinite(pred).all() and (pred>=0).all()
        err=pred-y
        for block,e in enumerate([err,*np.split(err,3)]):
            rows.append([arm,model,seed,block,e.size,np.mean(abs(e)),np.mean(e**2),np.mean(e)])
raw=pd.DataFrame(rows,columns=["arm","model","seed","block","cells","mae","mse","bias"])
raw.to_csv(out/"seed-scores.csv",index=False)
summary=raw.groupby(["arm","model","block","cells"],as_index=False)[["mae","mse","bias"]].mean()
summary["rmse"]=np.sqrt(summary.pop("mse"))
summary.to_csv(out/"august-comparison.csv",index=False)
print(summary[summary.block==0].to_string(index=False))
