"""Evaluate saved WaveNet checkpoints without revealing observations inside forecast paths."""
import csv
import importlib.util
import json
import sys
from pathlib import Path
import numpy as np
import torch

root, model_path = map(Path,sys.argv[1:3])
short = root/"2026-12-01-divvy-short-rolling"
def load(name,path):
    spec = importlib.util.spec_from_file_location(name,path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod
f = load("trainer",root/"2026-12-01-divvy-consistency/wavenet/fit.py")
adapter = load("adapter",f.ADAPTER)
torch.set_num_threads(1)
series = json.loads((f.ARCHIVE/"manifest.json").read_text())["series"]
dates,y = f.read_panel(1448,series)
_,q = f.calendar(dates)
a = np.loadtxt(f.PANEL/"A.csv",delimiter=",").astype("float32")
center,scale = y[:720].mean(0),y[:720].std(0)
scale[scale==0]=1
z = (y-center)/scale
for folder in sorted(short.glob("*-2026090?")):
    cfg = json.loads((folder/"selection.json").read_text())
    lags = cfg["count_lags"]
    net = f.make_model(adapter,model_path,a,20)
    net.load_state_dict(torch.load(folder/"april-selected.pt",weights_only=True))
    net.eval()
    with (folder/"horizons.csv").open("w") as fp, torch.no_grad():
        w = csv.writer(fp)
        w.writerow(["first","horizon","mae"])
        for month in [5,6]:
            starts=np.array([i for i,d in enumerate(dates) if d.month==month and d.weekday()<5])
            last=max(i for i,d in enumerate(dates) if d.month==month)
            losses=np.zeros((len(starts),8))
            for i in range(0,len(starts),16):
                origins=starts[i:i+16]
                prev=None
                for h in range(8):
                    t=origins+h
                    valid=t<=last
                    t=t[valid]
                    if not len(t): break
                    values=[]
                    for lag in lags:
                        if h<lag:
                            values.append(z[t-lag])
                        else:
                            assert lag==1
                            values.append(prev[:len(t)])
                    count=np.stack(values,axis=-1)[:,None]
                    clock=np.broadcast_to(q[t,:,None,None],(len(t),19,24,len(lags)))
                    inp=torch.from_numpy(np.concatenate([count,clock],axis=1))
                    pred=np.maximum(1e-6,center+scale*net(inp)[:,0,:,-1].numpy())
                    prev=(pred-center)/scale
                    losses[i:i+len(t),h]=abs(pred.astype(float)-y[t]).mean(1)
            for h in [1,3,8]:
                for idx in np.flatnonzero(starts+h-1<=last):
                    w.writerow([starts[idx]+1,h,losses[idx,:h].mean()])
