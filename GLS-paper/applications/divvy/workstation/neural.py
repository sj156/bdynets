from pathlib import Path
from zipfile import ZipFile
import sys
import numpy as np
import pandas as pd
import torch
root=Path(__file__).resolve().parent
sys.path.insert(0,str(root.parents[2]/"experiments/directed-grid/benchmarks"))
import run_deep_benchmarks as b

modelname=sys.argv[1]
seed=int(sys.argv[2])
arm=sys.argv[3]
smoke=sys.argv[4]=="smoke"
lags={"reference":[1,2,3,4,8,56],"no_recent":[8,56]}[arm]
torch.set_num_threads(1)
with ZipFile(root/"divvy-summer-common-inputs.zip") as z:
    df = pd.concat([pd.read_csv(z.open(s+".csv")) for s in ("training","validation","evaluation")])
    ids = pd.read_csv(z.open("edges.csv")).Edge.to_numpy()
    A = pd.read_csv(z.open("A.csv"),header=None).to_numpy(dtype=np.float32)
times = df.timestamp.unique()
assert np.array_equal(df.edge,np.tile(ids,len(times)))
assert np.array_equal(df.timestamp,np.repeat(times,24))
tr=times<"2026-07-16"
va=(times>="2026-07-16") & (times<"2026-08")
te=times>="2026-08"
Y=df.observed.to_numpy(dtype=np.float32).reshape(-1,24)
def design(train):
    mean,sd=Y[train].mean(0),Y[train].std(0,ddof=1)
    y=(Y-mean)/sd
    x=np.zeros((len(times),15,24,12),dtype=np.float32)
    for k in lags:
        values=(df[f"lag_{k}"].to_numpy(dtype=np.float32).reshape(-1,24)-mean)/sd
        if k==56: x[:,1,:,-1]=values
        else: x[:,0,:,-k]=values
    slot=df.slot_0_to_7.to_numpy()[::24]
    dow=df.weekday_iso.to_numpy()[::24]-1
    calendar=np.column_stack((np.eye(8)[slot],np.eye(5)[dow]))
    x[:,2:,:,:]=calendar[:,:,None,None]
    return x,y,mean,sd
supports=[torch.from_numpy(b.row_normalize(a).T.copy()).float() for a in [A,A.T]]
device=torch.device("cpu")
def run(train, predict, epochs, tune):
    x,y,mean,sd=design(train)
    b.set_seed(seed)
    if modelname=="STGCN":
        model=b.STGCN(x.shape[1],b.make_chebyshev_supports(A,3),12,.3)
    else:
        model=b.load_graph_wavenet_class()(device,24,in_dim=x.shape[1],out_dim=1,supports=supports)
    opt=torch.optim.Adam(model.parameters(),lr=.001,weight_decay=.0001)
    loader=b.make_loader(x,y,train,32,True,seed)
    evaluate=b.make_loader(x,y,predict,32,False,seed)
    loss=[]
    for epoch in range(epochs):
        model.train()
        for xb,yb in loader:
            opt.zero_grad()
            pred=model(xb)[:,0,:,-1]
            (pred-yb).abs().mean().backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(),5.)
            opt.step()
        if tune:
            mu=np.maximum(0,b.predict_standardized(model,evaluate,device)*sd+mean)
            loss.append(np.abs(mu-Y[predict]).mean())
    if tune: return int(np.argmin(loss))+1
    return np.maximum(0,b.predict_standardized(model,evaluate,device)*sd+mean)
epochs=run(tr,va,1 if smoke else 35,True)
print(modelname,seed,epochs,flush=True)
result=[]
for start,end in [("2026-08-03","2026-08-12"),("2026-08-12","2026-08-21"),("2026-08-21","2026-09")]:
    block=(times>=start)&(times<end)
    mu=run(times<start,block,epochs,False)
    out=pd.DataFrame(mu,columns=ids)
    out.insert(0,"timestamp",times[block]); result.append(out)
    print(start,len(out),flush=True)
pd.concat(result).to_csv(f"{modelname}-{seed}.csv",index=False)
