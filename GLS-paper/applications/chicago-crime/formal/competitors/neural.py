"""Fixed five-seed STGCN and Graph WaveNet full panel, with chronological selection."""
from pathlib import Path
import importlib.util
import sys
import json
import copy
import time
import hashlib
import random
import numpy as np
import torch
from torch import nn

ROOT=Path(sys.argv[1])
OUT=Path(sys.argv[2])
smoke=len(sys.argv)>3 and sys.argv[3]=="smoke"
code=ROOT/"pilot/benchmark_discount090_099/code"
SOURCE=code/"fixed_deep_architectures.py"
spec=importlib.util.spec_from_file_location("fixed_deep_benchmarks",SOURCE)
module=importlib.util.module_from_spec(spec);sys.modules[spec.name]=module;spec.loader.exec_module(module)
module.AUTHOR_GWN_MODEL=code/"graph_wavenet_model.py"
GraphWaveNet=module.load_graph_wavenet_class()
torch.set_num_threads(int(sys.argv[4]))
torch.use_deterministic_algorithms(True)
read=lambda name:np.loadtxt(Path(sys.argv[5])/name,delimiter=",",ndmin=2).astype(np.float32)
y,pre,q,preq,a=(read(name) for name in ("Y.csv","pre_history.csv","Q.csv","pre_Q.csv","A.csv"))
design=json.loads((OUT/"design.json").read_text())
assert y.shape==(60,552) and pre.shape==(12,552) and a.shape==(552,552)

def samples(counts):
    center=counts[:36].mean(0);scale=counts[:36].std(0,ddof=1)
    scale[scale<1e-6]=1
    history=np.vstack([pre,counts]);calendar=np.vstack([preq,q])
    standardized=(history-center)/scale
    # Count history, calendar history, and the known target-month calendar.
    x=np.empty((60,7,552,12),np.float32)
    for t in range(60):
        idx=np.arange(t,t+12)
        assert idx.max()<12+t
        x[t,0]=standardized[idx].T
        for j in range(3):
            x[t,1+j]=np.broadcast_to(calendar[idx,j],(552,12))
            x[t,4+j]=q[t,j]
    return x,(counts-center)/scale,center,scale
x,z,center,scale=samples(y)
modified=y.copy();modified[36:]=999
check,_,check_center,check_scale=samples(modified)
assert np.array_equal(x[:36],check[:36]) and np.array_equal(center,check_center) and np.array_equal(scale,check_scale)
xt=torch.from_numpy(x);zt=torch.from_numpy(z)
train=np.arange(36);validation=np.arange(36,48);test=np.arange(48,60)
def row_normalize(v):
    total=v.sum(1,keepdims=True)
    return np.divide(v,total,out=np.zeros_like(v),where=total>0)
supports=[torch.from_numpy(row_normalize(a).T.copy()),torch.from_numpy(row_normalize(a.T).T.copy())]
cheb=module.make_chebyshev_supports(a)
for label in ("STGCN","Graph WaveNet"):
    for seed in design["neural_seeds"]:
        seed=int(seed)
        random.seed(seed);np.random.seed(seed);torch.manual_seed(seed)
        rng=np.random.default_rng(seed)
        dest=OUT/"neural"/label.replace(" ","_")/str(seed)
        dest.mkdir(parents=True,exist_ok=True)
        if (dest/"done").exists():
            assert all((dest/name).is_file() for name in ("metadata.json","weights.pt","test_mean.csv","validation_mean.csv"))
            continue
        if label=="STGCN":model=module.STGCN(7,cheb,12,.30)
        else:model=GraphWaveNet(device=torch.device("cpu"),num_nodes=552,dropout=.30,
            supports=supports,gcn_bool=True,addaptadj=True,in_dim=7,out_dim=1,
            residual_channels=32,dilation_channels=32,skip_channels=256,end_channels=512,blocks=4,layers=2)
        optimizer=torch.optim.Adam(model.parameters(),lr=.001,weight_decay=.0001)
        parameters=sum(p.numel() for p in model.parameters() if p.requires_grad)
        def forward(rows):return model(xt[rows])[:,0,:,-1]
        @torch.no_grad()
        def forecast(rows):
            model.eval()
            return np.maximum(1e-6,forward(rows).numpy()*scale+center)
        best=float("inf");best_epoch=0;history=[];start=time.perf_counter()
        for epoch in range(1,2 if smoke else 181):
            model.train();order=rng.permutation(train)
            optimizer.zero_grad(set_to_none=True)
            loss=nn.functional.l1_loss(forward(order),zt[order])
            if not torch.isfinite(loss):raise FloatingPointError("Nonfinite training loss")
            loss.backward();nn.utils.clip_grad_norm_(model.parameters(),5.0);optimizer.step()
            val_mae=float(np.abs(forecast(validation)-y[validation]).mean())
            history.append(dict(epoch=epoch,training_loss=float(loss.detach()),validation_MAE=val_mae))
            if val_mae<best-1e-4:
                best=val_mae;best_epoch=epoch;best_state=copy.deepcopy(model.state_dict())
            if epoch==1 or epoch%25==0:print(label,seed,"epoch",epoch,"validation MAE",round(val_mae,5),flush=True)
            if epoch-best_epoch>=24:break
        model.load_state_dict(best_state)
        elapsed=time.perf_counter()-start
        # First access to test outcomes for scoring happens after checkpoint selection.
        val_pred=forecast(validation);test_pred=forecast(test)
        assert test_pred.shape==(12,552) and np.isfinite(test_pred).all()
        np.savetxt(dest/"test_mean.csv",test_pred,delimiter=",")
        np.savetxt(dest/"validation_mean.csv",val_pred,delimiter=",")
        torch.save(best_state,dest/"weights.pt")
        record=dict(model=label,seed=seed,selected_epoch=best_epoch,epochs_run=epoch,
            validation_MAE=best,fit_seconds=elapsed,parameters=parameters,point_forecast_only=True,
            train_targets=36,validation_targets=12,test_targets=12,history=12,input_channels=7,
            training_loss="MAE of train-standardized counts",forecast_floor=1e-6,
            history_features="12 counts, 12 historical calendars, known target calendar",
            test_MAE=float(np.abs(test_pred-y[test]).mean()),
            test_RMSE=float(np.sqrt(np.mean((test_pred-y[test])**2))))
        (dest/"metadata.json").write_text(json.dumps(record,indent=2),encoding="utf-8")
        (dest/"training_history.json").write_text(json.dumps(history,indent=2),encoding="utf-8")
        (dest/"done").write_text("ok")
        print("COMPLETE",label,seed,"test MAE",record["test_MAE"],"seconds",elapsed,flush=True)
manifest=dict(python=sys.version,torch=torch.__version__,numpy=np.__version__,
    architecture_source=str(SOURCE),architecture_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
    gwn_source=str(module.AUTHOR_GWN_MODEL),gwn_sha256=hashlib.sha256(module.AUTHOR_GWN_MODEL.read_bytes()).hexdigest(),
    threads=torch.get_num_threads(),seeds=design["neural_seeds"],all_training_features_future_invariant=True)
(OUT/"neural_manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
(OUT/"NEURAL_COMPLETE").write_text("COMPLETE")
