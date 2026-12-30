"""CPU-only matched neural forecasts. The test outcomes never enter this program."""
import csv
import hashlib
import json
from pathlib import Path
import platform
import sys
import time

import numpy as np
import torch
import architectures as arch


def save_row(path, row):
    with path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=row.keys())
        writer.writeheader()
        writer.writerow(row)


def main():
    start = time.monotonic()
    output, method, profile, app, seed, threads, nv, ntest, history, lags = sys.argv[1:]
    work = Path(output)
    seed, threads, nv, ntest, history = map(int, (seed, threads, nv, ntest, history))
    lags = tuple(int(h) for h in lags.split(","))
    torch.set_num_threads(threads)
    torch.set_num_interop_threads(1)
    paths = [Path(__file__).with_name(s) for s in ("architectures.py","gwn.py","engine.R","train.py")]

    def matrix(name):
        f = work / (name + ".csv")
        paths.append(f)
        v = np.loadtxt(f, delimiter=",", ndmin=2)
        if not np.all(np.isfinite(v)):
            raise ValueError(f"Nonfinite {name}")
        return v

    ytrain = matrix("train")
    quality = matrix("quality").astype(bool)
    ntrain, k = ytrain.shape
    nfit, nrow = ntrain - nv, ntrain + ntest
    A = matrix("A").astype(np.float32)
    Q = matrix("Q")
    hist = matrix("history") if history else None
    raw = {h: np.log1p(matrix("lag" + str(h))) for h in lags}
    if (nfit < 2 or quality.shape != ytrain.shape or not quality[nfit:].any()
            or A.shape != (k, k) or Q.shape[0] != nrow
            or any(v.shape != (nrow, k) for v in raw.values())
            or (history and hist.shape != (nrow, k))):
        raise ValueError("Incompatible dimensions")
    epoch_cap = {"smoke": 2, "pilot": 15, "full": 180}[profile]
    patience = 24 if profile == "full" else 8
    batch = {"divvy": 32, "pems": 64, "chicago": ntrain}[app]
    if method != "mlp":
        batch = min(batch, max(1, (1536 if app == "pems" else 5184) // k))
    print(app, method, profile, "cpu threads", threads, "seed", seed,
          "train", ntrain, "test", ntest, "nodes", k, "batch", batch, flush=True)

    def features(n):
        values = []
        for v in raw.values():
            sd = v[:n].std(axis=0, ddof=1)
            z = (v - v[:n].mean(axis=0)) / np.where(sd < 1e-8, 1., sd)
            z[:, sd < 1e-8] = 0.
            values.append(z)
        # R supplied history uses the outer training mean. Recenter on the inner fit.
        hx = hist - hist[:n].mean() if history and n == nfit else hist
        if method == "mlp":
            values.extend(np.broadcast_to(col[:, None], (nrow, k)) for col in Q.T)
            if history:
                values.append(hx)
            return torch.from_numpy(np.stack(values, -1).astype(np.float32))
        channels = 1 + sum(h > 12 for h in lags)
        X = np.zeros((nrow, channels + Q.shape[1] + history, k, 12), dtype=np.float32)
        long_channel = 1
        for h, v in zip(lags, values):
            if h > 12:
                X[:, long_channel, :, -1] = v
                long_channel += 1
            else:
                X[:, 0, :, -h] = v
        X[:, channels:channels + Q.shape[1], :, :] = Q[:, :, None, None]
        if history:
            X[:, -1, :, :] = hx[:, :, None]
        return torch.from_numpy(X).contiguous(memory_format=torch.channels_last)

    def fit(n, target, epochs, tuning):
        arch.set_seed(seed)
        rng = np.random.default_rng(seed)
        center = ytrain[:n].mean(axis=0)
        scale = ytrain[:n].std(axis=0, ddof=1)
        scale[scale < 1e-6] = 1.
        y = torch.from_numpy(((ytrain[:n] - center) / scale).astype(np.float32))
        x = features(n)
        net, revision = arch.build(method, x.shape[-1 if method == "mlp" else 1], A)
        if method != "mlp":
            net = net.to(memory_format=torch.channels_last)
        opt = torch.optim.Adam(net.parameters(), lr=.001, weight_decay=.0001)

        def batches(rows):
            for i in range(0, len(rows), batch):
                yield rows[i:i+batch]

        def predict(rows):
            if method == "mlp":
                return net(x[rows]).squeeze(-1)
            return net(x[rows].contiguous(memory_format=torch.channels_last))[:, 0, :, -1]

        def evaluate():
            net.eval()
            with torch.no_grad():
                z = np.vstack([predict(r).numpy() for r in batches(target)])
            point = np.maximum(0., z * scale + center)
            if not np.all(np.isfinite(point)):
                raise FloatingPointError("Nonfinite predictions")
            return point

        curve = []
        for epoch in range(epochs):
            net.train()
            for rows in batches(rng.permutation(n)):
                opt.zero_grad()
                err = (predict(rows) - y[rows]).abs().mean()
                err.backward()
                torch.nn.utils.clip_grad_norm_(net.parameters(), 5., error_if_nonfinite=True)
                opt.step()
            if tuning:
                val = np.abs(evaluate() - ytrain[target])[quality[target]].mean()
                curve.append(float(val))
                print("validation", epoch + 1, float(val), flush=True)
                if epoch - np.argmin(curve) >= patience:
                    break
            elif epoch % 5 == 0 or epoch + 1 == epochs:
                print("refit", epoch + 1, "/", epochs, flush=True)
        if tuning:
            return curve
        torch.save(net.state_dict(), work / "weights.pt")
        return evaluate(), revision

    curve = fit(nfit, np.arange(nfit, ntrain), epoch_cap, True)
    best = int(np.argmin(curve)) + 1
    pred, revision = fit(ntrain, np.arange(ntrain, nrow), best, False)
    if pred.shape != (ntest, k):
        raise ValueError("Wrong prediction shape")
    np.savetxt(work / "pred.csv", pred, delimiter=",", fmt="%.17g")
    meta = dict(epoch=best, epoch_cap=epoch_cap, epochs_run=len(curve), patience=patience,
                validation_mae=curve[best-1], batch_size=batch, ntrain=ntrain, nvalidation=nv,
                device="cpu", threads=threads, torch_version=str(torch.__version__),
                numpy_version=np.__version__, python_version=platform.python_version(),
                upstream=revision, elapsed_neural=time.monotonic()-start)
    save_row(work / "metadata.csv", meta)
    paths.extend([work/"weights.pt", work/"pred.csv"])
    hashes = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    manifest = dict(method=method, app=app, profile=profile, seed=seed, lags=lags, history=history,
                    validation=curve, metadata=meta, sha256=hashes)
    (work / "fit.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("finished", method, best, flush=True)


if __name__ == "__main__":
    main()
