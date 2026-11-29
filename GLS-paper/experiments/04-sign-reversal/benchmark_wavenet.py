"""Train the published Graph WaveNet for one-step prediction on frozen panels."""
import argparse
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import tempfile
import time
import urllib.request

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
import numpy as np
import torch


def load_adapter(path):
    spec = importlib.util.spec_from_file_location("study_gwn_adapter", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cache_model(path, adapter):
    if path.exists():
        if digest(path) != adapter.MODEL_SHA256:
            raise ValueError(f"Cached Graph WaveNet source has an unexpected SHA-256: {path}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    url = f"https://raw.githubusercontent.com/nnzhan/Graph-WaveNet/{adapter.COMMIT}/model.py"
    with urllib.request.urlopen(url, timeout=120) as response:
        body = response.read()
    if hashlib.sha256(body).hexdigest() != adapter.MODEL_SHA256:
        raise ValueError(f"Graph WaveNet download failed SHA-256 verification: {url}")
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        temp = Path(handle.name)
    try:
        temp.write_bytes(body)
        os.replace(temp, path)
    finally:
        temp.unlink(missing_ok=True)


def save_checkpoint(checkpoint, path):
    temp = path.with_suffix(".tmp")
    torch.save(checkpoint, temp)
    temp.replace(path)


def run(panel, adapter, model_source, device, seed):
    out = panel / "methods" / "graph-wavenet"
    inputs = out / "input"
    y = np.loadtxt(inputs / "Y.csv", delimiter=",", dtype=np.float32)
    a = np.loadtxt(inputs / "A.csv", delimiter=",", dtype=np.float32)
    if y.shape != (450, 30) or not np.array_equal(a, 1 - np.eye(30)):
        raise ValueError("Expected 450 times, 30 series and a complete neutral graph")
    train, valid_end, epochs, batch = 300, 375, 200, 16
    history = adapter.HISTORY
    ident = dict(Y_sha256=digest(inputs / "Y.csv"), A_sha256=digest(inputs / "A.csv"),
                 seed=seed, upstream=adapter.COMMIT, upstream_sha256=digest(model_source),
                 adapter_sha256=digest(Path(adapter.__file__)), script_sha256=digest(Path(__file__)),
                 epochs=epochs, device=device.type, torch=str(torch.__version__), numpy=np.__version__)
    meta = out / "model.json"
    if meta.exists():
        old = json.loads(meta.read_text())["identity"]
        if old != ident:
            raise ValueError(f"Saved Graph WaveNet settings differ for {panel}")
        if all((out / filename).exists() for filename in
               ("weights.pt", "validation-mean.csv", "test-mean.csv", "metrics.csv")):
            return
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    supports = [torch.from_numpy(t / t.sum(axis=1, keepdims=True)) for t in (a.T, a)]
    model = adapter.upstream_network(model_source, y.shape[1], 1, supports, False)
    center, scale = y[:train].mean(axis=0), y[:train].std(axis=0)
    scale[scale == 0] = 1
    scaled = (y - center) / scale
    # Pre-assemble the same contiguous 12-bin, observed-only windows as the original adapter.
    # Window indexed by i ends just before row i+12 (zero-based).
    windows = np.lib.stride_tricks.sliding_window_view(scaled, history, axis=0)[:-1]
    x = torch.from_numpy(np.ascontiguousarray(windows[:, None, :, :]))
    model.eval()
    with torch.no_grad():
        cpu_probe = model(x[:batch])[:, 0, :, -1].numpy()
    model = model.to(device)
    model.supports = [t.to(device) for t in supports]
    x = x.to(device)
    target = torch.from_numpy(scaled).to(device)
    with torch.no_grad():
        probe = model(x[:batch])[:, 0, :, -1].cpu().numpy()
    np.testing.assert_allclose(probe, cpu_probe, rtol=2e-5, atol=3e-6)
    optimizer = torch.optim.Adam(model.parameters(), lr=.001, weight_decay=.0001)

    def forecast(start, end):
        model.eval()
        with torch.no_grad():
            parts = [model(x[i-history:min(end, i+batch)-history])[:, 0, :, -1]
                     for i in range(start, end, batch)]
            z = torch.cat(parts).cpu().numpy()
        return np.maximum(1e-6, center + scale * z)

    checkpoint_path = out / "checkpoint.pt"
    first, history_val, best_state, selected_epoch = 1, [], None, 0
    if checkpoint_path.exists():
        cp = torch.load(checkpoint_path, map_location="cpu", weights_only=False)
        if cp["identity"] != ident:
            raise ValueError("Checkpoint identity mismatch")
        first = cp["epoch"] + 1
        history_val, best_state, selected_epoch = cp["history"], cp["best"], cp["selected"]
        model.load_state_dict(cp["state"])
        optimizer.load_state_dict(cp["optimizer"])
        torch.set_rng_state(cp["cpu_rng"])
        if device.type == "cuda":
            torch.cuda.set_rng_state(cp["device_rng"], device)
        rng.bit_generator.state = cp["numpy_rng"]
        del cp
    start_time = time.monotonic()
    for epoch in range(first, epochs + 1):
        model.train()
        order = rng.permutation(np.arange(history, train))
        for i in range(0, len(order), batch):
            rows = torch.as_tensor(order[i:i+batch], device=device)
            optimizer.zero_grad()
            z = model(x[rows-history])[:, 0, :, -1]
            loss = torch.nn.functional.l1_loss(z, target[rows])
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.)
            optimizer.step()
        val = forecast(train, valid_end)
        score = float(np.abs(val - y[train:valid_end]).mean())
        if not np.isfinite(score):
            raise FloatingPointError("Non-finite Graph WaveNet validation MAE")
        if not history_val or score < min(history_val):
            best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            selected_epoch = epoch
        history_val.append(score)
        if epoch == 1 or epoch % 10 == 0:
            print(f"{panel.parent.name} {panel.name} epoch {epoch}/{epochs}, "
                  f"valid MAE {score:.5f}, elapsed {time.monotonic()-start_time:.1f}s", flush=True)
        if epoch % 10 == 0:
            save_checkpoint(dict(epoch=epoch, identity=ident, state=model.state_dict(),
                                 optimizer=optimizer.state_dict(), best=best_state, selected=selected_epoch,
                                 history=history_val, cpu_rng=torch.get_rng_state(),
                                 device_rng=torch.cuda.get_rng_state(device) if device.type == "cuda" else None,
                                 numpy_rng=rng.bit_generator.state), checkpoint_path)
    model.load_state_dict(best_state)
    val, fc = forecast(train, valid_end), forecast(valid_end, len(y))
    np.testing.assert_allclose(np.abs(val - y[train:valid_end]).mean(), min(history_val), rtol=2e-6)
    observed = y[valid_end:].astype(float)
    mean = fc.astype(float)
    dev = 2 * (mean - observed)
    positive = observed > 0
    dev[positive] += 2 * observed[positive] * np.log(observed[positive] / mean[positive])
    for filename, data in (("test-mean.csv", fc), ("validation-mean.csv", val)):
        np.savetxt(out / filename, data, delimiter=",", fmt="%.9g")
    with (out / "metrics.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(("method", "mae", "deviance", "test_cells"))
        writer.writerow(("graph-wavenet", np.abs(mean-observed).mean(), dev.mean(), observed.size))
    save_checkpoint(best_state, out / "weights.pt")
    metadata = dict(identity=ident, selected_epoch=selected_epoch, validation_mae=history_val,
                    history=history, train=train, validation=valid_end-train, test=len(y)-valid_end,
                    batch=batch, training_loss="MAE on train-standardized counts",
                    supports="complete row-normalized forward and reverse plus learned adaptive support",
                    gpu_cpu_probe_max_abs=float(np.abs(probe-cpu_probe).max()))
    meta.write_text(json.dumps(metadata, indent=2))
    checkpoint_path.unlink(missing_ok=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panels", nargs="+", type=Path)
    parser.add_argument("--adapter", type=Path, required=True)
    parser.add_argument("--model", type=Path, required=True,
                        help="Pinned model.py or an output cache path for its initial download")
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cuda")
    parser.add_argument("--seed", type=int, default=247001,
                        help="Use the same fit seed across paired signal strengths")
    args = parser.parse_args()
    adapter = load_adapter(args.adapter.resolve())
    cache_model(args.model, adapter)
    torch.set_num_threads(1)
    torch.backends.cuda.matmul.allow_tf32 = False
    torch.backends.cudnn.allow_tf32 = False
    torch.use_deterministic_algorithms(True)
    for p in args.panels:
        run(p.resolve(), adapter, args.model.resolve(), torch.device(args.device), args.seed)
