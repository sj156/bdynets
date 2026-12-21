"""PeMS Graph WaveNet and STGCN with masked losses and automatic CUDA or CPU selection."""
from __future__ import annotations

import argparse
from dataclasses import replace
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import time

import numpy as np
import pandas as pd
import torch

os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
HERE = Path(__file__).resolve().parent
DEFAULT_ENGINE = HERE / "run_deep_benchmarks.py"
METHODS = {"stgcn": ("STGCN", 20260911), "gwn": ("Graph WaveNet", 20270911)}
HISTORY = 12


def load_engine(path):
    spec = importlib.util.spec_from_file_location("simulation1_deep_benchmarks", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def atomic_save(value, path):
    pending = path.with_suffix(".pending")
    torch.save(value, pending)
    os.replace(pending, path)


def read_inputs(folder, device, expected_cells):
    times = pd.read_csv(folder / "split.csv")
    names = (folder / "links.txt").read_text().splitlines()
    features = (folder / "features.txt").read_text().splitlines()
    n, k = len(times), len(names)

    def matrix(key, dims):
        return np.fromfile(folder / (key + ".f32"), dtype="<f4").reshape(dims)

    counts = matrix("counts", (n, k))
    calendar = matrix("calendar", (n, len(features)))
    adjacency = matrix("adjacency", (k, k))
    weights = matrix("weights", (k, k))
    splits = {s: np.flatnonzero(times.split == s) for s in ("train", "validation", "test")}
    assert np.array_equal(np.concatenate(list(splits.values())), np.arange(n))
    assert min(splits["validation"]) >= HISTORY and min(splits["test"]) >= HISTORY
    quality = np.fromfile(folder / "quality.u8", dtype=np.uint8).reshape(n,k).astype(bool)
    raw = matrix("raw_counts", (n,k))
    assert np.isfinite(counts).all() and (counts >= 0).all()
    assert np.array_equal(raw[quality], counts[quality])
    assert quality[splits["test"]].sum() == expected_cells
    valid_train = np.where(quality[splits["train"]], counts[splits["train"]], np.nan)
    mean = np.nanmean(valid_train, axis=0)
    sd = np.nanstd(valid_train, axis=0, ddof=1)
    assert np.isfinite(mean).all()
    sd[~np.isfinite(sd) | (sd < 1e-6)] = 1.0
    splits["train"] = splits["train"][splits["train"] >= HISTORY]
    y = torch.as_tensor((counts - mean) / sd, device=device)
    q = torch.as_tensor(calendar, device=device)
    # unfold is a view. Materialize only the current minibatch.
    past_y = y.unfold(0, HISTORY, 1)
    past_q = q.unfold(0, HISTORY, 1)

    def batch(index):
        rows = index.to(device)
        lag = past_y[rows - HISTORY].unsqueeze(1)
        season = past_q[rows - HISTORY].unsqueeze(2).expand(-1, -1, k, -1)
        return torch.cat((lag, season), dim=1).contiguous(memory_format=torch.channels_last), y[rows]

    return times, names, splits, counts, mean, sd, adjacency, weights, len(features) + 1, batch, quality


def last_skip(layer, values):
    # Only the last temporal position survives the successive skip crops.
    return (values[0][..., -1:],)


def training_device():
    if not torch.cuda.is_available():
        return torch.device("cpu"), False
    # Some PyTorch versions count emulated bfloat16 as supported.
    native_bf16 = torch.cuda.get_device_capability()[0] >= 8 and torch.cuda.is_bf16_supported()
    if native_bf16:
        torch.set_float32_matmul_precision("high")
        torch.backends.cuda.matmul.allow_tf32 = True
        torch.backends.cudnn.allow_tf32 = True
    return torch.device("cuda"), native_bf16


def make_model(engine, key, adjacency, weights, channels, device):
    cfg = engine.Config()
    if key == "stgcn":
        supports = engine.make_chebyshev_supports(adjacency, 3)
        model = engine.STGCN(channels, supports, HISTORY, cfg.dropout)
    else:
        rev = engine.row_normalize(adjacency.T.astype(float)).astype(np.float32)
        supports = [torch.from_numpy(z.T.copy()).to(device) for z in (weights, rev)]
        model = engine.load_graph_wavenet_class()(
            device=device, num_nodes=adjacency.shape[0], supports=supports,
            gcn_bool=True, addaptadj=True, aptinit=None, in_dim=channels, out_dim=1,
            dropout=cfg.dropout, residual_channels=cfg.graph_wavenet_residual_channels,
            dilation_channels=cfg.graph_wavenet_dilation_channels,
            skip_channels=cfg.graph_wavenet_skip_channels, end_channels=cfg.graph_wavenet_end_channels,
            blocks=cfg.graph_wavenet_blocks, layers=cfg.graph_wavenet_layers)
        for layer in model.skip_convs:
            layer.register_forward_pre_hook(last_skip)
    return model.to(device, memory_format=torch.channels_last)


def run(args):
    root = args.directory.resolve()
    method, seed = METHODS[args.model]
    engine = load_engine(args.engine.resolve())
    cfg = engine.Config()
    if args.schedule == "pilot":
        cfg = replace(cfg, max_epochs=45, patience=8)
    elif args.schedule == "smoke":
        cfg = replace(cfg, max_epochs=2, patience=2)
    engine.set_seed(seed)
    torch.set_num_threads(args.threads)
    device, use_bf16 = training_device()
    use_cuda = device.type == "cuda"
    times, names, splits, counts, mean, sd, A, W, channels, batch, quality = read_inputs(
        root / "input", device, 51544 if args.schedule == "full" else 3455)
    model = make_model(engine, args.model, A, W, channels, device)
    optimizer = torch.optim.Adam(model.parameters(), lr=cfg.learning_rate, weight_decay=cfg.weight_decay)
    out = args.output or root / args.model
    out.mkdir(exist_ok=True)
    started = time.perf_counter()
    gen = torch.Generator().manual_seed(seed)
    training = torch.from_numpy(splits["train"])
    epochs = []
    best_loss = float("inf")
    best_epoch = 0
    plan = dict(method=method, seed=seed, device=device.type, torch=torch.__version__,
                device_name=torch.cuda.get_device_name() if use_cuda else "CPU",
                train_mixed_precision="bfloat16" if use_bf16 else None,
                forecast_precision="float32 with TF32 matrix multiplication" if use_bf16 else "float32",
                batch_size=args.batch_size, max_epochs=cfg.max_epochs, patience=cfg.patience,
                history=cfg.history, train_targets=len(training), validation_targets=len(splits["validation"]),
                test_targets=len(splits["test"]), nodes=len(names), input_channels=channels,
                learning_rate=cfg.learning_rate, weight_decay=cfg.weight_decay, dropout=cfg.dropout,
                input_md5=(root / "input/input.md5").read_text().strip(),
                engine_sha256=digest(args.engine), script_sha256=digest(Path(__file__)),
                author_gwn_sha256=digest(engine.AUTHOR_GWN_MODEL), parameters=sum(p.numel() for p in model.parameters()),
                valid_test_cells=int(quality[splits["test"]].sum()),
                normalization="Training valid counts only; historical inputs use frozen causal imputations",
                target_loss="Valid observations only; raw-count masked validation MAE",
                clock="12 retained-record lags; weekends omitted, same one-record timeline as GLS latent states",
                divvy_source_sha256="bd943d7274f5ae95e62a5b07a595fbcd7e82d3fcfb05dd41d014889acea12827")
    if use_cuda:
        torch.cuda.reset_peak_memory_stats()
    checkpoint = out / "latest.pt"
    if not args.profile and checkpoint.exists():
        state = torch.load(checkpoint, map_location="cpu", weights_only=False)
        if state["plan"] != plan:
            raise RuntimeError("Checkpoint device or configuration changed. Use a fresh results directory.")
        optimizer.load_state_dict(state["optimizer"])
        model.load_state_dict(state["model"])
        gen.set_state(state["generator"])
        if use_cuda:
            torch.cuda.set_rng_state(state["cuda_rng"], device=device)
        torch.set_rng_state(state["cpu_rng"])
        epochs, best_epoch, best_loss = state["epochs"], state["best_epoch"], state["best_loss"]
    if not args.profile:
        (out / "plan.json").write_text(json.dumps(plan, indent=2))
    print(json.dumps(plan), flush=True)

    @torch.inference_mode()
    def predict(index):
        model.eval()
        items = []
        for ids in torch.from_numpy(index).split(args.batch_size):
            x, _ = batch(ids)
            items.append(model(x)[:, 0, :, -1].float().cpu().numpy())
        return np.concatenate(items, axis=0) * sd + mean

    for epoch in range(len(epochs) + 1, cfg.max_epochs + 1):
        if epoch - 1 - best_epoch >= cfg.patience:
            break
        begin = time.perf_counter()
        total_loss = 0
        model.train()
        batches = training[torch.randperm(len(training), generator=gen)].split(args.batch_size)
        for i, ids in enumerate(batches):
            x, y = batch(ids)
            optimizer.zero_grad(set_to_none=True)
            with torch.autocast(device.type, dtype=torch.bfloat16, enabled=use_bf16):
                pred = model(x)[:, 0, :, -1]
                valid = torch.as_tensor(quality[ids.numpy()], device=device)
                if not valid.any():
                    continue
                loss = torch.abs(pred-y)[valid].mean()
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
            optimizer.step()
            total_loss += loss.item() * len(ids)
            if args.profile and i == 0:
                prof_start = time.perf_counter()
            if args.profile and i == 3:
                print(json.dumps(dict(seconds_per_batch=(time.perf_counter()-prof_start)/3,
                    batches_per_epoch=len(batches),
                    peak_gib=torch.cuda.max_memory_allocated()/2**30 if use_cuda else None)), flush=True)
                return
        val = predict(splits["validation"])
        val_loss = np.abs(val - counts[splits["validation"]])[quality[splits["validation"]]].mean(dtype=np.float64)
        if not np.isfinite(val_loss):
            raise RuntimeError("Nonfinite validation MAE.")
        if val_loss < best_loss - 1e-4:
            best_loss = float(val_loss)
            best_epoch = epoch
            atomic_save(model.state_dict(), out / "best.pt")
        epochs.append(dict(epoch=epoch, train_l1=total_loss/len(training), val_mae=float(val_loss),
                           seconds=time.perf_counter()-begin))
        atomic_save(dict(plan=plan, model=model.state_dict(), optimizer=optimizer.state_dict(),
                         epochs=epochs, best_epoch=best_epoch, best_loss=best_loss,
                         generator=gen.get_state(), cpu_rng=torch.get_rng_state(),
                         cuda_rng=torch.cuda.get_rng_state() if use_cuda else None), checkpoint)
        pd.DataFrame(epochs).to_csv(out / "training.csv", index=False)
        print(f"{method} epoch {epoch} validation MAE {val_loss:.6f}, best {best_epoch}; "
              f"{epochs[-1]['seconds']:.1f} s", flush=True)
    model.load_state_dict(torch.load(out / "best.pt", map_location=device, weights_only=True))
    rates = np.maximum(predict(splits["test"]), 1e-6)
    if not np.all(np.isfinite(rates)):
        raise RuntimeError("Nonfinite test rates.")
    csv_path = out / "test_rates.csv.gz"
    pred = pd.DataFrame(rates, columns=names)
    pred.insert(0, "row", times.loc[splits["test"], "row"].to_numpy())
    pending = out / "rates.pending"
    pred.to_csv(pending, compression="gzip", index=False)
    os.replace(pending, csv_path)
    (out / "complete.json").write_text(json.dumps(dict(**plan, best_epoch=best_epoch,
        best_val_mae=best_loss, trained_epochs=len(epochs), training_seconds=sum(x["seconds"] for x in epochs),
        forecast_sha256=digest(csv_path)), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("model", choices=METHODS)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--engine", type=Path, default=DEFAULT_ENGINE)
    parser.add_argument("--batch-size", type=int, default=64)
    parser.add_argument("--schedule", choices=("full", "pilot", "smoke"), default="full")
    parser.add_argument("--threads", type=int, default=4)
    parser.add_argument("--profile", action="store_true")
    run(parser.parse_args())
