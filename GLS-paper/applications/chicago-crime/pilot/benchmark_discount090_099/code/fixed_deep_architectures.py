#!/usr/bin/env python3
"""Run portable STGCN and Graph WaveNet benchmarks on a saved realization.

The script reads the chronological split exported by the BDCN experiment.
Only the validation block controls early stopping.  The test block is evaluated
once after restoring the validation-selected checkpoint.  Both networks make
rolling one-step-ahead point forecasts from the previous 12 observations.

STGCN is a PyTorch translation of the two-block TensorFlow-1 author code at
VeritasYin/STGCN_IJCAI-18.  Graph WaveNet imports the author model definition
at nnzhan/Graph-WaveNet with the documented Conv1d-to-Conv2d compatibility fix.
"""

from __future__ import annotations

import argparse
import copy
import importlib.util
import json
import math
import os
import random
import time
from dataclasses import asdict, dataclass
from pathlib import Path

try:
    import numpy as np
    import pandas as pd
    import torch
    import torch.nn as nn
    from torch.utils.data import DataLoader, TensorDataset
except ModuleNotFoundError as exc:
    raise SystemExit(
        "Missing Python benchmark dependencies. From the project directory run "
        "`python3 -m venv .venv`, activate it, and run "
        "`python -m pip install -r requirements.txt`."
    ) from exc


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RESULT_DIR = ROOT / "output" / "full"
DATA_DIR = RESULT_DIR / "benchmark_data"
OUTPUT_DIR = RESULT_DIR / "deep_benchmarks"
AUTHOR_GWN_MODEL = HERE / "external" / "Graph-WaveNet" / "model.py"


@dataclass(frozen=True)
class Config:
    history: int = 12
    batch_size: int = 64
    max_epochs: int = 180
    patience: int = 24
    learning_rate: float = 1e-3
    weight_decay: float = 1e-4
    dropout: float = 0.30
    seed: int = 20260911
    train_end: int = 1200
    validation_end: int = 1500
    total: int = 1800
    graph_wavenet_blocks: int = 4
    graph_wavenet_layers: int = 2
    graph_wavenet_residual_channels: int = 32
    graph_wavenet_dilation_channels: int = 32
    graph_wavenet_skip_channels: int = 256
    graph_wavenet_end_channels: int = 512


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--result-dir", type=Path, default=RESULT_DIR,
                        help="Experiment output directory containing benchmark_data.")
    parser.add_argument("--models", nargs="+", default=["STGCN", "Graph WaveNet"],
                        choices=["STGCN", "Graph WaveNet"])
    parser.add_argument("--signals", nargs="+", type=float, default=[0.0, 0.1, 0.15])
    parser.add_argument("--epochs", type=int, default=Config.max_epochs)
    parser.add_argument("--patience", type=int, default=Config.patience)
    parser.add_argument("--device", default="cpu", choices=["cpu", "cuda", "mps"])
    parser.add_argument("--quick", action="store_true",
                        help="Integration check only; not for paper results.")
    return parser.parse_args()


def set_seed(seed: int) -> None:
    random.seed(seed)
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.use_deterministic_algorithms(True, warn_only=True)


def row_normalize(matrix: np.ndarray) -> np.ndarray:
    denom = matrix.sum(axis=1, keepdims=True)
    return np.divide(matrix, denom, out=np.zeros_like(matrix), where=denom > 0)


def make_chebyshev_supports(adjacency_target_source: np.ndarray, order: int = 3) -> np.ndarray:
    # The spectral STGCN construction requires an undirected operator.  We
    # symmetrize the physical edge graph, add self loops, and normalize it.
    adjacency = ((adjacency_target_source + adjacency_target_source.T) > 0).astype(float)
    adjacency += np.eye(adjacency.shape[0])
    degree = adjacency.sum(axis=1)
    inv_sqrt = np.divide(1.0, np.sqrt(degree), out=np.zeros_like(degree), where=degree > 0)
    support = inv_sqrt[:, None] * adjacency * inv_sqrt[None, :]
    polynomials = [np.eye(adjacency.shape[0]), support]
    for _ in range(2, order):
        polynomials.append(2 * support @ polynomials[-1] - polynomials[-2])
    return np.stack(polynomials[:order]).astype(np.float32)


class TemporalGLU(nn.Module):
    def __init__(self, channels_in: int, channels_out: int, kernel: int = 3):
        super().__init__()
        self.kernel = kernel
        self.conv = nn.Conv2d(channels_in, 2 * channels_out, (1, kernel))
        self.residual = (
            nn.Identity()
            if channels_in == channels_out
            else nn.Conv2d(channels_in, channels_out, (1, 1))
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        residual = self.residual(x)[..., self.kernel - 1 :]
        left, gate = self.conv(x).chunk(2, dim=1)
        return (left + residual) * torch.sigmoid(gate)


class ChebyshevGraphConv(nn.Module):
    def __init__(self, channels_in: int, channels_out: int, supports: np.ndarray):
        super().__init__()
        self.register_buffer("supports", torch.as_tensor(supports))
        self.weight = nn.Parameter(
            torch.empty(supports.shape[0], channels_in, channels_out)
        )
        self.bias = nn.Parameter(torch.zeros(channels_out))
        nn.init.xavier_uniform_(self.weight)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        out = 0.0
        for k in range(self.supports.shape[0]):
            propagated = torch.einsum("nm,bcmt->bcnt", self.supports[k], x)
            out = out + torch.einsum("bcnt,co->bont", propagated, self.weight[k])
        return out + self.bias.view(1, -1, 1, 1)


class STConvBlock(nn.Module):
    def __init__(self, channels_in: int, temporal_channels: int,
                 channels_out: int, supports: np.ndarray, dropout: float):
        super().__init__()
        self.temporal_in = TemporalGLU(channels_in, temporal_channels, 3)
        self.graph = ChebyshevGraphConv(temporal_channels, temporal_channels, supports)
        self.temporal_out = TemporalGLU(temporal_channels, channels_out, 3)
        self.norm = nn.BatchNorm2d(channels_out)
        self.dropout = nn.Dropout(dropout)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = self.temporal_in(x)
        x = torch.relu(self.graph(x))
        x = self.temporal_out(x)
        return self.dropout(self.norm(x))


class STGCN(nn.Module):
    """Two ST-Conv blocks with the channel layout of the author code."""

    def __init__(self, in_channels: int, supports: np.ndarray, history: int,
                 dropout: float):
        super().__init__()
        self.block1 = STConvBlock(in_channels, 32, 64, supports, dropout)
        self.block2 = STConvBlock(64, 32, 128, supports, dropout)
        remaining = history - 8
        if remaining < 1:
            raise ValueError("STGCN needs history >= 9 for two Kt=3 blocks.")
        self.output_temporal = TemporalGLU(128, 128, remaining)
        self.output_norm = nn.BatchNorm2d(128)
        self.output_gate = nn.Conv2d(128, 128, (1, 1))
        self.output = nn.Conv2d(128, 1, (1, 1))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = self.block1(x)
        x = self.block2(x)
        x = self.output_norm(self.output_temporal(x))
        x = torch.sigmoid(self.output_gate(x))
        return self.output(x)


def load_graph_wavenet_class():
    spec = importlib.util.spec_from_file_location("author_graph_wavenet", AUTHOR_GWN_MODEL)
    if spec is None or spec.loader is None:
        raise RuntimeError("Cannot load the Graph WaveNet author model.")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module.gwnet


def build_samples(counts: np.ndarray, seasonal_features: np.ndarray,
                  history: int, train_end: int, validation_end: int):
    total, nodes = counts.shape
    train_mean = counts[:train_end].mean(axis=0)
    train_sd = counts[:train_end].std(axis=0, ddof=1)
    train_sd[~np.isfinite(train_sd) | (train_sd < 1e-6)] = 1.0
    standardized = (counts - train_mean) / train_sd
    if seasonal_features.shape[0] != total:
        raise ValueError("Fourier feature rows must equal the count-series length.")
    seasonal_features = seasonal_features.astype(np.float32, copy=False)

    x_all, y_all, target_times = [], [], []
    for target in range(history, total):
        index = slice(target - history, target)
        features = np.empty((1 + seasonal_features.shape[1], nodes, history),
                            dtype=np.float32)
        features[0] = standardized[index].T
        for channel in range(seasonal_features.shape[1]):
            features[1 + channel] = np.broadcast_to(
                seasonal_features[index, channel], (nodes, history))
        x_all.append(features)
        y_all.append(standardized[target].astype(np.float32))
        target_times.append(target)

    x = np.stack(x_all)
    y = np.stack(y_all)
    target_times = np.asarray(target_times)
    masks = {
        "train": target_times < train_end,
        "validation": (target_times >= train_end) & (target_times < validation_end),
        "test": target_times >= validation_end,
    }
    return x, y, target_times, masks, train_mean, train_sd


def make_loader(x: np.ndarray, y: np.ndarray, mask: np.ndarray, batch_size: int,
                shuffle: bool, seed: int) -> DataLoader:
    dataset = TensorDataset(torch.from_numpy(x[mask]), torch.from_numpy(y[mask]))
    generator = torch.Generator().manual_seed(seed)
    return DataLoader(dataset, batch_size=batch_size, shuffle=shuffle,
                      num_workers=0, generator=generator, drop_last=False)


@torch.no_grad()
def predict_standardized(model: nn.Module, loader: DataLoader,
                         device: torch.device) -> np.ndarray:
    model.eval()
    out = []
    for xb, _ in loader:
        pred = model(xb.to(device))
        out.append(pred[:, 0, :, -1].cpu().numpy())
    return np.concatenate(out, axis=0)


@torch.no_grad()
def validation_mae(model: nn.Module, loader: DataLoader, device: torch.device,
                   mean: np.ndarray, sd: np.ndarray) -> float:
    model.eval()
    values = []
    for xb, yb in loader:
        pred = model(xb.to(device))[:, 0, :, -1].cpu().numpy()
        observed = yb.numpy() * sd + mean
        forecast = pred * sd + mean
        values.append(np.abs(forecast - observed))
    return float(np.mean(np.concatenate(values, axis=0)))


def fit_model(model: nn.Module, train_loader: DataLoader, validation_loader: DataLoader,
              device: torch.device, mean: np.ndarray, sd: np.ndarray,
              cfg: Config, label: str, signal: float):
    model.to(device)
    optimizer = torch.optim.Adam(model.parameters(), lr=cfg.learning_rate,
                                 weight_decay=cfg.weight_decay)
    criterion = nn.L1Loss()
    best_state = None
    best_validation = math.inf
    best_epoch = 0
    stale = 0
    history = []
    start = time.time()

    for epoch in range(1, cfg.max_epochs + 1):
        model.train()
        losses = []
        for xb, yb in train_loader:
            xb = xb.to(device)
            yb = yb.to(device)
            optimizer.zero_grad(set_to_none=True)
            pred = model(xb)[:, 0, :, -1]
            loss = criterion(pred, yb)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
            optimizer.step()
            losses.append(float(loss.detach().cpu()))

        val_mae = validation_mae(model, validation_loader, device, mean, sd)
        train_loss = float(np.mean(losses))
        history.append({"signal": signal, "Model": label, "Epoch": epoch,
                        "TrainL1Standardized": train_loss,
                        "ValidationMAECount": val_mae})
        if val_mae < best_validation - 1e-4:
            best_validation = val_mae
            best_epoch = epoch
            best_state = copy.deepcopy(model.state_dict())
            stale = 0
        else:
            stale += 1

        if epoch == 1 or epoch % 10 == 0:
            elapsed = time.time() - start
            eta = elapsed / epoch * (cfg.max_epochs - epoch)
            print(f"[{label}; q={signal:.2f}] epoch {epoch}/{cfg.max_epochs}; "
                  f"train L1={train_loss:.4f}; val MAE={val_mae:.4f}; "
                  f"best={best_validation:.4f}; ETA {eta / 60:.1f} min", flush=True)
        if stale >= cfg.patience:
            break

    if best_state is None:
        raise RuntimeError("Training did not produce a checkpoint.")
    model.load_state_dict(best_state)
    return model, pd.DataFrame(history), best_epoch, best_validation, time.time() - start


def poisson_deviance(observed: np.ndarray, mean: np.ndarray) -> float:
    mu = np.maximum(mean, 1e-8)
    term = np.zeros_like(observed, dtype=float)
    positive = observed > 0
    term[positive] = observed[positive] * np.log(observed[positive] / mu[positive])
    return float(np.mean(2 * (term - (observed - mu))))


def main() -> None:
    global RESULT_DIR, DATA_DIR, OUTPUT_DIR
    args = parse_args()
    RESULT_DIR = args.result_dir.resolve()
    DATA_DIR = RESULT_DIR / "benchmark_data"
    if not DATA_DIR.exists():
        raise FileNotFoundError(
            f"Missing {DATA_DIR}. Run run_simulation.R before the benchmarks."
        )
    OUTPUT_DIR = RESULT_DIR / "deep_benchmarks"
    split = pd.read_csv(DATA_DIR / "chronological_split.csv")
    split_end = dict(zip(split["block"], split["end"]))
    cfg = Config(max_epochs=(8 if args.quick else args.epochs),
                 patience=(3 if args.quick else args.patience),
                 train_end=int(split_end["training"]),
                 validation_end=int(split_end["validation"]),
                 total=int(split_end["test"]))
    if args.device == "mps" and not torch.backends.mps.is_available():
        raise RuntimeError("MPS was requested but is unavailable.")
    if args.device == "cuda" and not torch.cuda.is_available():
        raise RuntimeError("CUDA was requested but is unavailable.")
    device = torch.device(args.device)
    torch.set_num_threads(int(os.environ.get("GLS_GRID_WORKERS_PER_RUN", min(4, os.cpu_count() or 1))))
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUTPUT_DIR / "checkpoints").mkdir(exist_ok=True)

    W = pd.read_csv(DATA_DIR / "physical_W.csv").to_numpy(dtype=np.float32)
    A = pd.read_csv(DATA_DIR / "physical_A.csv").to_numpy(dtype=np.float32)
    nodes = W.shape[0]
    chebyshev = make_chebyshev_supports(A, 3)
    reverse_W = row_normalize(A.T.astype(float)).astype(np.float32)
    # The author nconv consumes support[source, target].
    graph_wavenet_supports = [
        torch.from_numpy(W.T.copy()),
        torch.from_numpy(reverse_W.T.copy()),
    ]
    GraphWaveNet = load_graph_wavenet_class()

    all_performance = []
    all_history = []
    all_predictions = []
    run_metadata = []

    for signal in args.signals:
        tag = f"{signal:.2f}"
        counts_df = pd.read_csv(DATA_DIR / f"counts_signal_{tag}.csv")
        intensity_df = pd.read_csv(DATA_DIR / f"intensity_signal_{tag}.csv")
        fourier_file = DATA_DIR / f"fourier_signal_{tag}.csv"
        if fourier_file.exists():
            fourier_df = pd.read_csv(fourier_file)
            seasonal_features = fourier_df.iloc[:, 1:].to_numpy(dtype=np.float32)
        else:
            # Backward-compatible channels for the original Section 6 run.
            time_index = np.arange(1, cfg.total + 1)
            seasonal_features = np.column_stack([
                np.linspace(-0.5, 0.5, cfg.total, dtype=np.float32),
                np.sin(12 * np.pi * time_index / cfg.total).astype(np.float32),
            ])
        counts = counts_df.iloc[:, 1:].to_numpy(dtype=np.float32)
        intensity = intensity_df.iloc[:, 1:].to_numpy(dtype=np.float32)
        x, y, times, masks, mean, sd = build_samples(
            counts, seasonal_features, cfg.history, cfg.train_end,
            cfg.validation_end
        )
        in_channels = x.shape[1]

        for label in args.models:
            seed = cfg.seed + int(round(1000 * signal)) + (10000 if label == "Graph WaveNet" else 0)
            set_seed(seed)
            train_loader = make_loader(x, y, masks["train"], cfg.batch_size,
                                       True, seed)
            validation_loader = make_loader(x, y, masks["validation"],
                                            cfg.batch_size, False, seed)
            test_loader = make_loader(x, y, masks["test"], cfg.batch_size,
                                      False, seed)

            if label == "STGCN":
                model = STGCN(in_channels, chebyshev, cfg.history, cfg.dropout)
                source_commit = "4ab75ab69af354d6a0ab86aefa082d389b187127"
            else:
                model = GraphWaveNet(
                    device=device,
                    num_nodes=nodes,
                    dropout=cfg.dropout,
                    supports=[z.to(device) for z in graph_wavenet_supports],
                    gcn_bool=True,
                    addaptadj=True,
                    aptinit=None,
                    in_dim=in_channels,
                    out_dim=1,
                    residual_channels=cfg.graph_wavenet_residual_channels,
                    dilation_channels=cfg.graph_wavenet_dilation_channels,
                    skip_channels=cfg.graph_wavenet_skip_channels,
                    end_channels=cfg.graph_wavenet_end_channels,
                    blocks=cfg.graph_wavenet_blocks,
                    layers=cfg.graph_wavenet_layers,
                )
                source_commit = "6b162e80c59a1d494809252eca055cff93dc66b1"

            parameters = sum(p.numel() for p in model.parameters() if p.requires_grad)
            model, fit_history, best_epoch, best_val, elapsed = fit_model(
                model, train_loader, validation_loader, device, mean, sd,
                cfg, label, signal
            )
            checkpoint = OUTPUT_DIR / "checkpoints" / f"{label.replace(' ', '_')}_q_{tag}.pt"
            torch.save(model.state_dict(), checkpoint)

            pred_z = predict_standardized(model, test_loader, device)
            prediction = np.maximum(pred_z * sd + mean, 1e-6)
            test_times = times[masks["test"]]
            observed = counts[test_times]
            truth = intensity[test_times]
            performance = {
                "signal": signal,
                "Model": label,
                "RMSEIntensity": float(np.sqrt(np.mean((prediction - truth) ** 2))),
                "PoissonDeviance": poisson_deviance(observed, prediction),
                "MAECount": float(np.mean(np.abs(observed - prediction))),
                "ValidationMAECount": best_val,
                "BestEpoch": best_epoch,
                "Parameters": parameters,
                "RuntimeSeconds": elapsed,
                "PointForecastOnly": True,
            }
            all_performance.append(performance)
            all_history.append(fit_history)
            run_metadata.append({
                "signal": signal, "Model": label, "seed": seed,
                "source_commit": source_commit,
                "checkpoint": str(checkpoint), **performance,
            })

            edge_names = list(counts_df.columns[1:])
            for edge_index, edge in enumerate(edge_names):
                all_predictions.append(pd.DataFrame({
                    "signal": signal,
                    "Model": label,
                    "Time": test_times + 1,
                    "Edge": edge,
                    "Observed": observed[:, edge_index],
                    "TrueIntensity": truth[:, edge_index],
                    "Prediction": prediction[:, edge_index],
                }))
            print(f"[{label}; q={signal:.2f}] test intensity RMSE="
                  f"{performance['RMSEIntensity']:.4f}; Poisson deviance="
                  f"{performance['PoissonDeviance']:.4f}; elapsed="
                  f"{elapsed / 60:.1f} min", flush=True)

    performance_df = pd.DataFrame(all_performance)
    history_df = pd.concat(all_history, ignore_index=True)
    predictions_df = pd.concat(all_predictions, ignore_index=True)
    performance_df.to_csv(OUTPUT_DIR / "deep_predictive_performance.csv", index=False)
    history_df.to_csv(OUTPUT_DIR / "deep_training_history.csv", index=False)
    predictions_df.to_csv(OUTPUT_DIR / "deep_test_predictions.csv", index=False)
    with open(OUTPUT_DIR / "deep_benchmark_manifest.json", "w", encoding="utf-8") as stream:
        json.dump({
            "configuration": asdict(cfg),
            "device": str(device),
            "torch_version": torch.__version__,
            "numpy_version": np.__version__,
            "protocol": {
                "training_targets": f"{cfg.history + 1}:{cfg.train_end}",
                "validation_targets": f"{cfg.train_end + 1}:{cfg.validation_end}",
                "test_targets": f"{cfg.validation_end + 1}:{cfg.total}",
                "selection": "validation early stopping",
                "test_use": "single evaluation after checkpoint selection",
                "inputs": f"{cfg.history} lagged counts and the supplied calendar channels",
                "uncertainty": "none; point forecasts only",
            },
            "runs": run_metadata,
        }, stream, indent=2)
    print("\nFinal deep-learning benchmark performance")
    print(performance_df.to_string(index=False, float_format=lambda value: f"{value:.4f}"))
    print(f"Output: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
