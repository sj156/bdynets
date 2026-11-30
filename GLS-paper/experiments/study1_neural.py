"""Rolling one-step neural forecasts on a graph-error panel using the grid benchmarks."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path
import sys

import numpy as np
import torch

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent / "directed-grid" / "benchmarks"))
import run_deep_benchmarks as grid


def build_model(label, channels, adjacency, cfg, device):
    if label == "STGCN":
        supports = grid.make_chebyshev_supports(adjacency)
        model = grid.STGCN(channels, supports, cfg.history, cfg.dropout)
        return model, "4ab75ab69af354d6a0ab86aefa082d389b187127"

    # The authors' layer multiplies support[source, target].
    supports = [grid.row_normalize(a).T.copy() for a in (adjacency, adjacency.T)]
    model = grid.load_graph_wavenet_class()(
        device=device, num_nodes=len(adjacency), dropout=cfg.dropout,
        supports=[torch.from_numpy(weights).to(device) for weights in supports],
        gcn_bool=True, addaptadj=True, aptinit=None, in_dim=channels, out_dim=1,
        residual_channels=cfg.graph_wavenet_residual_channels,
        dilation_channels=cfg.graph_wavenet_dilation_channels,
        skip_channels=cfg.graph_wavenet_skip_channels,
        end_channels=cfg.graph_wavenet_end_channels,
        blocks=cfg.graph_wavenet_blocks, layers=cfg.graph_wavenet_layers,
    )
    return model, "6b162e80c59a1d494809252eca055cff93dc66b1"


def run(args):
    def read_matrix(name):
        return np.loadtxt(args.input / name, delimiter=",", dtype=np.float32, ndmin=2)

    counts = read_matrix("Y.csv")
    adjacency = read_matrix("A.csv")
    total, nodes = counts.shape
    calendar = (read_matrix("Q.csv") if (args.input / "Q.csv").exists()
                else np.empty((total, 0), dtype=np.float32))
    end_validation = args.train + args.validation
    if (adjacency.shape != (nodes, nodes) or len(calendar) != total
            or not grid.Config.history < args.train < end_validation < total):
        raise ValueError("Incompatible graph, counts, or chronological windows.")
    cfg = grid.Config(seed=args.seed, train_end=args.train, validation_end=end_validation,
                      total=total, max_epochs=2 if args.profile == "smoke" else grid.Config.max_epochs)
    device = torch.device("cpu")
    torch.set_num_threads(1)
    grid.set_seed(cfg.seed)
    x, y, _, masks, center, scale = grid.build_samples(counts, calendar, cfg.history,
                                                       cfg.train_end, cfg.validation_end)
    label = {"stgcn": "STGCN", "graph-wavenet": "Graph WaveNet"}[args.method]
    model, commit = build_model(label, x.shape[1], adjacency, cfg, device)
    train = grid.make_loader(x, y, masks["train"], cfg.batch_size, True, cfg.seed)
    validation = grid.make_loader(x, y, masks["validation"], cfg.batch_size, False, cfg.seed)
    # The grid trainer uses its signal level only as a log label.
    # Graph error varies the supplied map for the same counts.
    model, history, epoch, loss, _ = grid.fit_model(
        model, train, validation, device, center, scale, cfg, label, signal=float("nan"))
    test = grid.make_loader(x, y, masks["test"], cfg.batch_size, False, cfg.seed)
    means = np.maximum(center + scale * grid.predict_standardized(model, test, device), 1e-6)
    np.savetxt(args.output / f"{args.method}-mean.csv", means, delimiter=",", fmt="%.9g")
    torch.save(model.state_dict(), args.output / f"{args.method}-weights.pt")
    meta = dict(method=label, upstream_commit=commit, settings=asdict(cfg),
                selected_epoch=epoch, validation_mae=loss,
                validation_mae_by_epoch=history["ValidationMAECount"].tolist(),
                training_loss="training-standardized count MAE", point_forecast_only=True)
    with (args.output / f"{args.method}.json").open("w") as stream:
        json.dump(meta, stream, indent=2)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", required=True, choices=["stgcn", "graph-wavenet"])
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--profile", choices=["smoke", "pilot", "full"], required=True)
    for name in ("seed", "train", "validation"):
        parser.add_argument("--" + name, type=int, required=True)
    run(parser.parse_args())
