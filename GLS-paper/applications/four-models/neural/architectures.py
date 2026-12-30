"""Archived grid benchmark layers, see LICENSE-STGCN and LICENSE-Graph-WaveNet."""
import random
import numpy as np
import torch
from torch import nn
from gwn import gwnet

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


def build(method, channels, A):
    if method == "mlp":
        net = nn.Sequential(nn.Linear(channels, 64), nn.ReLU(), nn.Dropout(.1),
                            nn.Linear(64, 32), nn.ReLU(), nn.Linear(32, 1))
        return net, "nodewise"
    if method == "stgcn":
        net = STGCN(channels, make_chebyshev_supports(A), 12, .30)
        return net, "4ab75ab69af354d6a0ab86aefa082d389b187127"
    if method != "gwn":
        raise ValueError(method)
    # Input A[target, source]. The author's diffusion multiplies support[source, target].
    supports = [torch.from_numpy(row_normalize(a).T.copy()) for a in (A, A.T)]
    net = gwnet(device=torch.device("cpu"), num_nodes=len(A), dropout=.30, supports=supports,
                gcn_bool=True, addaptadj=True, aptinit=None, in_dim=channels, out_dim=1,
                residual_channels=32, dilation_channels=32, skip_channels=256,
                end_channels=512, blocks=4, layers=2)
    # With 12 input positions, only the last column survives the final 1x1 skip.
    for layer in net.skip_convs:
        layer.register_forward_pre_hook(lambda layer, args: (args[0][..., -1:],))
    return net, "6b162e80c59a1d494809252eca055cff93dc66b1"
