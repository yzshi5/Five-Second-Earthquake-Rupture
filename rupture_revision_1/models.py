"""Original event validation, kNN regression and paired cell resampling.
Extracted from Five_Second_Rupture/evaluate.py at fec750e.
"""

import numpy as np

VIEWS = ("average", "optimal")
KS = (5, 10, 20, 40, 80)


def load(path):
    with np.load(path, allow_pickle=False) as pack:
        d = {key: pack[key] for key in ("id", "year", "lat", "lon", "y", "q")}
    n = len(d["id"])
    if not n or len(set(d["id"])) != n or d["q"].shape != (n, 2, 10):
        raise ValueError("Empty, duplicate, or malformed event table")
    if any(d[k].shape != (n,) for k in ("year", "lat", "lon", "y", "id")):
        raise ValueError("Malformed event attributes")
    if any(not np.isfinite(d[k]).all() for k in ("year", "lat", "lon", "y", "q")):
        raise ValueError("Nonfinite event data")
    if (d["q"] < 0).any() or (d["q"][:, :, -2:].sum(axis=2) <= 0).any():
        raise ValueError("Invalid moment bins")
    if np.any((d["year"] < 1992) | (d["year"] > 2024)):
        raise ValueError("Year out of range")
    i = np.clip(np.floor((d["lat"] + 90) / 10).astype(int), 0, 17)
    j = np.floor(((d["lon"] + 180) % 360) / 10).astype(int)
    d["block"] = 36 * i + j
    d["fold"] = (i + 2 * j) % 5
    return d


def knn(xt, yt, xv, yv, xe):
    """Uniform kNN. Select k on validation only, then refit on train plus validation."""

    def pred(x, y, z, choices):
        std = x.std(axis=0)
        std[std == 0] = 1
        x, z = x / std, z / std
        out = []
        for start in range(0, len(z), 64):
            dz = z[start : start + 64, None, :] - x[None, :, :]
            idx = np.argsort(np.einsum("ijk,ijk->ij", dz, dz), axis=1, kind="stable")
            s = y[idx[:, : max(choices)]].cumsum(axis=1)
            out.append(s[:, np.asarray(choices) - 1] / np.asarray(choices))
        return np.vstack(out)

    candidates = [k for k in KS if k <= len(yt)]
    if not candidates or not len(yv):
        raise ValueError("Insufficient training/validation events")
    scores = ((pred(xt, yt, xv, candidates) - yv[:, None]) ** 2).mean(axis=0)
    k = candidates[int(scores.argmin())]
    return pred(np.vstack([xt, xv]), np.r_[yt, yv], xe, [k])[:, 0]


def intervals(delta, blocks, seed=512, reps=10000):
    """Paired block bootstrap band for a fixed panel of losses, without refitting."""
    u, g = np.unique(blocks, return_inverse=True)
    if len(u) < 2:
        raise ValueError("Need at least two occupied blocks")
    n = np.bincount(g)
    sums = np.zeros((len(u), delta.shape[1]))
    np.add.at(sums, g, delta)
    rng = np.random.default_rng(seed)
    mu = delta.mean(0)
    dev = []
    for a in range(0, reps, 256):
        take = rng.integers(len(u), size=(min(256, reps - a), len(u)))
        means = sums[take].sum(1) / n[take].sum(1)[:, None]
        dev.extend(np.abs(means - mu).max(axis=1))
    radius = float(np.quantile(dev, 0.95, method="higher"))
    return mu, radius
