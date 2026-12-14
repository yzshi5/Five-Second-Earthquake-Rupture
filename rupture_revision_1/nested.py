"""Prospective problem definition, retrospective pilot. No raw amplitudes beyond 5 s."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from models import VIEWS, intervals, knn, load
from quadratic import fit_predict

STAGES = ("mean", "split", "peak", "history")
EDGES = (
    (0, 1, "fifth_second"),
    (1, 2, "prefix_peak"),
    (2, 3, "early_history"),
    (0, 3, "total"),
)
METHODS = {"quadratic": fit_predict, "knn": knn}


def features(q):
    """Each extra column uses only information in the indicated state."""
    Q = q.sum(1)
    L = q[:, 8] + q[:, 9]
    if np.any(L <= 0) or np.any(q < 0) or not np.isfinite(q).all():
        raise ValueError("Invalid event bins")
    # Mean rate over the fifth second has the same numerical value as L in SI.
    x0 = np.log10(np.column_stack((Q, L)))
    a = (q[:, 9] - q[:, 8]) / L
    x1 = np.column_stack((x0, a))
    peak = q.max(1)
    x2 = np.column_stack((x1, peak / Q, (q[:, 9] < peak).astype(float)))
    # Together with Q, L, and a these differences recover all ten fractions.
    # The last two bins are retained in every split/peak/history model.
    h = q[:, :8] / Q[:, None]
    x3 = np.column_stack((x2, h - h.mean(axis=1, keepdims=True)))
    return (x0, x1, x2, x3)


def predict(d, methods=METHODS):
    test = d["year"] >= 2019
    ie = np.flatnonzero(test)
    columns = {
        (key, v): np.full((len(test), 4), np.nan) for key in methods for v in VIEWS
    }
    for fold in range(5):
        other = d["fold"] != fold
        masks = [
            other & (d["year"] <= 2014),
            other & (d["year"] >= 2015) & ~test,
            (~other) & test,
        ]
        rng = np.random.default_rng(1500 + fold)
        a, b, c = [rng.permutation(np.flatnonzero(m)) for m in masks]
        if min(map(len, (a, b, c))) == 0:
            raise ValueError("Empty partition")
        for iv, v in enumerate(VIEWS):
            for s, x in enumerate(features(d["q"][:, iv])):
                for key, func in methods.items():
                    pred = func(x[a], d["y"][a], x[b], d["y"][b], x[c])
                    columns[key, v][c, s] = pred
    out = {k: p[ie] for k, p in columns.items()}
    if not all(np.isfinite(v).all() for v in out.values()):
        raise ValueError("Missing or nonfinite predictions")
    return ie, out


def score(y, block, preds, groups=None):
    """Joint radius over all method x view x edge comparisons within one experiment."""
    labels = []
    changes = []
    results = {}
    for (key, v), p in preds.items():
        label = key + "/" + v
        loss = (y[:, None] - p) ** 2
        results[label] = {
            "mse": dict(zip(STAGES, loss.mean(0).tolist())),
            "effects": {},
        }
        for i, j, component in EDGES:
            changes.append(loss[:, i] - loss[:, j])
            labels.append((label, component))
    delta = np.column_stack(changes)
    gains, rad = intervals(delta, block)
    if groups is None:
        groups = np.where(y >= 7, "mw_ge_7", "mw_lt_7")
    split = {str(g): groups == g for g in np.unique(groups)}
    for k, (name, part) in enumerate(labels):
        g = float(gains[k])
        results[name]["effects"][part] = {
            "gain": g,
            "band": [g - rad, g + rad],
            "subgroups": {key: float(delta[ix, k].mean()) for key, ix in split.items()},
        }
    return {
        "n_test": len(y),
        "occupied_cells": len(np.unique(block)),
        "groups": {k: int(m.sum()) for k, m in split.items()},
        "joint_comparisons": len(labels),
        "radius": rad,
        "fits": results,
    }


def counts(q):
    result = {}
    for i, v in enumerate(VIEWS):
        z = q[:, i, :]
        result[v] = {
            "rising": int(sum(z[:, 9] > z[:, 8])),
            "falling": int(sum(z[:, 9] < z[:, 8])),
            "tie": int(sum(z[:, 9] == z[:, 8])),
            "below_previous_maximum": int(sum(z[:, 9] < z[:, :9].max(1))),
            "at_new_high_and_rising": int(
                sum((z[:, 9] > z[:, 8]) & (z[:, 9] >= z[:, :9].max(1)))
            ),
        }
    return result


def observed(d, out):
    out.mkdir(exist_ok=True, parents=True)
    ie, preds = predict(d)
    y = d["y"][ie]
    res = score(y, d["block"][ie], preds)
    res["test_state_counts"] = counts(d["q"][ie])
    res["test_fold_counts"] = np.bincount(d["fold"][ie], minlength=5).tolist()
    res["n_events"] = len(d["id"])
    with (out / "predictions.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["event_id", "cell", "fold", "Y", "model", "view", *STAGES])
        for j, i in enumerate(ie):
            for (k, v), p in preds.items():
                w.writerow([d["id"][i], d["block"][i], d["fold"][i], y[j], k, v, *p[j]])
    (out / "observed.json").write_text(
        json.dumps(res, indent=2, allow_nan=False) + "\n"
    )
    return res


def synthetic(out):
    from simulate import simulate
    from tempfile import TemporaryDirectory

    out.mkdir(exist_ok=True, parents=True)
    summary = {"seed": 9623, "n": 5000, "cases": {}}
    for case in ("null", "planted", "artifact"):
        data = simulate(case, seed=9623, n=5000)
        # Use the same loader, fold assignment, model selection and scoring.
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "case.npz"
            np.savez_compressed(path, **data)
            d = load(path)
        ie, preds = predict(d, {"quadratic": fit_predict})
        res = score(d["y"][ie], d["block"][ie], preds, data["group"][ie])
        res["test_state_counts"] = counts(d["q"][ie])
        summary["cases"][case] = res
        print(
            case,
            res["groups"],
            {k: z["effects"]["early_history"]["gain"] for k, z in res["fits"].items()},
            flush=True,
        )
    (out / "controls.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--events", type=Path)
    parser.add_argument("--controls", action="store_true")
    a = parser.parse_args()
    if not (a.events or a.controls):
        parser.error("Supply --events events.npz, --controls or both")
    if a.events:
        report = observed(load(a.events), a.output)
        print("Observed joint radius", report["radius"])
        for k, v in report["fits"].items():
            print(k, v["mse"], {r: s["gain"] for r, s in v["effects"].items()})
    if a.controls:
        synthetic(a.output)
