"""Offline consistency checks for issue 853, using only the archived summaries."""

import csv
import json
import hashlib
from pathlib import Path
import numpy as np
from nested import features
from simulate import simulate

ROOT = Path(__file__).resolve().parent
P = ROOT / "evidence"


def require(c, s):
    if not c:
        raise ValueError(s)


def close(a, b, tol=1.0e-10):
    np.testing.assert_allclose(a, b, rtol=0, atol=tol)


def check_data():
    report = json.loads((P / "observed.json").read_text())
    audit = json.loads((P / "audit.json").read_text())
    prov = json.loads((P / "provenance.json").read_text())
    require(
        hashlib.sha256((P / "manifest.csv").read_bytes()).hexdigest()
        == prov["manifest_sha256"]
        == audit["manifest_sha256"],
        "manifest hash",
    )
    with (P / "manifest.csv").open() as f:
        manifest = list(csv.DictReader(f))
    retained = [r for r in manifest if r["status"] == "included"]
    test = sorted(r["gcmt"] for r in retained if int(r["scardec"][:4]) >= 2019)
    require(
        len(manifest) == 4364
        and len(retained) == 3409
        and len(test) == len(set(test)) == 619,
        "event counts",
    )
    require(
        audit["nested_replay"]["predictions"] == 9904
        and audit["nested_replay"]["max_abs_error"] <= 1e-8,
        "tail test report",
    )
    with (P / "predictions.csv").open() as f:
        records = list(csv.DictReader(f))
    index = {(r["event_id"], r["model"], r["view"]): r for r in records}
    require(len(index) == len(records) == 619 * 4, "duplicates")
    effects = []
    anchor = None
    for model in ["quadratic", "knn"]:
        for view in ["average", "optimal"]:
            ident = model + "/" + view
            rows = [index[(i, model, view)] for i in test]
            pair = [(r["cell"], r["fold"], r["Y"]) for r in rows]
            if anchor is None:
                anchor = pair
            require(anchor == pair, "labels or splits differ")
            y = np.array([float(r["Y"]) for r in rows])
            cells = np.array([int(r["cell"]) for r in rows])
            folds = np.array([int(r["fold"]) for r in rows])
            require(len(set(cells)) == 120 and (y >= 7).sum() == 61, "group counts")
            np.testing.assert_array_equal((cells // 36 + 2 * (cells % 36)) % 5, folds)
            np.testing.assert_array_equal(
                np.bincount(folds), report["test_fold_counts"]
            )
            out = report["fits"][ident]
            names = ["mean", "split", "peak", "history"]
            pred = np.array([[float(r[s]) for s in names] for r in rows])
            loss = (pred - y[:, None]) ** 2
            close(loss.mean(axis=0), [out["mse"][k] for k in names])
            diffs = np.column_stack(
                (loss[:, :3] - loss[:, 1:], loss[:, 0] - loss[:, -1])
            )
            close(diffs[:, :3].sum(1), diffs[:, -1])
            for j, label in enumerate(
                ["fifth_second", "prefix_peak", "early_history", "total"]
            ):
                v = out["effects"][label]
                change = diffs[:, j]
                close(change.mean(), v["gain"])
                close(change[y >= 7].mean(), v["subgroups"]["mw_ge_7"])
                close(change[y < 7].mean(), v["subgroups"]["mw_lt_7"])
                close(v["band"], v["gain"] + np.array([-1, 1]) * report["radius"])
                effects.append(change)
            old = (
                ROOT.parent
                / "Five_Second_Rupture"
                / "evidence"
                / "matched"
                / (model + ".csv")
            )
            if old.exists():
                with old.open() as f:
                    previous = {
                        r["id"]: float(r["ablation"])
                        for r in csv.DictReader(f)
                        if r["mode"] == "full" and r["view"] == view
                    }
                close(pred[:, 0], [previous[i] for i in test], 1e-8)
    # Alternative calculation using cell multiplicities, not sampled lookup tables.
    changes = np.array(effects).T
    u = np.unique(cells)
    mask = (cells == u[:, None]).astype(float)
    draws = np.random.default_rng(512).integers(0, len(u), size=(10000, len(u)))
    freq = np.array([np.bincount(row, minlength=len(u)) for row in draws])
    means = (freq @ (mask @ changes)) / (freq @ mask.sum(1))[:, None]
    radius = np.quantile(abs(means - changes.mean(0)).max(1), 0.95, method="higher")
    close(radius, report["radius"])
    require(changes.shape == (619, 16), "comparison family")
    print(
        "Verified 9,904 predictions, MSEs, gain decomposition, subgroup scores and paired radius",
        radius,
    )


def check_controls():
    original = simulate("null")
    baseline = original["q"]
    rising = original["group"] == "rising"
    require(rising.sum() == 2500 and (~rising).sum() == 2500, "group balance")
    require(np.all(np.diff(baseline[rising], axis=2) > 0), "rising")
    require(np.all(np.diff(baseline[~rising, :, 6:], axis=2) < 0), "decaying")
    for case in ("null", "planted", "artifact"):
        d = simulate(case)
        close(d["y"], original["y"])
        q = d["q"]
        require(np.all(10 ** (1.5 * d["y"] + 9.1) > q.sum(2).max(1)), "final moment")
        for v in range(2):
            a = features(q[:, v])
            ref = features(baseline[:, v])
            close(a[2], ref[2], 1e-12)
            Q, L = 10 ** a[0].T
            A = a[1][:, -1]
            h = a[3][:, -8:] + ((1 - L / Q) / 8)[:, None]
            recovered = np.column_stack(
                [h, (L / Q) * (1 - A) / 2, (L / Q) * (1 + A) / 2]
            )
            close(recovered, q[:, v] / Q[:, None], 1.0e-12)
        if case == "artifact":
            large = 10 ** (1.5 * d["y"] + 9.1) / q[:, 0].sum(1) > 8
            np.testing.assert_array_equal(
                q[:, :, 0] == 0, np.repeat(large[:, None], 2, axis=1)
            )
    a = np.log10(12 / 3.5) / 3
    b = np.log10(2) / 3
    print(
        "Exact balanced population D for null / planted / observation artifact:",
        0,
        (a * a + b * b) / 2,
        a * a / 2,
    )
    print(
        "Verified both rupture classes, matched states and invertible normalized histories."
    )


if __name__ == "__main__":
    check_data()
    check_controls()
