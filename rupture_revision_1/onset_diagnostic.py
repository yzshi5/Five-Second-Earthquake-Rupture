"""Training-era apparent onset fractions. No features, fits or holdout inputs.

Full-trace peaks use future information. These results describe
published file alignment. They cannot identify the inversion rule or physical onset.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def run(root, manifest):
    out = {}
    with manifest.open() as f:
        rows = [
            r
            for r in csv.DictReader(f)
            if r["status"] == "included" and int(r["scardec"][:4]) <= 2014
        ]
    for k, pre in [("opt", "fctoptsource_"), ("avg", "fctmoysource_")]:
        stats = []
        for row in rows:
            src = root / (pre + row["scardec"])
            if hashlib.sha256(src.read_bytes()).hexdigest() != row[k + "_sha256"]:
                raise ValueError(f"Input mismatch for {src.name}")
            t, r = np.loadtxt(src, skiprows=2, encoding="latin1").T
            if (
                not np.all(np.isfinite(r))
                or np.any(np.diff(t) <= 0)
                or not np.any(t == 0)
            ):
                raise ValueError(src.name)
            r = np.maximum(r, 0) / r.max()
            j = int(np.where(t == 0)[0][0])
            stats.append(
                [
                    r[:j].max(),
                    r[j],
                    r[j + 1],
                    t[j + 1],
                    *[
                        t[np.flatnonzero(r >= f)[0]]
                        for f in [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.10]
                    ],
                ]
            )
        a = np.array(stats)
        out[k] = {
            "n": len(rows),
            "zero_to_peak_quantiles": np.quantile(
                a[:, 1], [0.05, 0.25, 0.5, 0.75, 0.95]
            ).tolist(),
            "quantiles": [0.05, 0.25, 0.5, 0.75, 0.95],
            "first_after_zero_to_peak_quantiles": np.quantile(
                a[:, 2], [0.05, 0.25, 0.5, 0.75, 0.95]
            ).tolist(),
            "nonzero_at_zero": int((a[:, 1] > 0).sum()),
            "nonzero_at_negative_time": int((a[:, 0] > 0).sum()),
            "first_after_zero_at_least_2pct": int((a[:, 2] >= 0.02).sum()),
            "by_threshold": {},
        }
        for i, f in enumerate([0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.10]):
            dt = a[:, 4 + i]
            out[k]["by_threshold"][f] = {
                "exact": int((dt == 0).sum()),
                "within_one_sample": int((abs(dt) <= 1.00001 * a[:, 3]).sum()),
                "first_after_zero": int((dt == a[:, 3]).sum()),
                "t_crossing_quantiles_s": np.quantile(
                    dt, [0.05, 0.25, 0.5, 0.75, 0.95]
                ).tolist(),
            }
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("manifest", type=Path)
    a = p.parse_args()
    print(json.dumps(run(a.root, a.manifest), indent=2, allow_nan=False))
