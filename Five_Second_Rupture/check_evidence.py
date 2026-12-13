"""Check error summaries and the paired bootstrap from grouped losses. No downloads required."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from evaluate import load, read_predictions

NAMES = tuple(f"{view}/{mode}/{base}" for view in ("average", "optimal")
              for mode in ("full", "late") for base in ("reference", "ablation"))
HEADER = ["cell", "n", "n_large", *[f"{k}/{m}" for k in NAMES
           for m in ("base_sse", "history_sse", "gain_sum_large")]]


def make_table(events, reports, output):
    d = load(events)
    ix = np.flatnonzero(d["year"] >= 2019)
    y, cells = d["y"][ix], d["block"][ix]
    keys = {(str(i), v, m) for i in d["id"][ix] for v in ("average","optimal")
            for m in ("full","late")}
    q = read_predictions(reports/"quadratic.csv", keys)
    k = read_predictions(reports/"knn.csv", keys)
    values = []
    for label in NAMES:
        v, m, b = label.split("/")
        selected = [(str(i),v,m) for i in d["id"][ix]]
        base = np.array([(k if b=="reference" else q)[key][0] for key in selected])
        hist = np.array([q[key][1] for key in selected])
        a, h = (y-base)**2, (y-hist)**2
        values.extend((a, h, (a-h)*(y>=7)))
    panel = np.column_stack(values)
    with output.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(HEADER)
        for block in np.unique(cells):
            mask = cells==block
            writer.writerow([block, mask.sum(), (y[mask]>=7).sum(), *panel[mask].sum(0)])


def check(table, report):
    with table.open(newline="") as f:
        rows = csv.reader(f)
        if next(rows) != HEADER:
            raise ValueError("Unexpected column names")
        x = np.array(list(rows), dtype=float)
    stats = json.loads(report.read_text())
    n, big = x[:, 1], x[:, 2]
    if not (np.isfinite(x).all() and len(x)==len(np.unique(x[:,0]))==stats["blocks"]
            and (n>0).all() and (big>=0).all() and (big<=n).all()
            and n.sum()==stats["n_test"] and big.sum()==stats["n_mw_ge_7"]):
        raise ValueError("Counts or cells disagree")
    a, h, large_gain = x[:,3::3], x[:,4::3], x[:,5::3]
    delta = a-h
    gain = delta.sum(0)/n.sum()
    # Resample paired cell totals. Use the same draws as evaluate.intervals.
    rng = np.random.default_rng(512)
    take = rng.integers(len(x), size=(10000,len(x)))
    samples = delta[take].sum(1) / n[take].sum(1)[:, None]
    radius = np.quantile(abs(samples-gain).max(1),.95,method="higher")
    def compare(a,b):
        np.testing.assert_allclose(a,b,rtol=0,atol=1e-11)
    compare([radius, gain.min(), gain.min()-radius, gain.min()+radius],
            [stats["joint_radius"], stats["worst_gain"], *stats["worst_band"]])
    print("Events %d, Mw >= 7 count %d, cells %d" % (n.sum(),big.sum(),len(x)))
    print("Contrast                    State MSE   Hist MSE       Gain     Mw>=7       Mw<7")
    for j, key in enumerate(NAMES):
        st = stats["contrasts"][key]
        results = [a[:,j].sum()/n.sum(), h[:,j].sum()/n.sum(), gain[j],
                   large_gain[:,j].sum()/big.sum()]
        low = (delta[:,j].sum()-large_gain[:,j].sum())/(n.sum()-big.sum())
        compare(results, [st[k] for k in ("base_mse","history_mse","gain","gain_mw_ge_7")])
        compare([gain[j]-radius, gain[j]+radius], st["band"])
        print(f"{key:26}", " ".join(f"{z:10.6f}" for z in [*results,low]))
    print("Smallest gain %.6f, simultaneous band [%.6f, %.6f]" %
          (gain.min(), gain.min()-radius, gain.min()+radius))
    print("All eight contrasts verified against the saved quadratic model report.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reports", type=Path, default=Path(__file__).parent/"evidence"/"matched")
    p.add_argument("--rebuild", type=Path, metavar="EVENTS", help="Rebuild totals from event table and predictions")
    p.add_argument("--table", type=Path, help="Alternate cell loss CSV (required when rebuilding)")
    args = p.parse_args()
    if args.rebuild:
        if not args.table:
            p.error("Supply --table to save recalculated totals")
        make_table(args.rebuild,args.reports,args.table)
    check(args.table or args.reports/"cell_losses.csv", args.reports/"quadratic.json")
