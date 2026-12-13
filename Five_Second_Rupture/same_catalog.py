"""Build a SCARDEC-only pilot with scalar moment labels from the same inversion.

This is a data-processing diagnostic. It cannot replace the Global CMT analysis.
"""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path

import numpy as np

import prepare


def header_moment(path):
    with path.open(encoding="latin1") as f:
        next(f)
        scalar, magnitude = map(float, next(f).split()[1:3])
    if not math.isfinite(scalar) or scalar <= 0 or not math.isfinite(magnitude):
        raise ValueError("Invalid SCARDEC scalar moment or magnitude in " + path.name)
    return scalar, magnitude


def build(root, out):
    root, out = Path(root), Path(out)
    out.mkdir(parents=True, exist_ok=True)
    pairs = {}
    for v, prefix in enumerate(("fctmoysource_", "fctoptsource_")):
        for p in root.rglob(prefix + "*"):
            uid = p.name[len(prefix):]
            if not p.is_file() or p.name.endswith((".pdf", ".png")) or not uid[:8].isdigit():
                continue
            files = pairs.setdefault(uid, [None, None])
            if files[v] is not None:
                raise ValueError("Duplicate SCARDEC file for " + uid)
            files[v] = p

    records, counts = [], Counter()
    worst = 0.0
    with (out / "manifest.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["scardec", "status", "avg_sha256", "opt_sha256"])
        for uid, files in sorted(pairs.items()):
            info = {prepare.sc_header(p) for p in files if p is not None}
            if len(info) != 1:
                raise ValueError("Different SCARDEC origin headers for " + uid)
            _, lat, lon, year = info.pop()
            if not 1992 <= year <= 2024:
                continue
            if None in files:
                status = "missing_view"
            else:
                moments = {header_moment(p) for p in files}
                if len(moments) != 1:
                    raise ValueError("Different SCARDEC moments or magnitudes for " + uid)
                scalar, reported = moments.pop()
                mw = (2.0 / 3) * (math.log10(scalar) - 9.1)
                worst = max(worst, abs(mw - reported))
                q = [prepare.read_curve(p) for p in files]
                if any(a is None for a in q):
                    status = "prefix_qc"
                else:
                    status = "included"
                    records.append((uid, year, lat, lon, mw, q))
            counts[status] += 1
            writer.writerow([uid, status, *[prepare.filehash(p) if p else "" for p in files]])
    if not records:
        raise ValueError("No eligible SCARDEC pairs")
    data = dict(zip(("id", "year", "lat", "lon", "y", "q"), map(np.asarray, zip(*records))))
    np.savez_compressed(out / "events.npz", **data)
    provenance = {
        "scope": "Same-catalog pilot only. No Global CMT matching.",
        "target": "(2/3)*(log10(SCARDEC scalar moment in N m)-9.1)",
        "scardec_events": sum(counts.values()),
        "counts": dict(counts),
        "maximum_absolute_difference_from_reported_mw_across_pairs": worst,
        "manifest_sha256": prepare.filehash(out / "manifest.csv"),
        "events_sha256": prepare.filehash(out / "events.npz"),
    }
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    return provenance


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scardec_directory")
    parser.add_argument("output_directory")
    args = parser.parse_args()
    print(json.dumps(build(args.scardec_directory, args.output_directory), indent=2))
