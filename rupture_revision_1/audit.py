"""Cross-check the pinned CSV pilot and optionally replay predictions from perturbed curves."""

import argparse
import csv
import datetime as dt
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from prepare import bin_prefix  # The implementation under test only.


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def origin(path):
    with path.open(encoding="latin1") as f:
        fields = f.readline().split()
    year, month, day, hour, minute = map(int, fields[:5])
    date = dt.datetime(year, month, day, hour, minute, tzinfo=dt.timezone.utc)
    return date.timestamp() + float(fields[5]), float(fields[6]), float(fields[7]), year


def sphere(lat, lon):
    p, l = np.radians(lat), np.radians(lon)
    return np.stack([np.cos(p) * np.cos(l), np.cos(p) * np.sin(l), np.sin(p)], axis=-1)


def integrate(t, r):
    """Intersect each original segment with each bin and use the exact midpoint rule."""
    keep = (0 <= t) & (t <= 5)
    x, y = t[keep], r[keep].clip(min=0)
    if len(x) < 2 or not np.isfinite(y).all() or (np.diff(x) <= 0).any():
        return None
    x, y = np.r_[0.0, x, 5.0], np.r_[y[0], y, y[-1]]
    width = np.diff(x)
    if width.max() > 0.25 + 1e-12:
        return None
    bins = np.arange(10)[:, None] * 0.5
    a, b = np.maximum(bins, x[:-1]), np.minimum(bins + 0.5, x[1:])
    w = np.maximum(b - a, 0)
    u = np.divide((a - x[:-1]) + w / 2, width, out=np.zeros_like(w), where=w > 0)
    areas = np.sum(w * ((1 - u) * y[:-1] + u * y[1:]), axis=1)
    return areas if areas[8:].sum() > 0 else None


def audit(root, gcmt, prepared, predictions=None):
    manifest, events = prepared / "manifest.csv", prepared / "events.npz"
    prov = json.loads((prepared / "provenance.json").read_text())
    hashes = {"manifest_sha256": digest(manifest), "gcmt_csv_sha256": digest(gcmt)}
    for key, value in hashes.items():
        require(prov[key] == value, key)
    with gcmt.open(newline="") as f:
        rows = list(csv.DictReader(f))
    ids = [r["event_id"] for r in rows]
    require(len(set(ids)) == len(ids) == prov["gcmt_rows"], "GCMT IDs")
    times = np.array(
        [dt.datetime.fromisoformat(r["origin_time"]).timestamp() for r in rows]
    )
    xyz = sphere(
        *[np.array([float(r[k]) for r in rows]) for k in ("latitude", "longitude")]
    )
    mw = (np.log10([float(r["scalar_moment_dyne_cm"]) for r in rows]) - 16.1) / 1.5
    with manifest.open(newline="") as f:
        entries = list(csv.DictReader(f))
    keys = {m["scardec"] for m in entries}
    require(len(keys) == len(entries) == prov["scardec_events"], "SCARDEC IDs")
    files = []
    for prefix in ("fctmoysource_", "fctoptsource_"):
        group = [
            (p.name[len(prefix) :], p)
            for p in root.rglob(prefix + "[0-9]*")
            if p.is_file()
        ]
        require(len(group) == len(keys) and set(dict(group)) == keys, "Raw file set")
        files.append(dict(group))

    # Compare all time pairs without binary search. Compute distances via unit-vector chords.
    graph, degree = {}, Counter()
    for key in keys:
        t, lat, lon, year = info = origin(files[0][key])
        require(info == origin(files[1][key]) and 1992 <= year <= 2024, key)
        j = np.flatnonzero(abs(times - t) <= 30)
        chord = np.linalg.norm(xyz[j] - sphere(lat, lon), axis=1)
        dist = 12742 * np.arcsin(np.minimum(chord / 2, 1))
        edges = [(i, d) for i, d in zip(j, dist) if d <= 100]
        graph[key] = info, edges
        degree.update(i for i, _ in edges)

    stats, included, max_rel, tails = Counter(), {}, 0.0, 0
    perturbed = {}
    for row in entries:
        key = row["scardec"]
        (stamp, lat, lon, year), edges = graph[key]
        q, changed_bins = [], []
        for paths, field in zip(files, ("avg_sha256", "opt_sha256")):
            path = paths[key]
            require(digest(path) == row[field], "Raw hash " + key)
            t, r = np.loadtxt(path, skiprows=2, usecols=(0, 1), unpack=True)
            alt, original = integrate(t, r), bin_prefix(t, r)
            # Alter every post-cutoff amplitude and add a large sample just past 5 s
            # even when the file ends early. No raw files are modified.
            tails += int((t > 5).any())
            changed = bin_prefix(
                np.r_[t[t <= 5], 5.000001, t[t > 5] + 1.0],
                np.r_[r[t <= 5], 1.0e30, np.full((t > 5).sum(), 1.0e29)],
            )
            require(np.array_equal(original, changed), "Tail dependence " + key)
            changed_bins.append(changed)
            require((alt is None) == (original is None), "Eligibility " + key)
            if alt is not None:
                require(
                    np.allclose(original, alt, rtol=1e-11, atol=0.0), "Integral " + key
                )
                max_rel = max(
                    max_rel, float(np.max(abs(alt - original) / np.maximum(alt, 1.0)))
                )
            q.append(alt)
        mid, status = "", "ambiguous" if edges else "unmatched"
        if len(edges) == 1 and degree[edges[0][0]] == 1:
            i, d = edges[0]
            mid = ids[i]
            require(
                abs(float(row["distance_km"]) - d) <= 0.000051
                and abs(float(row["offset_s"]) - (times[i] - stamp)) <= 0.000051,
                "Offset " + key,
            )
            status = "prefix_qc" if any(a is None for a in q) else "included"
            if status == "included":
                included[mid] = (year, lat, (lon + 180) % 360 - 180, mw[i], q)
                perturbed[mid] = changed_bins
        require((mid, status) == (row["gcmt"], row["status"]), "Match " + key)
        stats[status] += 1
    require(dict(stats) == prov["counts"], "Provenance counts")
    with np.load(events, allow_pickle=False) as pack:
        require(pack["id"].tolist() == sorted(included), "Event order")
        for k, values in zip(
            ("year", "lat", "lon", "y", "q"),
            zip(*(included[i] for i in sorted(included))),
        ):
            expected = np.asarray(values)
            require(
                pack[k].shape == expected.shape
                and np.allclose(pack[k], expected, atol=0.0, rtol=1e-11),
                "Prepared " + k,
            )
    report = dict(
        **hashes,
        events_sha256=digest(events),
        scardec_pairs=len(entries),
        gcmt_rows=len(rows),
        time_pairs_compared=len(entries) * len(rows),
        counts=dict(stats),
        raw_files_hashed=2 * len(entries),
        tail_tests=2 * len(entries),
        files_with_original_samples_after_5s=tails,
        max_relative_bin_difference=max_rel,
        status="passed",
    )
    if predictions is not None:
        import nested

        data = nested.load(events)
        changed = np.asarray([perturbed[i] for i in data["id"]])
        require(np.array_equal(data["q"], changed), "Perturbed prepared inputs changed")
        data["q"] = changed
        ie, preds = nested.predict(data)
        with (predictions / "predictions.csv").open() as f:
            rows = list(csv.DictReader(f))
        saved = {
            (r["event_id"], r["model"], r["view"]): [float(r[k]) for k in nested.STAGES]
            for r in rows
        }
        require(
            len(rows) == len(saved) == len(ie) * len(preds), "Prediction table length"
        )
        worst = 0.0
        for (key, view), p in preds.items():
            original = np.array([saved[str(data["id"][i]), key, view] for i in ie])
            error = float(np.max(abs(p - original)))
            require(error <= 1.0e-8, "Perturbed predictions differ")
            worst = max(worst, error)
        report["nested_replay"] = {"predictions": len(rows) * 4, "max_abs_error": worst}
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("scardec_directory", "gcmt_csv", "prepared_directory"):
        p.add_argument(key, type=Path)
    p.add_argument(
        "--predictions", type=Path, help="Directory containing predictions.csv"
    )
    a = p.parse_args()
    print(
        json.dumps(
            audit(a.scardec_directory, a.gcmt_csv, a.prepared_directory, a.predictions),
            indent=2,
        )
    )
