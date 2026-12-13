"""Build a matched event table from the original public catalogs. No network or extraction."""
import argparse
import bisect
import calendar
import csv
import datetime as dt
import gzip
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

VIEWS = ("average", "optimal")
PILOT_CSV_SHA256 = "95b45908a5bdfa6f933ec0a51f2da094ae6d2edcdf386e007c8a164dbb9bff83"


def read_pilot_csv(path):
    """D'Alessandro v1.0.0, data/gcmt_1976_2024.csv. Use reference origins only."""
    if filehash(path) != PILOT_CSV_SHA256:
        raise ValueError("Expected the unmodified GCMT CSV from doi:10.5281/zenodo.21404515")
    rows = []
    with path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            origin = dt.datetime.fromisoformat(row["origin_time"])
            if origin.utcoffset() != dt.timedelta(0):
                raise ValueError("Expected a UTC reference origin")
            moment_nm = float(row["scalar_moment_dyne_cm"]) * 1e-7
            mw = (2.0/3) * (math.log10(moment_nm) - 9.1)
            lat, lon = float(row["latitude"]), float(row["longitude"])
            if not (-90 <= lat <= 90 and -180 <= lon <= 180 and
                    math.isfinite(mw) and abs(mw - float(row["mw"])) < 1e-10):
                raise ValueError("Invalid coordinates or magnitude for " + row["event_id"])
            rows.append((origin.timestamp(), lat, lon, row["event_id"], mw))
    if len(rows) != 67270 or len({r[3] for r in rows}) != len(rows):
        raise ValueError("Unexpected or duplicate pilot rows")
    return sorted(rows)


def time_s(year, month, day, hour, minute, second):
    base = dt.datetime(*map(int, (year, month, day, hour, minute)))
    return calendar.timegm(base.timetuple()) + float(second)


def read_ndk(path):
    """Standard GCMT records. Reference hypocenter on line 1, scalar moment on line 5."""
    handle = gzip.open if path.suffix == ".gz" else open
    rows = []
    with handle(path, "rt", encoding="latin1") as f:
        for line in f:
            if not line.strip():
                continue
            name, centroid, tensor, axes = [f.readline().rstrip("\n") for _ in range(4)]
            if not axes or not centroid.startswith("CENTROID"):
                raise ValueError("Expected a standard five-line NDK entry at " + line.strip())
            date = line[5:15].split("/")
            if int(date[0]) < 1991 or int(date[0]) > 2025:
                continue
            instant = time_s(*date, *line[16:26].split(":"))
            mantissa, exponent = float(axes[49:56]), int(tensor[:2])
            mw = (2.0 / 3) * (math.log10(mantissa) + exponent - 16.1)
            rows.append((instant, float(line[27:33]), float(line[34:41]), name[:16].strip(), mw))
    if not rows or len({r[3] for r in rows}) != len(rows):
        raise ValueError("Empty or duplicate GCMT catalog. Use only the standard combined release.")
    return sorted(rows)


def d_km(a, b):
    la, lb = map(math.radians, (a[1], b[1]))
    delta = math.radians(a[2] - b[2])
    v = math.sin((la-lb)/2)**2 + math.cos(la)*math.cos(lb)*math.sin(delta/2)**2
    return 12742 * math.asin(math.sqrt(min(1, v)))


def pair(sc, gc):
    """Degree-one on both sides of the time/distance candidate graph, before any prefix QC."""
    times = [x[0] for x in gc]
    edges = []
    for x in sc:
        lo = bisect.bisect_left(times, x[0] - 30)
        hi = bisect.bisect_right(times, x[0] + 30)
        edges.append([j for j in range(lo, hi) if d_km(x, gc[j]) <= 100])
    deg = Counter(j for group in edges for j in group)
    return [e[0] if len(e) == 1 and deg[e[0]] == 1 else
            ("ambiguous" if e else "unmatched") for e in edges]


def sc_header(path):
    with path.open("rt", encoding="latin1") as f:
        fields = f.readline().split()
    year = int(fields[0])
    t = time_s(*fields[:6])
    lat, lon = map(float, fields[6:8])
    if not (-90 <= lat <= 90 and -180 <= lon <= 360 and math.isfinite(t)):
        raise ValueError("Bad location or origin in " + path.name)
    return t, lat, (lon+180) % 360 - 180, year


def bin_prefix(t, r):
    """Only retained samples at 0 <= t <= 5 enter features and coverage checks."""
    mask = (t >= 0) & (t <= 5)
    t, r = t[mask], r[mask]
    if len(t) < 2 or not np.isfinite(r).all() or np.any(np.diff(t) <= 0):
        return None
    if np.diff(np.r_[0., t, 5.]).max() > 0.250000000001:
        return None
    grid = np.unique(np.r_[np.arange(11)*0.5, t])
    values = np.interp(grid, t, np.maximum(r, 0.0))
    area = np.diff(grid) * (values[:-1] + values[1:]) / 2
    bins = np.add.reduceat(area, np.searchsorted(grid, np.arange(10)*0.5))
    if not np.isfinite(bins).all() or bins[-2:].sum() <= 0:
        return None
    return bins


def read_curve(path):
    data = np.loadtxt(path, skiprows=2, usecols=(0, 1), ndmin=2)
    return bin_prefix(*data.T)


def filehash(path):
    with path.open("rb") as f:
        h = hashlib.sha256()
        for piece in iter(lambda: f.read(2**20), b""):
            h.update(piece)
        return h.hexdigest()


def build(root, ndk, out, *, pilot_csv=False):
    root, ndk, out = map(Path, (root, ndk, out))
    out.mkdir(exist_ok=True, parents=True)
    gc = read_pilot_csv(ndk) if pilot_csv else read_ndk(ndk)
    # Take the union so an event with only one reconstruction can still make a match ambiguous.
    table = {}
    for v, pattern in enumerate(("fctmoysource_", "fctoptsource_")):
        for file in sorted(root.rglob(pattern+"*")):
            if not file.is_file() or file.name.endswith((".pdf", ".png")):
                continue
            uid = file.name[len(pattern):]
            if not uid[:8].isdigit():
                continue
            rec = table.setdefault(uid, [None, None])
            if rec[v] is not None:
                raise ValueError("Duplicate SCARDEC file for "+uid)
            rec[v] = file
    sc = []
    for uid, files in sorted(table.items()):
        info = [sc_header(p) for p in files if p is not None]
        if len(set(info)) != 1:
            raise ValueError("Paired headers disagree for "+uid)
        if 1992 <= info[0][3] <= 2024:
            sc.append((*info[0], uid, files))
    if not sc:
        raise ValueError("No matching SCARDEC files. Use the unpacked revised catalog.")
    records, counts = [], Counter()
    with (out/"manifest.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(["scardec","gcmt","status","offset_s","distance_km","avg_sha256","opt_sha256"])
        for event, match in zip(sc, pair(sc, gc)):
            t, lat, lon, year, uid, files = event
            mid, delta, dist = "", "", ""
            if isinstance(match, str):
                reason = match
            else:
                g = gc[match]
                mid, delta, dist = g[3], round(g[0]-t, 4), round(d_km(event,g), 4)
                if None in files:
                    reason = "missing_view"
                else:
                    q = [read_curve(p) for p in files]
                    if any(a is None for a in q):
                        reason = "prefix_qc"
                    else:
                        reason = "included"
                        records.append((mid, year, lat, lon, g[4], q))
            counts[reason] += 1
            writer.writerow([uid, mid, reason, delta, dist, *[filehash(p) if p else "" for p in files]])
    if not records:
        raise ValueError("No retained matches. Check catalog versions and manifest.csv.")
    data = dict(zip(("id","year","lat","lon","y","q"), map(np.asarray,zip(*sorted(records)))))
    np.savez_compressed(out/"events.npz", **data)
    provenance = dict(counts=dict(counts),
                      manifest_sha256=filehash(out/"manifest.csv"), scardec_events=len(sc))
    provenance["gcmt_csv_sha256" if pilot_csv else "ndk_sha256"] = filehash(ndk)
    if pilot_csv:
        provenance.update(gcmt_source="10.5281/zenodo.21404515, gcmt_1976_2024.csv",
                          gcmt_rows=len(gc))
    (out/"provenance.json").write_text(json.dumps(provenance,indent=2)+"\n")
    return provenance


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scardec_directory")
    parser.add_argument("gcmt_ndk")
    parser.add_argument("output_directory")
    parser.add_argument("--pilot-csv", action="store_true",
                        help="Pass the pinned 1976-2024 GCMT CSV instead of the standard NDK")
    a = parser.parse_args()
    print(build(a.scardec_directory, a.gcmt_ndk, a.output_directory, pilot_csv=a.pilot_csv))
