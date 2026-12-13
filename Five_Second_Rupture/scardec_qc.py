"""Audit SCARDEC eligibility before Global CMT matching. No models or test outcomes."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path

import numpy as np

import prepare


def inspect_curve(path):
    with path.open(encoding="latin1") as stream:
        next(stream)
        mw = float(next(stream).split()[2])
        t, r = np.loadtxt(stream, usecols=(0, 1), ndmin=2).T
    if not np.isfinite(mw):
        raise ValueError("Invalid SCARDEC magnitude in " + path.name)
    # Actual eligibility is defined only by prepare.py. Classify failures independently.
    bins = prepare.bin_prefix(t, r)
    keep = (t >= 0) & (t <= 5)
    t, r = t[keep], r[keep]
    if len(t) < 2 or not np.isfinite(r).all() or np.any(np.diff(t) <= 0):
        reason = "invalid_or_too_short"
    else:
        gaps = np.diff(np.r_[0., t, 5.]) > 0.250000000001
        if gaps.any():
            reason = "end_gap" if gaps[-1] and gaps.sum() == 1 else "other_gap"
        else:
            # Positive integral on [4,5] iff a positive knot contributes over that interval.
            tail = np.r_[4., t[t > 4]]
            positive = np.interp(tail, t, np.maximum(r, 0.)).max() > 0
            reason = "pass" if positive else "zero_4_to_5"
    if (reason == "pass") != (bins is not None):
        raise ValueError("Diagnostic disagrees with prepare.bin_prefix for " + path.name)
    return mw, reason


def summarize(counts):
    total = sum(counts.values())
    passed = counts["pass"]
    return dict(events=total, passed=passed, fraction_passed=round(passed / total, 5),
                excluded={key: n for key, n in sorted(counts.items()) if key != "pass"})


def audit(root):
    pairs = defaultdict(dict)
    for name, prefix in zip(prepare.VIEWS, ("fctmoysource_", "fctoptsource_")):
        for p in root.rglob(prefix + "*"):
            uid = p.name[len(prefix):]
            if not p.is_file() or p.name.endswith((".pdf", ".png")) or not uid[:8].isdigit():
                continue
            if name in pairs[uid]:
                raise ValueError("Duplicate SCARDEC file for " + uid)
            pairs[uid][name] = p

    overall, joint = Counter(), Counter()
    periods, bands = defaultdict(Counter), defaultdict(Counter)
    fingerprint = hashlib.sha256()
    for uid, views in sorted(pairs.items()):
        info = {prepare.sc_header(p) for p in views.values()}
        if len(info) != 1:
            raise ValueError("Different event headers for " + uid)
        year = info.pop()[3]
        if not 1992 <= year <= 2024:
            continue
        for p in views.values():
            fingerprint.update((p.name + " " + prepare.filehash(p) + "\n").encode())
        data = {key: inspect_curve(p) for key, p in views.items()}
        magnitudes = {item[0] for item in data.values()}
        if len(magnitudes) != 1:
            raise ValueError("Different SCARDEC magnitudes for " + uid)
        mw = magnitudes.pop()
        statuses = [data[v][1] if v in data else "missing" for v in prepare.VIEWS]
        joint[" / ".join(statuses)] += 1
        failed = sorted(set(statuses) - {"pass"})
        status = " + ".join(failed) if failed else "pass"
        era = "1992-2014" if year <= 2014 else "2015-2018" if year <= 2018 else "2019-2024"
        band = ("Mw < 6" if mw < 6 else "6 <= Mw < 6.5" if mw < 6.5 else
                "6.5 <= Mw < 7" if mw < 7 else "7 <= Mw < 8" if mw < 8 else "Mw >= 8")
        overall[status] += 1
        periods[era][status] += 1
        bands[band][status] += 1
    if not overall:
        raise ValueError("No 1992-2024 SCARDEC files found")
    return {
        "scope": "SCARDEC only, before matching. Header Mw is descriptive and never a predictor or a Global CMT label.",
        "definitions": {
            "pass": "Both reconstructions pass prepare.bin_prefix.",
            "end_gap": "Only the final gap, from the last retained sample to 5 s, exceeds 0.25 s.",
            "zero_4_to_5": "Coverage passes but integrated nonnegative moment rate over 4-5 s is zero.",
        },
        "input_manifest_sha256": fingerprint.hexdigest(),
        "overall": summarize(overall),
        "average / optimal": dict(sorted(joint.items())),
        "by_year": {key: summarize(c) for key, c in sorted(periods.items())},
        "by_scardec_mw": {key: summarize(c) for key, c in sorted(bands.items())},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scardec_directory", type=Path)
    print(json.dumps(audit(parser.parse_args().scardec_directory), indent=2, allow_nan=False))
