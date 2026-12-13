"""Reference replay and paired scoring for the five-second rupture problem."""
import argparse
import csv
import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

VIEWS = ("average", "optimal")
MODES = ("full", "late")
COLS = ("id", "view", "mode", "ablation", "history")
KS = (5, 10, 20, 40, 80)


def load(path):
    with np.load(path, allow_pickle=False) as pack:
        d = {key: pack[key] for key in ("id","year","lat","lon","y","q")}
    n = len(d["id"])
    if not n or len(set(d["id"])) != n or d["q"].shape != (n, 2, 10):
        raise ValueError("Empty, duplicate, or malformed event table")
    if any(d[k].shape != (n,) for k in ("year","lat","lon","y","id")):
        raise ValueError("Malformed event attributes")
    if any(not np.isfinite(d[k]).all() for k in ("year","lat","lon","y","q")):
        raise ValueError("Nonfinite event data")
    if (d["q"] < 0).any() or (d["q"][:,:,-2:].sum(axis=2) <= 0).any():
        raise ValueError("Invalid moment bins")
    if np.any((d["year"] < 1992) | (d["year"] > 2024)):
        raise ValueError("Year out of range")
    i = np.clip(np.floor((d["lat"]+90)/10).astype(int),0,17)
    j = np.floor(((d["lon"]+180)%360)/10).astype(int)
    d["block"] = 36*i+j
    d["fold"] = (i+2*j)%5
    return d


def features(q, mode):
    total = q.sum(axis=1,keepdims=True)
    state = np.log10(np.column_stack([total, q[:,8:].sum(axis=1)]))
    fractions = q/total
    return state, np.column_stack([state, fractions[:, 0 if mode=="full" else 4:]])


def knn(xt, yt, xv, yv, xe):
    """Uniform kNN. Select k on validation only, then refit on train plus validation."""
    def pred(x, y, z, choices):
        std = x.std(axis=0)
        std[std == 0] = 1
        x, z = x/std, z/std
        out = []
        for start in range(0, len(z), 64):
            dz = z[start:start+64,None,:] - x[None,:,:]
            idx = np.argsort(np.einsum("ijk,ijk->ij",dz,dz), axis=1, kind="stable")
            s = y[idx[:,:max(choices)]].cumsum(axis=1)
            out.append(s[:,np.asarray(choices)-1]/np.asarray(choices))
        return np.vstack(out)
    candidates = [k for k in KS if k<=len(yt)]
    if not candidates or not len(yv):
        raise ValueError("Insufficient training/validation events")
    scores = ((pred(xt,yt,xv,candidates)-yv[:,None])**2).mean(axis=0)
    k = candidates[int(scores.argmin())]
    return pred(np.vstack([xt,xv]),np.r_[yt,yv],xe,[k])[:,0]


def replay(d, model=None):
    """Trusted local models only. No metadata or held-out labels are arguments."""
    test = d["year"] >= 2019
    if not test.any():
        raise ValueError("No test events")
    anchor, proposed = {}, {}
    for f in range(5):
        other = d["fold"] != f
        masks = (other & (d["year"] <= 2014), other & (d["year"] >= 2015) & ~test,
                 (d["fold"]==f) & test)
        rng = np.random.default_rng(1500+f)
        a,b,c = [rng.permutation(np.flatnonzero(m)) for m in masks]
        if not len(c) or len(a) < 5 or not len(b):
            raise ValueError("Empty or undersized split in fold "+str(f))
        def call(func, x):
            p = np.asarray(func(x[a].copy(),d["y"][a].copy(),x[b].copy(),
                                d["y"][b].copy(),x[c].copy()),dtype=float)
            if p.shape != (len(c),) or not np.isfinite(p).all():
                raise ValueError("Expected one finite prediction for each test event")
            return p
        for vi,v in enumerate(VIEWS):
            state,_ = features(d["q"][:,vi],"full")
            ref = call(knn,state)
            reduced = call(model,state) if model else None
            for mode in MODES:
                _, x = features(d["q"][:,vi],mode)
                augmented = call(model,x) if model else None
                for j,k in enumerate(c):
                    key = (str(d["id"][k]),v,mode)
                    anchor[key] = ref[j]
                    if model:
                        proposed[key] = (reduced[j],augmented[j])
    return anchor,proposed


def read_predictions(path, expected):
    found, reduced = {}, {}
    with open(path,encoding="utf-8",newline="") as f:
        reader = csv.reader(f)
        if tuple(next(reader,[])) != COLS:
            raise ValueError("Bad CSV header")
        for row in reader:
            if len(row) != len(COLS):
                raise ValueError("Malformed CSV row")
            key = tuple(row[:3])
            if key not in expected or key in found:
                raise ValueError("Unknown or repeated key "+str(key))
            values = tuple(map(float,row[3:]))
            if not np.isfinite(values).all() or max(map(abs,values))>1e10:
                raise ValueError("Nonfinite or numerically invalid prediction")
            if reduced.setdefault(key[:2],values[0]) != values[0]:
                raise ValueError("Ablation changed across history modes")
            found[key] = values
    if set(found) != set(expected):
        raise ValueError("Missing predictions")
    return found


def write_predictions(path,pred):
    with open(path,"w",encoding="utf-8",newline="") as stream:
        out = csv.writer(stream)
        out.writerow(COLS)
        for k in sorted(pred):
            out.writerow([*k,*pred[k]])


def intervals(delta, blocks, seed=512, reps=10000):
    """Paired block bootstrap band for a fixed panel of losses, without refitting."""
    u,g = np.unique(blocks,return_inverse=True)
    if len(u)<2:
        raise ValueError("Need at least two occupied blocks")
    n = np.bincount(g)
    sums = np.zeros((len(u),delta.shape[1]))
    np.add.at(sums,g,delta)
    rng = np.random.default_rng(seed)
    mu = delta.mean(0)
    dev = []
    for a in range(0,reps,256):
        take = rng.integers(len(u),size=(min(256,reps-a),len(u)))
        means = sums[take].sum(1)/n[take].sum(1)[:,None]
        dev.extend(np.abs(means-mu).max(axis=1))
    radius = float(np.quantile(dev,.95,method="higher"))
    return mu, radius


def score(d, anchor, pred):
    ix = np.flatnonzero(d["year"]>=2019)
    y,block = d["y"][ix],d["block"][ix]
    names, deltas, results = [],[],{}
    high = y>=7
    for v in VIEWS:
        for mode in MODES:
            keys = [(str(i),v,mode) for i in d["id"][ix]]
            fixed = np.array([anchor[k] for k in keys])
            reduced,full = np.array([pred[k] for k in keys]).T
            loss = (full-y)**2
            for label,base in (("reference",fixed),("ablation",reduced)):
                name = "/".join((v,mode,label))
                e = (base-y)**2
                diff = e-loss
                deltas.append(diff)
                names.append(name)
                results[name] = dict(base_mse=float(e.mean()),history_mse=float(loss.mean()),
                                     gain_mw_ge_7=float(diff[high].mean()) if high.any() else None)
    delta = np.column_stack(deltas)
    gain,r = intervals(delta,block)
    for name,z in zip(names,gain):
        results[name].update(gain=float(z),band=[float(z-r),float(z+r)])
    worst = float(gain.min())
    return {"n_test":len(ix),"n_mw_ge_7":int(high.sum()),"blocks":len(np.unique(block)),
            "test_fold_counts":np.bincount(d["fold"][ix],minlength=5).tolist(),
            "units":"squared magnitude","worst_gain":worst,"joint_radius":r,
            "worst_band":[worst-r,worst+r],"all_lower_endpoints_positive":bool(worst>r),
            "contrasts":results}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("events")
    p.add_argument("predictions")
    p.add_argument("--write-example",action="store_true",help="Write predictions using kNN for both fits")
    p.add_argument("--trusted-model",help="Replay trusted local Python fit_predict and check CSV if it exists")
    a = p.parse_args()
    if a.write_example and a.trusted_model:
        p.error("Choose one model")
    fun = knn if a.write_example else None
    if a.trusted_model:
        spec = importlib.util.spec_from_file_location("candidate",a.trusted_model)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        fun = module.fit_predict
    d = load(a.events)
    anchor, replayed = replay(d,fun)
    path = Path(a.predictions)
    if fun and not path.exists():
        write_predictions(path,replayed)
    pred = read_predictions(path,anchor)
    if fun:
        if any(not np.allclose(pred[k],v,rtol=0,atol=1e-8) for k,v in replayed.items()):
            raise ValueError("Prediction replay mismatch")
    report = score(d,anchor,pred)
    report["replay"] = "example" if a.write_example else ("trusted model" if fun else "scores only")
    report["sha256"] = {name:hashlib.sha256(Path(fn).read_bytes()).hexdigest()
                        for name,fn in (("events",a.events),("predictions",a.predictions),
                                        ("model",a.trusted_model)) if fn}
    print(json.dumps(report,allow_nan=False,indent=2))


if __name__=="__main__":
    main()
