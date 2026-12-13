"""Diagnostic simulations. The processing control is deliberately idealized."""
import argparse
import json
from pathlib import Path

import numpy as np

from evaluate import load, replay, score, knn


def simulate(case, n=5000, seed=9623):
    rng = np.random.default_rng(seed)
    year = rng.integers(1992,2025,n)
    lat,lon = rng.uniform(-65,65,n),rng.uniform(-180,180,n)
    size = rng.choice([-1.,1.],n)
    nuisance = rng.choice([-1.,1.],n)
    logq = rng.uniform(16.9,17.7,n)
    tail = rng.uniform(.22,.37,n)
    # Given total and final-second share, the null has no shape dependence on size.
    y = 6.7+.40*(logq-17.3)+.42*size+rng.normal(0,.035,n)
    shape = size if case=="planted" else nuisance
    if case not in ("null","planted","artifact"):
        raise ValueError(case)
    q = []
    for _ in range(2):
        early = np.array([1.,2.,4.,6.,7.,9.,10.,11.])[None,:]
        early = early * np.exp(.36*shape[:,None]*np.linspace(-1,1,8)
                               +rng.normal(0,.04,(n,8)))
        early /= early.sum(axis=1,keepdims=True)
        if case=="artifact":
            # A size-dependent resolution floor followed by area normalization.
            # The latent early shape is exactly the null's, before this step.
            early[early < np.where(size>0,.12,.005)[:,None]] = 0
            early /= early.sum(axis=1,keepdims=True)
        fraction = np.column_stack([early*(1-tail[:,None]),tail*.48,tail*.52])
        q.append(10**logq[:,None]*fraction)
    return dict(id=np.array(["S%06d"%i for i in range(n)]),year=year,lat=lat,lon=lon,
                q=np.stack(q,axis=1),y=y)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory")
    args = parser.parse_args()
    out = Path(args.directory)
    out.mkdir(parents=True,exist_ok=True)
    summary = {"scope":"Synthetic pipeline checks only. No observed earthquake data.",
               "seed":9623,"n_per_case":5000,"scenarios":{}}
    for case in ("null","planted","artifact"):
        path = out/(case+".npz")
        np.savez_compressed(path,**simulate(case))
        d = load(path)
        a,p = replay(d,knn)
        s = score(d,a,p)
        summary["scenarios"][case] = {k:v for k,v in s.items() if k!="contrasts"}
        (out/(case+".json")).write_text(json.dumps(s,indent=2)+"\n")
    print(json.dumps(summary,indent=2))


if __name__=="__main__":
    main()
