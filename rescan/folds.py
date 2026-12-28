"""Test repeats without an epoch, both blindly and at the published Gaia periods."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import time

import numpy as np
from koifp.blind import SEARCH, trials
from koifp.morph import shape
from koifp.profile import local_noise, repeated
from koifp.review import priority, pulse
from koifp.scan import contrasts, folded
from koifp.vet import coherent
from slb.archive import save
from slb.pulse import clean
from slb.timing import jobs
from .search import CAD, WORK, cached


def evaluate(data, r, noise):
    t, p, s, _, q = data
    c, P, w = r["t"], r["period"], r["width"]
    stat = repeated(t, p, s, q, c, P, w, noise)
    if not coherent(stat):
        return
    m = shape(data, c, w, P)
    result = dict(r, **stat, **{"shape_"+k: v for k, v in m.items()})
    return dict(result, selected=priority(result) if r["method"] == "blind" else pulse(result))


def compact(k, mode, sign):
    """Map split campaigns to consecutive sections for the Kepler profile tools."""
    t, p, s, n, q = cached(k, mode, sign)
    labels, q = np.unique(q, return_inverse=True)
    assert len(labels) <= 18
    return t, p, s, n, q


def scan(job):
    k, solutions, sign = job
    native = compact(k, "native", sign)
    t = native[0]
    scales, candidates, models = [], [], []
    for w, ok, _, _, z, _, _ in contrasts(*native):
        scales.append((w, ok, z))
        if w in SEARCH:
            candidates.extend(dict(method="blind", **a) for a in trials(t, w, ok, z))
    blind = len(candidates)
    tested = 0
    for h in solutions:
        P = float(h["period"] or 0)
        if h["status"] != "ok" or not 1 <= P <= np.ptp(t):
            continue
        tested += 1
        r = folded(t, P, t[0], scales).get("all")
        if r:
            candidates.append(dict(method=h["solution"], t=r["t"], period=P,
                                   width=CAD*r["w"], score=r["z"]))
    for mode in ("native", "motion"):
        if mode == "motion" and not (WORK/mode/f"{k}.npz").exists():
            continue
        data = native if mode == "native" else compact(k, mode, sign)
        noise = local_noise(data[1], data[-1])
        for r in candidates:
            test = evaluate(data, r, noise)
            if test:
                models.append(dict(mode=mode, **test))
    folder = "folds" if sign == 1 else "inverted_folds"
    save(WORK/folder/f"{k}.json", clean(dict(number=k, blind=blind, tested=tested,
                                           scorable=len(candidates)-blind, folds=models)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("--inverted", action="store_true")
    args = ap.parse_args()
    sign = -1 if args.inverted else 1
    folder = "inverted_folds" if args.inverted else "folds"
    sol = jobs()
    keys = sorted(int(f.stem) for f in (WORK/"search").glob("*.json")
                  if (WORK/"native"/(f.stem+".npz")).exists() and not (WORK/folder/f.name).exists())
    start = time.monotonic()
    print("Folding", len(keys), flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for j, _ in enumerate(pool.map(scan, ((k, sol[k], sign) for k in keys), chunksize=2), 1):
            if j % 100 == 0 or j == len(keys):
                print(j, len(keys), keys[j-1], round(time.monotonic()-start), flush=True)
