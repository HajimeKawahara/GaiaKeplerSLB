"""Recover repeaters without using KOI, TCE or Gaia ephemerides."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import ctypes
from functools import lru_cache
import time

import numpy as np
from slb.archive import save
from .inputs import WORK, hosts, supplement, EXTRA
from .light import CAD, curve, paths
from .morph import shape
from .profile import local_noise, repeated
from .scan import contrasts
from .vet import coherent

# Width in cadences, time bin in cadences and maximum tested period in days.
SEARCH = {7: (2, 110.), 11: (4, 235.), 25: (8, 465.), 53: (17, 760.)}


@lru_cache(None)
def library():
    f = ctypes.CDLL(str(WORK/"ffa.so")).search
    f.argtypes = [np.ctypeslib.ndpointer(dtype=np.float32, ndim=2, flags="C_CONTIGUOUS"),
                  *([ctypes.c_int]*4),
                  np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")]
    f.restype = None
    return f


def trials(t, w, ok, z):
    width = w*CAD
    step, end = SEARCH[w]
    delta = step*CAD
    start = max(1., 8*width)
    first = int(np.ceil(start/delta))
    last = int(np.floor(min(end, (t[-1]-t[0])/2)/delta))
    if last <= first or ok.sum() < 100:
        return
    idx = np.rint((t[ok]-t[0])/delta).astype(int)
    count = np.bincount(idx)
    signal = np.bincount(idx, np.clip(z[ok], -6, 6)) / count.clip(min=1)
    valid = count >= max(1, step//2)
    signal[valid] -= np.mean(signal[valid])
    bins = np.ascontiguousarray(np.column_stack([signal*valid, valid]), dtype=np.float32)
    out = np.empty((last-first, 3))
    library()(bins, len(bins), first, last, 3, out)
    peaks = []
    for j in np.argsort(-out[:, 0]):
        score, per, offset = out[j]
        if score < 5.5 or len(peaks) == 5:
            break
        if any(abs(per-p) < .9*w/step*per/len(bins) for p in peaks):
            continue
        peaks.append(per)
        yield dict(period=per*delta, t=t[0]+offset*delta, width=width, score=score)


def run(k):
    dest = WORK/"blind"/f"{k}.json"
    if dest.exists():
        return
    data = curve(k)
    t, p, s, n, q = data
    noise = local_noise(p, q)
    result = []
    if len(t):
        for w, ok, _, _, z, _, _ in contrasts(*data):
            if w not in SEARCH:
                continue
            for r in trials(t, w, ok, z):
                a, P, d = r["t"], r["period"], r["width"]
                test = repeated(t, p, s, q, a, P, d, noise)
                keep = bool(coherent(test))
                m = shape(data, a, d, P) if keep else {}
                result.append(dict(r, keep=keep, **test,
                                   **{f"shape_{key}": value for key, value in m.items()}))
    save(dest, dict(kic=k, folds=result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stars", nargs="*", type=int)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--available", action="store_true")
    args = parser.parse_args()
    keys = args.stars or sorted(hosts() | supplement() | EXTRA, key=lambda k: k not in EXTRA)
    todo = [k for k in keys if not (WORK/"blind"/f"{k}.json").exists()
            and (not args.available or (WORK/"profiles"/f"{k}.json").exists())]
    paths()
    start = time.monotonic()
    print("Searching", len(todo), flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for i, _ in enumerate(pool.map(run, todo), 1):
            if i % 50 == 0 or i == len(todo):
                print(i, "elapsed", round(time.monotonic()-start), flush=True)
