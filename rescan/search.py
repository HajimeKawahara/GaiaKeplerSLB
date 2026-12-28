"""Blind, signed morphology pass over the original matched census and pilot."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import json
import time

import numpy as np

from slb.archive import CACHE, PILOT, RESULTS, rows, save
from slb.inventory import packages, paths
from slb.motion import detrend, neighbors
from slb.pulse import clean, load
from koifp.contacts import check, isolated
from koifp.light import CAD
from koifp.morph import shape
from koifp.profile import profile
from koifp.scan import contrasts, singles
from koifp.vet import strong

WORK = CACHE / "rescan"
OUT = RESULTS / "rescan"


def roster():
    return {int(r["number"]): r for r in rows(RESULTS/"coverage.csv")}


def inventory():
    """Use the published checksums for every FITS member, including the pilot."""
    files = defaultdict(dict)
    with gzip.open(RESULTS/"products.csv.gz", "rt") as stream:
        for r in csv.DictReader(stream):
            files[int(r["number"])][r["product"]] = r["sha256"]
    for r in rows(RESULTS/"pilot/files.csv"):
        n = int(r["number"])
        if n in PILOT:
            assert files[n].setdefault(r["product"], r["sha256"]) == r["sha256"]
    return files


def correction(d):
    """Keep the original K2 position model with a longer exclusion for wide pulses."""
    reg = neighbors(d)
    if reg is None:
        return
    keep, ix, basis, weight = reg
    weight = weight * (abs(d["time"][ix] - d["time"][keep, None]) > 2.65)
    live = (weight > 0).sum(axis=1) >= 10
    if live.sum() >= 80:
        return tuple(a[live] for a in (keep, ix, basis, weight))


def array(d, section, reg=None):
    t = d["time"]
    p, s = [(d[k]/np.median(d[k])-1)*1e6 for k in ("pdc", "sap")]
    cad = d["cadence"]
    if reg is not None:
        t, p, cad = (a[reg[0]] for a in (t, p, cad))
        s = detrend(d["sap"], reg)*1e6
    return t, p.astype("f4"), s.astype("f4"), cad.astype("i4"), np.full(len(t), section, "i2")


def join(parts):
    parts = sorted(parts, key=lambda r: r[0][0])
    values = tuple(np.concatenate(x) for x in zip(*parts))
    assert all(np.all(np.diff(values[j]) > 0) for j in (0, 3))
    return values


def doubles(data):
    return tuple(a.astype(float if k < 3 else int) for k, a in enumerate(data))


def cached(n, mode="native", sign=1):
    with np.load(WORK/mode/f"{n}.npz") as a:
        data = doubles(tuple(a[k] for k in "tpsnq"))
    if sign == -1:
        data[1][:] *= -1
        data[2][:] *= -1
    return data


def preliminary(data):
    """Return the original KOI peak list and count all testable center-width pairs."""
    t, p, s, n, q = data
    peaks, keep, valid = [], [], np.zeros(len(t), int)
    for w, ok, amp, sap, z, edge, noise in contrasts(*data):
        valid += ok
        peaks.extend(singles(t, w, amp, sap, z, edge, noise))
    for r in sorted(peaks, key=lambda r: -r["score"]):
        if all(abs(r["t"]-a["t"]) > .55*max(r["w"], a["w"])*CAD for a in keep):
            keep.append(r)
        if len(keep) == 80:
            break
    return keep, valid


def classify(data, r):
    t, p, s, n, q = data
    c, w = r["t"], r["w"]*CAD
    a = profile(t, p, s, c, w)
    if not a or not strong(a):
        return {}
    m = shape(data, c, w)
    out = dict(strong=True, z_fit=a["z"], z_sap=a["sap_z"])
    if m:
        v = check(data, dict(quarter=int(q[r["i"]]), **{"shape_"+k: y for k, y in m.items()}))
        out.update(center=m["center"], duration=m["duration"], fit_ppm=m["fit_ppm"],
                   fit_sn=m["fit_snr"], advantage=m["advantage"], alternative=m["alternative"])
        if v:
            v.pop("quarter")
            out.update(**v, isolated=bool(isolated(v)))
    return out


def run(job):
    k, expected = job
    files, parts = {}, defaultdict(list)
    for path in packages(k):
        for f, d in load(path, k):
            files[f["product"]] = f["sha256"]
            if f["status"] != "usable":
                continue
            parts["native"].append(array(d, f["section"]))
            if f["mission"] == "K2" and (reg := correction(d)) is not None:
                parts["motion"].append(array(d, f["section"], reg))
    assert files == expected, k
    scan(k, files, parts)


def scan(k, files, parts):
    records = []
    summary = dict(number=k, files=len(files), peaks=records)
    for mode, pieces in parts.items():
        raw = join(pieces)
        path = WORK/mode/f"{k}.npz"
        path.parent.mkdir(exist_ok=True, parents=True)
        np.savez(path, **dict(zip("tpsnq", raw, strict=True)))
        t, p, s, n, q = doubles(raw)
        for sign in (1, -1):
            data = t, sign*p, sign*s, n, q
            peaks, valid = preliminary(data)
            if sign == 1:
                summary[mode] = dict(retained=len(t), usable=len(pieces), valid=int(valid.sum()),
                                     searched=len(np.unique(q[valid > 0])))
            for rank, r in enumerate(peaks, 1):
                records.append(dict(mode=mode, sign=sign, rank=rank, section=int(q[r["i"]]),
                                    t=r["t"], w=r["w"], amp=r["a"], grid_z=r["z"],
                                    edge=r["edge"], score=r["score"], **classify(data, r)))
    save(WORK/"search"/f"{k}.json", clean(summary))


def record(n):
    return json.loads((WORK/"search"/f"{n}.json").read_text())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workers", type=int, default=12)
    ap.add_argument("numbers", type=int, nargs="*")
    args = ap.parse_args()
    paths()
    files = inventory()
    selected = args.numbers or sorted(roster().keys() | set(PILOT))
    todo = [(k, files[k]) for k in selected if not (WORK/"search"/f"{k}.json").exists()]
    start = time.monotonic()
    print("Starting", len(todo), flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for j, _ in enumerate(pool.map(run, todo, chunksize=3), 1):
            if j % 250 == 0 or j == len(todo):
                print(j, len(todo), todo[j-1][0], round(time.monotonic()-start), flush=True)
