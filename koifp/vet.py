"""Recheck positive windows without treating a dip on one side as a pulse."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import time

from slb.archive import save
from .inputs import WORK, hosts, supplement, EXTRA
from .light import CAD, curve
from .profile import profile, local_noise, repeated


def strong(r):
    return (r["n"] >= 4 and r["z"] >= 6 and r["sap_z"] >= 3 and
            r["drop"] > .62*r["amp"] and r["median"] > .5*r["amp"] and
            r["contrast"] > .45*r["amp"] and r["linear"] > .4*r["amp"] and
            r["fraction"] >= .75 and r["amp"] < 40000)


def coherent(r):
    return (r.get("sn", 0) >= 5.5 and r["drop_z"] >= 3 and
            r["sap"] > .20*r["amplitude"] and r["weak_side"] > .25*r["amplitude"] and
            min(r["positive"], r["sap_positive"]) >= .58*r["cycles"] and
            r["med"] > .25*r["amplitude"] and r["amplitude"] < 40000)


def evaluate(k):
    dest = WORK/"profiles"/f"{k}.json"
    if dest.exists():
        return
    data = json.loads((WORK/"windows"/f"{k}.json").read_text())
    t, p, s, n, q = curve(k)
    noise = local_noise(p, q)
    peaks = []
    for r in data["singles"]:
        v = profile(t, p, s, r["t"], r["w"]*CAD)
        if v and strong(v):
            peaks.append(dict(t=r["t"], w=r["w"], quarter=int(q[r["i"]]),
                              grid=r["z"], edge=r["edge"], **v))
    folds = []
    for r in data["folds"]:
        inv = r["name"].startswith("INV")
        for fixed in ([False, True] if inv else [False]):
            if not fixed and "t" not in r:
                continue
            c = r["epoch"] if fixed else r["t"]
            d = r["hours"]/24 if fixed else r["w"]*CAD
            v = repeated(t, p, s, q, c, r["period"], d, noise)
            folds.append(dict(name=r["name"], period=r["period"], t=c, width=d, fixed=fixed,
                              search="fixed" if fixed else r["search"],
                              keep=bool(coherent(v)), **v))
    save(dest, dict(kic=k, peaks=peaks, folds=folds))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--available", action="store_true")
    parser.add_argument("--workers", type=int, default=12)
    args = parser.parse_args()
    keys = hosts() | supplement() | EXTRA
    todo = [k for k in sorted(keys, key=lambda k: k not in EXTRA)
            if not (WORK/"profiles"/f"{k}.json").exists() and
            (not args.available or (WORK/"windows"/f"{k}.json").exists())]
    start = time.monotonic()
    print("Vetting", len(todo), flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for i, _ in enumerate(pool.map(evaluate, todo), 1):
            if i % 200 == 0 or i == len(todo):
                print(i, "elapsed", round(time.monotonic()-start), flush=True)


if __name__ == "__main__":
    main()
