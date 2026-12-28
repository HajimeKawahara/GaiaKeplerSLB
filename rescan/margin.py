"""Audit events just outside the isolated cut and weaker peaks on a common orbit."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import sys

import numpy as np

from slb.archive import PILOT, RESULTS, rows, write
from slb.inventory import contents, paths
from slb.orbits import path
from slb.timing import PHASES, align, compatible, crossings
from . import background, epoch, rednoise, rvdata, sb1
from .images import measure
from .review import load
from .repeats import visits
from .search import OUT, WORK, cached, record, roster


def misses(x):
    checks = dict(step=x["step"] > .35, other=x["other"] < .35, side=x["side"] < .26,
                  center=x["center_mad"] < .55, sn=min(x["sn"], x["wide_z"]) >= 8,
                  sap=x["wide_sap_z"] >= 3, shape=x["shape_delta"] >= -1, samples=x["n"] >= 6)
    assert x["isolated"] == all(checks.values())
    return " ".join(k for k in checks if not checks[k])


def test(job):
    k, orbits = job
    peaks = [dict(x, failed=misses(x)) for x in record(k)["peaks"] if "wide_ppm" in x]
    matches, selected = [], set()
    for sign in (1, -1):
        group = [x for x in peaks if x["sign"] == sign]
        if not group:
            continue
        c, w, a = np.array([[x["bkjd"], x["days"], x["wide_ppm"]] for x in group]).T
        near = np.array([len(x["failed"].split()) == 1 for x in group])
        for r in orbits:
            with np.load(path(r["solution"])) as d:
                use = np.flatnonzero(d["usable"])
                p, t = d["period"][use], d["t0"][use]
                values = (d["duration"][use], np.where(d["usable_wd"][use], 1e6*d["amplitude_wd"][use], 0.),
                          np.where(d["usable_nsbh"][use], 1e6*d["amplitude_point"][use], 0.))
            for shift in range(PHASES):
                i, j, cycle, dt = align(c, w, t+p*shift/PHASES, p)
                good = compatible(i, j, w, a, values)
                count = crossings(j[good], cycle[good], len(p))
                if good.any() and near[i[good]].any():
                    selected.add((sign, shift, "one"))
                if count.max() >= 2:
                    selected.add((sign, shift, "multiple"))
                if shift:
                    continue
                for ix in np.unique(i[good]):
                    x = group[ix]
                    good_ix = np.flatnonzero((ix == i) & good)
                    m = min(good_ix, key=lambda v: (-count[j[v]], abs(dt[v])))
                    uid = f'{k}-{x["section"]}-{x["mode"][0]}{sign*x["rank"]:+}'
                    matches.append(dict(number=k, event=uid, solution=r["solution"], kind=r["kind"],
                                        **x, hits=len(good_ix), draw=use[j[m]], period=p[j[m]], cycle=int(cycle[m]),
                                        residual=dt[m], joint=count[j[m]], follow=sign > 0 and
                                        (near[ix] or count[j[m]] >= 2)))
    return k, matches, selected


def scan():
    stars = roster()
    models = defaultdict(list)
    for h in rows(RESULTS/"orbits.csv"):
        if float(h["useful"] or 0) > 0:
            models[int(h["number"])].append(h)
    records, hits = [], defaultdict(set)
    with ProcessPoolExecutor(5) as pool:
        for k, group, choices in pool.map(test, sorted(models.items()), chunksize=8):
            records.extend(group)
            if k not in PILOT:
                for key in choices:
                    hits[stars[k]["mission"], *key].add(k)
    write(OUT/"margin.csv", records)
    summary = []
    for mission in ("Kepler", "K2"):
        for sign in (1, -1):
            for shift in range(PHASES):
                for rule in ("one", "multiple"):
                    group = hits[mission, sign, shift, rule]
                    summary.append(dict(mission=mission, sign=sign, shift=shift/PHASES, rule=rule, stars=len(group),
                                        targets=" ".join(map(str, sorted(group)))))
    write(OUT/"margin_shifts.csv", summary)
    print(len(records), "matching events by solution", flush=True)


def image(r):
    f = contents(int(r["number"]))[0][int(r["section"])][0]
    event = dict(event=r["event"], bkjd=float(r["bkjd"]), days=float(r["days"]))
    return next(measure(f, [event]))


def selected():
    source = {r["number"]: r["source_id"] for r in load("coverage")}
    return list({r["event"]: dict(r, source_id=source[r["number"]]) for r in load("margin")
                 if r["follow"] == "True"}.values())


def returns(r):
    data = cached(int(r["number"]), r["mode"])
    c = float(r["bkjd"])-float(r["residual"])
    others = [v for v in visits(data, c, float(r["period"]), float(r["days"])) if v["cycle"]]
    return dict(solution=r["solution"], draw=r["draw"], **background.compare(r), others=len(others),
                clear=sum(v["clear"] for v in others),
                absent=sum(v["z"] < 2 and .8*float(r["wide_ppm"]) > 5*v["err"] for v in others))


def orbit(sample, tag="margin", visits=None):
    rvdata.WORK = WORK/tag
    rvdata.fetch(sorted({int(r["source_id"]) for r in sample}), set(), tag+"_")
    sources = {r["source_id"]: r for r in load(tag+"_rv_sources")}
    spec = sb1.models()
    checks, vel = [], []
    for job in epoch.tasks(sample):
        r, star, h = job
        checks.extend(epoch.process(job))
        if r["number"] in spec:
            if "clock" in r:
                w = r["clock"], visits[r["clock"]], float(r["period"]), float(r["shape_duration"])
            else:
                w = r["event"], [float(r["bkjd"])], None, float(r["days"])
            f = sources[r["source_id"]]
            row = dict(r, rv_sha=f["sha256"], valid_rv=f["valid"])
            vel.append(sb1.fit(row, w, star, spec[r["number"]]))
    write(OUT/(tag+"_epoch.csv"), checks)
    write(OUT/(tag+"_sb1.csv"), vel)


if __name__ == "__main__":
    if "scan" in sys.argv:
        scan()
    sample = selected()
    print(len(sample), "windows", len({v["number"] for v in sample}), "stars", flush=True)
    if "pixels" in sys.argv:
        paths()
        with ThreadPoolExecutor(3) as pool:
            write(OUT/"margin_pixels.csv", list(pool.map(image, sample)))
    if "noise" in sys.argv:
        with ProcessPoolExecutor(5) as pool:
            photos = [r for r in sample if int(r["number"]) < 100000000]
            write(OUT/"margin_noise.csv", [v for z in pool.map(rednoise.analyze, photos) for v in z])
    if "returns" in sys.argv:
        write(OUT/"margin_returns.csv", [returns(r) for r in load("margin") if r["follow"] == "True"])
    if "orbit" in sys.argv:
        orbit(sample)
