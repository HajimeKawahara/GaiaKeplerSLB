"""Check the effect of rolling-band flags in sections that lost most of their data."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import json
import sys

import numpy as np

from koifp.pixels import test
from koifp.review import centered, geometry
from slb.archive import DATA, RESULTS, get, rows, write
from slb.inventory import contents, packages, paths
from slb.pixels import ROLLING, read
from slb.pulse import clean, light, load, sections
from slb.timing import jobs
from . import archive, folds, repeats, search
from .follow import channel
from .images import selected
from .search import OUT, WORK


def targets():
    stars = {int(r["number"]): r for r in rows(OUT/"coverage.csv")}
    entries = defaultdict(dict)
    with gzip.open(RESULTS/"products.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            k = int(r["number"])
            if 2*int(r["clean"]) < int(r["finite"]) or stars[k]["any_searched"] == "False":
                entries[k][r["product"]] = r
    return entries


def scan(job):
    k, files, models = job
    mission = "Kepler" if k < 100000000 else "K2"
    # Use the original mask on all other sections of the same star.
    info, flagged, parts = [], {}, defaultdict(list)
    for path in packages(k):
        for name, sha, source in sections(path, k):
            part = "" if mission == "Kepler" else int(path.stem.split("-c")[1].split("_")[0])
            data, meta = light.extract(source, dict(number=k, mission=mission), part)
            q = meta["section"]
            data["time"] += 2167.
            old = light.which(data)
            if name in files:
                r = files[name]
                assert sha == r["sha256"] and old.sum() == int(r["clean"])
                data["flags"] &= ~ROLLING
            status = light.assess(data)
            use = light.which(data)
            if name in files:
                flagged[q] = data["time"][use & ~old]
                info.append(dict(r, added=len(flagged[q]), status_after=status["status"], after=status["retained"]))
            if status["status"] != "usable":
                continue
            d = {a: v[use] for a, v in data.items()}
            parts["native"].append(search.array(d, q))
            if mission == "K2" and (reg := search.correction(d)) is not None:
                parts["motion"].append(search.array(d, q, reg))
    assert len(info) == len(files)
    if not parts or not any(map(len, flagged.values())):
        return info, [], [], []
    search.scan(k, files, parts)
    data = search.record(k)
    for r in info:
        r.update(valid=data["native"]["valid"], motion_valid=data.get("motion", {}).get("valid", 0))

    def count(q, c, d):
        t = flagged.get(q)
        return 0 if t is None else int((abs(t-c)<d/2).sum())

    events, periods, visits = [], [], []
    for r in selected(data):
        n = count(r["section"], r["bkjd"], r["days"])
        if n:
            r.update(event="R"+r["event"], flagged=n, **geometry([h for h in models if h["status"]=="ok"], r))
            events.append(r)
    for sign, folder in ((1, "folds"), (-1, "inverted_folds")):
        folds.scan((k, models, sign))
        trial = json.loads((search.WORK/folder/f"{k}.json").read_text())
        for r in trial["folds"]:
            if not r["selected"]:
                continue
            d = r["shape_duration"]
            curves = search.cached(k, r["mode"], sign)
            v = list(repeats.visits(curves, r["shape_center"], r["period"], d))
            for z in v:
                z["flagged"] = count(z["section"], z["bkjd"], d)
            if not any(z["flagged"] for z in v):
                continue
            key = f"R{k}-P{len(periods)+1}"
            periods.append(dict(r, number=k, clock=key, sign=sign, checked=len(v),
                                clear=sum(x["clear"] for x in v), flagged=sum(x["flagged"]>0 for x in v),
                                **repeats.agreement(models, r, v)))
            visits.extend(dict(clock=key, number=k, **x) for x in v)
    return clean([info, events, periods, visits])


def pixels(job):
    (k,q), group = job
    meta = contents(k)[0][q][0]
    if k < 100000000:
        name = meta["product"].replace("_llc.fits", "_lpd-targ.fits.gz")
        rel = f"target_pixel_files/{k//100000:04d}/{k:09d}/" + name
        get("https://stpubdata.s3.amazonaws.com/kepler/public/"+rel, DATA/"kepler"/rel)
    a = read(meta, allow=ROLLING)
    out = []
    for key, c, d in group:
        z = test(a, c, d)
        out.append(dict(event=key, number=k, section=q, channel=meta["channel"], bkjd=c, days=d,
                        product=a.file, pixel_ok=centered(z), **z))
    return out


def windows():
    data = defaultdict(list)
    for r in rows(OUT/"rolling_events.csv"):
        if r["sign"] == "1":
            data[int(r["number"]),int(r["section"])].append((r["event"],float(r["bkjd"]),float(r["days"])))
    pos = {r["clock"]: float(r["shape_duration"]) for r in rows(OUT/"rolling_periods.csv")
           if r["sign"] == "1" and int(r["clear"]) >= 2}
    for r in rows(OUT/"rolling_cycles.csv"):
        key = r["clock"]
        if key in pos and r["clear"] == "True" and int(r["flagged"]):
            data[int(r["number"]),int(r["section"])].append((key+"/"+r["cycle"], float(r["bkjd"]), pos[key]))
    return data


def comparison(k):
    if (search.WORK/"native"/f"{k}.npz").exists():
        return search.cached(k)
    with np.load(WORK/"native"/f"{k}.npz") as f:
        return search.doubles(tuple(f[a] for a in "tpsnq"))


def peers():
    by_channel = defaultdict(set)
    with gzip.open(RESULTS/"products.csv.gz", "rt") as f:
        for r in csv.DictReader(f):
            k = int(r["number"])
            if r["status"] == "usable" or (search.WORK/"native"/f"{k}.npz").exists():
                by_channel[r["section"],r["channel"]].add(k)
    for r in rows(OUT/"rolling_pixels.csv"):
        ids = sorted(by_channel[r["section"],r["channel"]])
        p = channel(r, ids, comparison)
        z = np.array([v["z"] for v in p])
        yield dict(event=r["event"], measured=len(z), median=np.median(z) if len(z) else None,
                   up=(z>=4).sum(), down=(z<=-4).sum(), max_z=z.max() if len(z) else None)


def missing_fp():
    """Revisit the two FP hosts with listed but unusable standard files."""
    from slb.catalog import k2_products
    extra = 204760247
    f = next(DATA/name for number,_,name,_ in k2_products() if number==extra)
    paths()[extra].append(f)
    meta = next(load(f, extra))[0]
    ref = next(v for v in rows(OUT/"k2fp_files.csv") if v["number"]==str(extra))
    scan((extra, {f.name: dict(ref, clean=meta["clean"])}, []))
    for r in rows(DATA/"external/k2pc.csv"):
        k = int(r["epic_hostname"].removeprefix("EPIC ") or 0)
        if k not in (extra, 228729473):
            continue
        period = ("k2pandc", r["epic_candname"], float(r["pl_orbper"]), float(r["pl_tranmid"])-2454833., None)
        data = search.record(k)
        for mode in ("native", "motion"):
            if mode in data:
                for a in archive.scan((k,[period],mode)):
                    yield dict(a, retained=data[mode]["retained"], isolated=len(selected(data)))


if __name__ == "__main__":
    paths()
    search.WORK = folds.WORK = WORK/"rolling"
    if "scan" in sys.argv:
        models = jobs()
        todo = [(k, files, models[k]) for k, files in targets().items()]
        results = [[], [], [], []]
        with ProcessPoolExecutor(6) as pool:
            for i, values in enumerate(pool.map(scan, todo), 1):
                for group, part in zip(results, values):
                    group.extend(part)
                if i%250 == 0 or i == len(todo):
                    print(i, len(todo), list(map(len, results)), flush=True)
        for name, group in zip(("files","events","periods","cycles"), results):
            write(OUT/("rolling_"+name+".csv"), group)
    if "pixels" in sys.argv:
        with ProcessPoolExecutor(3) as pool:
            write(OUT/"rolling_pixels.csv", [r for group in pool.map(pixels, windows().items()) for r in group])
    if "peers" in sys.argv:
        write(OUT/"rolling_peers.csv", list(peers()))
    if "fp" in sys.argv:
        write(OUT/"rolling_fp.csv", list(missing_fp()))
