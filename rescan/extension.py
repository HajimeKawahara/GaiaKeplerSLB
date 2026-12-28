"""Account for every K2 target without a usable standard search window."""
from collections import Counter, defaultdict
import json
import sys

from astropy.io import fits
import numpy as np

from slb.archive import digest, write
from slb.inventory import paths
from slb.pixels import ROLLING
from slb.reductions import product
from slb.timing import jobs
from . import folds, search
from .images import selected
from .review import load
from .search import OUT, WORK


def alternate():
    k = 205288564
    raw, = paths()[k]
    with fits.open(raw) as hd:
        data = hd[1].data
        good = ((data["SAP_QUALITY"] & ~ROLLING)==0) & np.isfinite(data["TIME"]+data["SAP_FLUX"])
        n, t, y = (data[name][good] for name in ("CADENCENO", "TIME", "SAP_FLUX"))
        median = np.nanmedian(data["PDCSAP_FLUX"][good])
    assert median < 0 and np.median(y) > 0
    models = jobs()[k]
    for name in ("everest", "k2sff"):
        file = product(k, 2, name)
        ev = name == "everest"
        with fits.open(file) as hd:
            assert hd[0].header["KEPLERID"]==k
            d = hd[1].data
            a, b = d["TIME" if ev else "T"], d["FCOR"]
            ok = np.isfinite(a+b)
            if not ev:
                assert hd[1].name=="BESTAPER"
                ok &= d["MOVING"]==0
            cad, i, j = np.intersect1d(n, d["CADN" if ev else "CADENCENO"][ok], return_indices=True)
            assert max(abs(t[i]-a[ok][j]))<.01 and np.median(b[ok][j])>0
            v = search.array(dict(time=t[i], cadence=cad, sap=y[i], pdc=b[ok][j]), 2)
        search.WORK = folds.WORK = WORK/"alternate"/name
        search.scan(k, [file], {"native":[v]})
        data = search.record(k)
        for sign, folder in ((1,"folds"),(-1,"inverted_folds")):
            folds.scan((k,models,sign))
            tests = json.loads((search.WORK/folder/f"{k}.json").read_text())
            yield dict(number=k, method=name, product=file.name, sha256=digest(file), sign=sign,
                       sap_sha=digest(raw), pdc_median=median, retained=len(i), valid=data["native"]["valid"],
                       isolated=sum(r["sign"]==sign for r in selected(data)),
                       blind=tests["blind"], catalog=tests["tested"], passed=sum(x["selected"] for x in tests["folds"]))


def extension():
    events = load("rolling_events")
    extra = {r["number"]:r for r in load("rolling_files")}
    c9 = {r["number"]:r for r in load("c9_search") if r["sign"]=="1"}
    alt = {r["number"]:r for r in load("alternate_search") if r["sign"]=="1"}
    for r in load("coverage"):
        if int(r["valid"] or 0):
            continue
        k = r["number"]
        if k in c9:
            method, z = "Campaign 9 pixels", c9[k]
        elif k in alt:
            method, z = "K2SFF and SAP", alt[k]
        else:
            method, z = "rolling band", extra[k]
        assert int(z["valid"])>0
        yield dict(number=k, source_id=r["source_id"], old_status=r["old_status"], method=method,
                   valid=z["valid"], isolated=z["isolated"] if k in c9 or k in alt else
                   sum(v["number"]==k and v["sign"]=="1" for v in events))


def orbit():
    from . import margin
    stars = {r["number"]: r["source_id"] for r in load("coverage")}
    sample = [r for r in load("rolling_events")+load("c9_events") if r["sign"]=="1"]
    sample.extend(r for r in load("rolling_periods") if r["sign"]=="1" and int(r["clear"])>=2)
    times = defaultdict(list)
    for v in load("rolling_cycles"):
        if v["clear"]=="True":
            times[v["clock"]].append(float(v["bkjd"]))
    margin.orbit([dict(r, source_id=stars[r["number"]]) for r in sample], "extra", times)


if __name__ == "__main__":
    tests = list(alternate())
    write(OUT/"alternate_search.csv", tests)
    table = list(extension())
    write(OUT/"k2_extension.csv", table)
    print(Counter(r["method"] for r in table))
    if "--orbit" in sys.argv:
        orbit()
