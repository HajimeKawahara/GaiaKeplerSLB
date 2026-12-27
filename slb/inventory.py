"""Connect the cached blind search to the roster, including failures and silent sections."""
from collections import defaultdict, Counter
from functools import lru_cache
import csv
import gzip
import json
import numpy as np
from .archive import CONTROLS, DATA, PILOT, PREVIOUS, RESULTS, TESS, kepler_tars, rows, write
from .catalog import CAT, targets
from .pulse import checkpoint
from .survey import products


def index():
    counts = Counter()
    files = []
    selected = {int(r["number"]) for r in rows(CAT/"matches.csv")}
    for n,name,hashes in products(selected):
        files.append(dict(number=n,path=name))
        counts[n] += len(hashes) if isinstance(hashes,dict) else 1
    for r in rows(CAT/"matches.csv"):
        assert int(r["listed"]) == counts[int(r["number"])]
    write(CAT/"products.csv",files)
    print(len(files),"packages",sum(counts.values()),"light curves")


@lru_cache(None)
def paths():
    data = defaultdict(list)
    for r in rows(CAT/"products.csv"):
        name = r["path"]
        path = DATA/name
        old = PREVIOUS/"kepler_light/archive"/name
        if name.startswith("k2/") and not path.exists() and old.exists():
            path = old
        data[int(r["number"])].append(path)
    return data


def prior():
    with gzip.open(TESS/"catalogs/selection6/kepler_stars.csv.gz","rt") as f:
        return {(r["number"],r["source_id"]):int(r["n_sections"]) for r in csv.DictReader(f)}


def roster():
    # A companion outside the orbital catalogs still makes the positional match ambiguous.
    field = defaultdict(list)
    for r in rows(CAT/"field.csv"):
        if float(r["separation"])<=2.:
            field[r["number"]].append(r)
    earlier = prior()
    requested = {int(k):int(x).bit_count() for k,x in targets()[["number","requested"]]}
    selected = []
    for r in rows(CAT/"matches.csv"):
        n,sid = r["number"],r["source_id"]
        others = [x for x in field[n] if x["source_id"]!=sid]
        same = any(x["source_id"]==sid for x in field[n])
        # gaia_source omits some orbital stars. Their own all-source positions were checked separately.
        outside = r["ra"] and r["astrometry"]=="all_source"
        status = "ambiguous" if others else "unique" if same or outside else "verify"
        used = earlier.get((n,sid))
        tagged = "positive" if int(n) in CONTROLS else "comparison" if int(n) in PILOT else (
            "previous" if used else "new_sample")
        fields = "number mission source_id catalog separation_arcsec kp_minus_g kp listed oo_flags".split()
        selected.append(dict({k:r[k] for k in fields},requested=requested[int(n)],role=tagged,
               match=status,prior_sections=used,competing=len(others),in_main=same,
               pm_source=r["astrometry"],lacks_pm=sum(z["measured_pm"]=="0" for z in others)))
    print(Counter((r["mission"],r["match"],r["role"]) for r in selected))
    write(RESULTS/"targets.csv",selected)


def association():
    close = defaultdict(list)
    for r in rows(CAT/"field.csv"):
        if int(r["number"]) in PILOT and float(r["separation"])<=2.:
            close[int(r["number"])].append(r)
    matched = {int(q["number"]):q for q in rows(RESULTS/"targets.csv")}
    out = []
    for n in PILOT:
        q = matched.get(n,{})
        refs = close[n]
        out.append(dict(number=n,role="positive" if n in CONTROLS else "comparison",
                within_two_arcsec=len(refs),orbit_catalog=q.get("catalog","absent"),
                orbit_id=q.get("source_id"),match=q.get("match","absent"),
                nearest_arcsec=refs[0]["separation"] if refs else None,
                next_arcsec=refs[1]["separation"] if len(refs)>1 else None,
                delta_g=float(refs[1]["g"])-float(refs[0]["g"]) if len(refs)>1 else None))
    write(RESULTS/"pilot/selection.csv",out)


def packages(n):
    if n in PILOT and n not in paths():
        return [DATA/kepler_tars()[n]]
    return paths()[n]


def contents(n,strict=True):
    rec,events = {},[]
    for p in packages(n):
        f = checkpoint(p)
        if not f.exists() and not strict:
            continue
        entry = json.loads(f.read_text())
        assert entry["number"]==n and entry["source"]==p.name
        for r in entry["files"]:
            assert r["section"] not in rec
            rec[r["section"]] = (r,p)
        events.extend(entry["peaks"])
    return rec,events


def snapshot():
    data = []
    for target in rows(RESULTS/"targets.csv"):
        n = int(target["number"])
        all_files,events = contents(n,False)
        info = [s for s,p in all_files.values()]
        clean = [s for s in info if s["status"]=="usable"]
        parts = [s for s in clean if any(z["valid"] for z in s["scales"])]
        status = ("not_listed" if not int(target["listed"]) else
                  "incomplete" if len(info)!=int(target["listed"]) else
                  "searched" if parts else "no_windows" if clean else "unusable")
        data.append(dict(target,status=status,checked=len(info),usable=len(clean),searched=len(parts),
                raw_samples=sum(s["samples"] for s in info),finite=sum(s["finite"] for s in info),
                unflagged=sum(s["clean"] for s in info),retained=sum(s["retained"] for s in info),
                grid=sum(z["grid"] for s in clean for z in s["scales"]),
                valid=sum(z["valid"] for s in clean for z in s["scales"]),
                rises=sum(p["sign"]==1 for p in events),dips=sum(p["sign"]==-1 for p in events),
                rises_supported=sum(p["sign"]==1 and p["support"] for p in events),
                dips_supported=sum(p["sign"]==-1 and p["support"] for p in events)))
    print(Counter((r["mission"],r["match"],r["status"]) for r in data))
    write(RESULTS/"coverage.csv",data)


if __name__=="__main__":
    import sys
    for command in sys.argv[1:]:
        {"index":index,"roster":roster,"snapshot":snapshot,"association":association}[command]()
