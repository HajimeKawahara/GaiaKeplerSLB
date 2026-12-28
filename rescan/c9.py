"""Use the two Type 1 pixel deliveries for K2 Campaign 9, which has no pipeline light curves."""
from collections import Counter, defaultdict
import json
import re

import numpy as np
from astropy.io import fits
from scipy.ndimage import binary_dilation

from koifp.light import mad
from koifp.profile import profile
from koifp.review import geometry
from slb.archive import digest, mast, write
from slb.catalog import CAT
from slb.motion import detrend
from slb.orbits import path
from slb.timing import jobs
from . import folds, search
from .images import selected
from .search import OUT, WORK


def targets():
    catalog = np.load(CAT/"K2.npy").view(np.recarray)
    # In the MAST census bits nine and ten stand for C9a and C9b.
    sample = set(catalog.number[(catalog.requested & (3<<9)) != 0]) & search.roster().keys()
    prefix = "k2/target_pixel_files/"
    files = defaultdict(dict)
    for q in (91, 92):
        for line in mast(prefix+f"ktwo_targetpixel_manifest_c{q}.sha256").read_text().splitlines():
            sha, name = line.split()
            hit = re.search(r"ktwo(\d+)-c\d+_lpd-targ.fits.gz$", name)
            if hit and (k := int(hit[1])) in sample:
                files[k][q] = mast(prefix+name, sha)
    assert files.keys() == sample and all(set(v)=={91,92} for v in files.values())
    return files


def measure(k, q, f):
    with fits.open(f) as hd:
        hdr, d, mask = hd[0].header, hd[1].data, hd[2].data
        assert hdr["KEPLERID"] == k and hdr["CAMPAIGN"] == q
        h = hd[1].header
        assert (h["BJDREFI"],h["BJDREFF"],h["TIMESYS"].strip()) == (2454833,0.,"TDB")
        center = np.array([hd[2].header["CRPIX"+j]-1 for j in "12"])
        pixels = (mask & 1) != 0
        flux = d["FLUX"][:,pixels].astype(float)
        good = (d["QUALITY"]==0) & np.isfinite(d["TIME"]) & np.isfinite(flux).all(axis=1)
        f0 = flux[good]
        t, n = d["TIME"][good].astype(float), d["CADENCENO"][good].astype(int)
        xy = np.column_stack(np.nonzero(pixels)[::-1])-center
        r = np.linalg.norm(xy, axis=1)
        median = np.median(f0, axis=0)
        bleed = np.zeros_like(pixels)
        bleed[pixels] = (median > 60000) & (abs(xy[:,0]) < 2.5)
        bleed = binary_dilation(bleed, np.ones((5,1)))[pixels]
        small, large = (r < 2.5) | bleed, (r < 4.5) | bleed
        sky = ~large & (median <= np.percentile(median[~large], 60))
        assert sky.sum() >= 4 and large.sum() > small.sum() > 6
        background = np.median(median[sky])+np.median((f0-median)[:,sky],axis=1)
        f0 -= background[:,None]
        a, b = f0[:,small].sum(axis=1), f0[:,large].sum(axis=1)
        assert min(np.median(a), np.median(b)) > 0
        x, y = ((f0[:,small]@xy[small])/a[:,None]).T
        reg = search.correction(dict(time=t, dx=x, dy=y))
        native = search.array(dict(time=t, cadence=n, pdc=b, sap=a), q)
        row = dict(number=k, section=q, channel=hdr["CHANNEL"], product=f.name, sha256=digest(f),
                   samples=len(t), small=small.sum(), large=large.sum(), extension=bleed.sum(), sky=sky.sum(),
                   flux=np.median(b), small_ratio=np.median(a)/np.median(b), scatter=mad(native[1]), corrected=0)
        if reg is None:
            return row, native, None
        p, s = [(detrend(v,reg)*1e6).astype("f4") for v in (b,a)]
        i = reg[0]
        row.update(corrected=len(i), corrected_scatter=mad(p))
        return row, native, (t[i], p, s, n[i], np.full(len(i),q))


def forecast(k, model, mode):
    t, p, s, _, q = search.cached(k, mode)
    with np.load(path(model["solution"])) as x:
        js = np.flatnonzero(x["usable"])
        values, hits = [], Counter()
        for j in js:
            d, P, c = x["duration"][j], x["period"][j], x["t0"][j]
            key = "amplitude_wd" if x["usable_wd"][j] else "amplitude_point"
            for i in range(int(np.ceil((t[0]-c)/P)), int(np.floor((t[-1]-c)/P))+1):
                a, h = c+i*P, max(.4, 3*d)
                u,v = np.searchsorted(t, [a-h,a+h])
                if u<v and q[u]==q[v-1] and (z := profile(t,p,s,a,d,h)):
                    amp = x[key][j]*1e6
                    values.append((amp/z["err"], z["z"], z["sap_z"]))
                    if (z["z"]>5 and z["sap_z"]>3 and .1*amp < z["amp"] < 3*amp
                            and min(z["linear"], z["contrast"]) > .3*z["amp"]):
                        hits[j] += 1
        row = dict(number=k, solution=model["solution"], mode=mode, usable=len(js), measured=len(values))
        if values:
            a,b,c = np.array(values).T
            row.update(max_predicted=a.max(), max_z=b.max(), supported=((b>5)&(c>3)).sum(),
                       scaled=sum(hits.values()), repeated=sum(n>=2 for n in hits.values()))
        return row


if __name__ == "__main__":
    search.WORK = folds.WORK = WORK/"c9"
    sections, hosts, events, predictions = [], [], [], []
    sol = jobs()
    for k, group in targets().items():
        parts = defaultdict(list)
        for q, f in group.items():
            row, a, b = measure(k,q,f)
            sections.append(row)
            parts["native"].append(a)
            if b:
                parts["motion"].append(b)
        search.scan(k, group, parts)
        data = search.record(k)
        for r in selected(data):
            r.update(**geometry([h for h in sol[k] if h["status"]=="ok"], r))
            events.append(r)
        for mode in parts:
            for h in sol[k]:
                if h["status"]=="ok":
                    predictions.append(forecast(k, h, mode))
        for sign, folder in ((1,"folds"),(-1,"inverted_folds")):
            folds.scan((k,sol[k],sign))
            z = json.loads((search.WORK/folder/f"{k}.json").read_text())
            tests = [a for a in z["folds"] if a["selected"]]
            peaks = [r for r in data["peaks"] if r["sign"]==sign]
            hosts.append(dict(number=k, sign=sign, valid=data["native"]["valid"],
                              motion_valid=data.get("motion",{}).get("valid",0), peaks=len(peaks),
                              strong=sum(v.get("strong",False) for v in peaks), isolated=sum(r["number"]==k and
                              r["sign"]==sign for r in events), blind=z["blind"], catalog=z["tested"], passed=len(tests)))
    for name, table in (("files", sections), ("search", hosts), ("draws", predictions), ("events", events)):
        write(OUT/("c9_"+name+".csv"), table)
    print(len(hosts), len(events), sum(x["passed"] for x in hosts))
