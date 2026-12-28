"""Compact score ledger and a wide-baseline test for inverted-run PC events."""
import csv
import gzip
import io

import numpy as np
from slb.archive import write
from .inputs import OUT, RAW, EXTRA, hosts, query, supplement
from .light import CAD, curve
from .review import record


def masked(k, r, kois):
    t, p, s, n, q = curve(k)
    P, T, d = r["period"], r["t"], r["width"]
    mask = np.zeros(len(t), bool)
    for koi in kois:
        a,b,h = map(float,(koi["koi_period"],koi["koi_time0bk"],koi["koi_duration"]))
        mask |= abs((t-b+a/2)%a-a/2) < .65*h/24
    i0,i1 = map(round,[(t[0]-T)/P,(t[-1]-T)/P])
    u = []
    for j in range(i0,i1+1):
        x = (t-T-j*P)/d
        m = abs(x)<max(3,1./d)
        if not m.any() or np.ptp(q[m]):
            continue
        l = m & (x<-1.3) & ~mask
        h = m & (x>1.3) & ~mask
        event = (abs(x)<.5) & ~mask
        if min(l.sum(),h.sum())<5 or event.sum()<.45*d/CAD:
            continue
        y = p[event]-np.polyval(np.polyfit(x[l|h],p[l|h],2),x[event])
        u.append(np.mean(y))
    return dict(visits=len(u), masked_ppm=np.mean(u), scatter_error=np.std(u,ddof=1)/np.sqrt(len(u)),
                median_ppm=np.median(u))


def ledger():
    primary, history = hosts(), supplement()
    targets = primary|history|EXTRA
    pc = {a[0]:a[1] for line in (RAW/"invout.txt").read_text().splitlines()
          if line[:1].isdigit() and (a:=line.split())[2]=="PC" and int(a[0].split("-")[0]) in targets}
    kois = query("cumulative")
    check = []
    fields = ("kic sample name period search t w z count positive loo").split()
    # Fixed mtime keeps the compressed table reproducible.
    with gzip.GzipFile(OUT/"scores.csv.gz", "wb", mtime=0) as raw, io.TextIOWrapper(raw) as stream:
        w = csv.DictWriter(stream, fields, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        for k in sorted(targets):
            sample = "primary" if k in primary else "history" if k in history else "comparison"
            windows = record("windows", k)
            for f in windows["folds"]:
                w.writerow(dict(kic=k,sample=sample,**f))
            for f in record("profiles", k)["folds"]:
                key = f["name"].removeprefix("INV-")
                if f["fixed"] and key in pc:
                    control = masked(k,f,[u for u in kois if int(u["kepid"])==k])
                    check.append(dict(kic=k,sample=sample,inv_id=key,robovetter=pc[key],
                                      **f,**control))
    assert len(check)==len(pc)
    write(OUT/"inverted.csv",check)


if __name__=="__main__":
    ledger()
