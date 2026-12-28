"""Control for detector-wide changes at the actual Kepler cadence numbers."""
import csv
import gzip
import numpy as np
from joint.channel import read, contents
from slb.archive import RESULTS
from .data import KIC, C, CAD, OUT, curves, write
from .photometry import depths


def run():
    group = {s: info["channel"] for s, (info, _) in contents(KIC)[0].items()}
    with gzip.open(RESULTS/"products.csv.gz","rt") as f:
        sources = [(int(r["number"]), int(r["section"])) for r in csv.DictReader(f)
                   if r["status"] == "usable" and int(r["number"]) < 200000000
                   and int(r["channel"]) == group.get(int(r["section"]))]
    records = []
    for n, c in enumerate(C):
        if n == 5:
            continue
        q = n+2
        d = curves()[q]
        k = np.interp(c, d["TIME"], d["CADENCENO"])
        # Same detector time, not the same barycentric arrival time.
        shifts = np.arange(round(d["CADENCENO"].min()-k), round(d["CADENCENO"].max()-k), 13)
        centers = CAD*np.r_[0., shifts[abs(shifts)>60]]
        stars = sorted(m for m,s in sources if s==q and m!=KIC)
        band = []
        for m in stars:
            a = read(m,q)
            ok = (a["flags"]==0) & np.isfinite(a["pdc"])
            if ok.sum()<200:
                continue
            z = depths((a["cadence"][ok]-k)*CAD, a["pdc"][ok], centers)[0]
            if not np.isfinite(z).any():
                continue
            med = np.nanmedian(z)
            noise = 1.4826*np.nanmedian(abs(z-med))
            if noise>0:
                band.append((z-med)/noise)
        z = np.array(band)
        use = np.isfinite(z).sum(axis=0) > len(band)/2
        assert use[0]
        x = np.nanmedian(z[:,use], axis=0)
        record = dict(quarter=q, channel=group[q], interpolated_cadence=k,
                      stars=int(np.isfinite(z[:,0]).sum()), median_z=x[0],
                      shifts=len(x)-1, rank=np.mean(x>=x[0]), controls=len(stars))
        print(q, record["stars"], x[0], record["rank"], flush=True)
        records.append(record)
    write(OUT/"channel.csv",records)


if __name__ == "__main__":
    run()
