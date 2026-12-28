"""Detector controls at the same cadence numbers, plus an inverted EB control."""
from collections import defaultdict
from functools import lru_cache
import json
import numpy as np
from astropy.io import fits

from slb.archive import DATA, CACHE, rows, write
from slb.pixels import product, ROLLING
from slb.pulse import load
from .inputs import OUT, hosts, supplement
from .light import paths, CAD, curve, mad
from .pixels import prepare


@lru_cache(128)
def part(k, section):
    info = next(f for f, d in load(DATA/paths()[k], k) if f["section"]==section)
    prepare(info)
    return product(info)


def simultaneous():
    # Kepler assigns a small differential barycentric correction to each target.
    y = defaultdict(set)
    sample = hosts() | supplement()
    for r in rows(CACHE/"catalog/ephemerides.csv"):
        k = int(r["number"])
        if k in sample:
            for q, channel in json.loads(r["channels"]).items():
                if channel:
                    y[int(q), int(channel)].add(k)
    return y


def control(cad, width, q, k, peers):
    """Rank the median of standardized signed pulse contrasts against time shifts."""
    population = []
    for star in sorted(peers-{k}):
        t, p, s, n, section = curve(star)
        take = section==q
        if take.sum() < 200:
            continue
        a, v = n[take], p[take]
        # The array has a shared grid in spacecraft time, including each gap.
        jumps = np.arange(-4500, 4501, 9)
        centers = np.r_[cad, cad+jumps[abs(jumps)>2*width]]
        b = np.searchsorted(a, centers[:, None] + width*np.arange(-1.5, 2))
        count = np.diff(b)
        amp = (np.diff(np.r_[0., v.cumsum()][b])/count.clip(min=1)) @ [-.5, 1., -.5]
        good = count.min(axis=1) >= .55*width
        if not good[0] or good.sum() < 20:
            continue
        scale = mad(amp[good])
        if scale > 0:
            population.append(np.where(good, (amp-np.median(amp[good]))/scale, np.nan))
    if len(population) < 4:
        return dict(peers=len(population))
    a = np.array(population)
    used = np.isfinite(a).sum(axis=0) >= .7*len(a)
    v = np.nanmedian(a[:, used], axis=0)
    return dict(peers=len(a), median_z=v[0], n_time=len(v), rank_high=np.mean(v>=v[0]),
                rank_low=np.mean(v<=v[0]), count_ge3=np.sum(a[:, 0]>=3))


def test(k, q, c, d, peers):
    with fits.open(part(k, q)) as f:
        ch = f[0].header["CHANNEL"]
        a, h = f[1].data, f[1].header
        t = a["TIME"]
        ok = np.isfinite(t)
        cad = np.interp(c, t[ok], a["CADENCENO"][ok])
        use = abs(t-c)<d/2
        flag = (a["QUALITY"] & ROLLING) != 0
        r = dict(kic=k, quarter=q, channel=ch, bkjd=c, days=d, cadence=cad, n=use.sum(),
                 clean=np.sum(use & (a["QUALITY"]==0)), flagged=np.sum(use & flag),
                 rolling_fraction=flag[ok].mean())
        if "RBTDUR1" in h:
            rb = a["RB_LEVEL"]
            widths = [h[f"RBTDUR{i+1}"] for i in range(rb.shape[-1])]
            j = np.argmin(abs(np.array(widths)-d/CAD))
            mask = (f[2].data & 2).any(axis=1)
            level = rb[:, mask, j].max(axis=1)
            r.update(rb_width=widths[j], rb_mean=level[use].mean(),
                     rb_percentile=np.mean(level[ok] <= np.median(level[use])))
    return dict(r, **control(cad, d/CAD, q, k, peers[q, ch]))


def crosstalk():
    a, b = 10989274, 9851142
    t, p, s, n, q = curve(a)
    T, P, S, N, Q = curve(b)
    cad, ix, jx = np.intersect1d(n, N, return_indices=True)
    results = []
    for z in (2, 6, 10, 14):
        i = ix[q[ix]==z]
        j = jx[q[ix]==z]
        assert np.all(Q[j]==z)
        v = p[i] > 20000
        r = dict(inverted=a, source=b, quarter=z, common=len(i), bright=v.sum(),
                 matched=np.sum(P[j[v]] < -50000), pdcsap_corr=np.corrcoef(p[i], P[j])[0, 1],
                 sap_corr=np.corrcoef(s[i], S[j])[0, 1], delta_minutes=np.mean(t[i]-T[j])*1440)
        for k, name in ((a, "inverted"), (b, "source")):
            with fits.open(part(k, z)) as f:
                w = f[2].header
                r[name+"_channel"] = f[0].header["CHANNEL"]
                for u, direction in enumerate(("column", "row"), 1):
                    r[name+"_"+direction] = w[f"CRVAL{u}P"]+w[f"CRPIX{u}"]-1
        results.append(r)
    write(OUT/"crosstalk.csv", results)


if __name__=="__main__":
    crosstalk()
    peers = simultaneous()
    review = [(int(r["kic"]), int(r["quarter"]), float(r["bkjd"]), float(r["days"]))
              for r in rows(OUT/"isolated.csv")
              if (r["pixel_ok"]=="True" and r["sample"]=="primary") or
              int(r["kic"]) in (2161250, 8821936, 9340460, 10389280, 10467815,
                                10525487, 11519182, 11128172, 9892816)]
    for r in rows(OUT/"periodic.csv"):
        if int(r["kic"]) in (8374741, 8743244, 3958301) and r["name"]:
            if any(k==int(r["kic"]) and abs(d-float(r["shape_duration"])) < .0001
                   for k, _, _, d in review):
                continue
            k = int(r["kic"])
            t, p, s, n, q = curve(k)
            for x in float(r["shape_center"])+float(r["period"])*np.arange(-1, 5):
                i = abs(t-x)<.5
                if i.any():
                    review.append((k, int(q[i][0]), x, float(r["shape_duration"])))
    records = []
    for i, args in enumerate(sorted(set(review)), 1):
        records.append(test(*args, peers))
        print(i, len(review), *args[:2], flush=True)
    write(OUT/"channel.csv", records)
