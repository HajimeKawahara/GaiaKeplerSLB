"""Require an actual positive plateau with two transitions, including in a wider window."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from slb.archive import save
from .inputs import WORK, hosts, supplement, EXTRA
from .light import curve, CAD, mad
from .profile import profile
from .rescue import orbits


def contact(x, y, w):
    """Independent unweighted medians on either side of each contact."""
    b = max(.18, 1.6*CAD/w)
    z = []
    for side in (-1., 1.):
        u = side*x
        a = (u > .5-b) & (u < .5)
        out = (u > .5) & (u < .5+b)
        if not (a.any() and out.any()):
            return 0.
        z.append(np.median(y[a]) - np.median(y[out]))
    return min(z)


def check(data, r):
    t, p, s, n, q = data
    c, d = r["shape_center"], r["shape_duration"]
    if d < 4*CAD or d > 2.65 or r["shape_fit_snr"] < 5:
        return
    if r["shape_advantage"] < -5 or r["shape_edge"] < .4 or r["shape_sap_ppm"] <= 0:
        return
    alt = profile(t, p, s, c, d, max(.4, 3*d))
    if not alt or alt["z"] < 4 or alt["sap_z"] < 2:
        return
    sl = slice(*np.searchsorted(t, [c-3*d, c+3*d]))
    x = (t[sl]-c)/d
    if np.ptp(q[sl]) or min(np.sum(x < -.6), np.sum(x > .6)) < 4:
        return
    y = p[sl].copy()
    left, right = x < -.65, x > .65
    if not (left.any() and right.any() and (abs(x)<.42).any()):
        return
    a, b = np.median(x[left]), np.median(x[right])
    l, h = np.median(y[left]), np.median(y[right])
    y -= l+(h-l)*(x-a)/(b-a)
    amp = np.median(y[abs(x)<.45])
    if amp < .4*r["shape_fit_ppm"] or amp > 2*r["shape_fit_ppm"]:
        return
    edges = contact(x, y, d)/amp
    out = abs(x) > .65
    bins = np.floor(x[out]*4+12).astype(int)
    count = np.bincount(bins)
    avg = np.bincount(bins, y[out])/count.clip(min=1)
    outside = avg[count >= max(1, .12*d/CAD)]
    if len(outside) < 6:
        return
    variation = mad(outside)/amp
    inner = mad(y[abs(x)<.42])/amp
    second = np.percentile(abs(outside), 90)/amp
    return dict(bkjd=c, days=d, quarter=r["quarter"], step=edges,
                side=variation, other=second, center_mad=inner, height=amp,
                shape_delta=r["shape_advantage"], sn=r["shape_fit_snr"],
                wide_z=alt["z"], wide_sap_z=alt["sap_z"], wide_ppm=alt["amp"],
                wide_sap=alt["sap"], n=alt["n"], duty=alt["fraction"])


def evaluate(k):
    dest = WORK/"contacts"/f"{k}.json"
    if dest.exists():
        return
    peaks = json.loads((WORK/"models"/f"{k}.json").read_text())["peaks"]
    data = curve(k) if peaks else None
    save(dest, [v for r in peaks if (v := check(data, r)) is not None])


def isolated(r):
    return (r["step"] > .35 and r["other"] < .35 and r["side"] < .26 and
            r["center_mad"] < .55 and min(r["sn"], r["wide_z"]) >= 8 and
            r["wide_sap_z"] >= 3 and r["shape_delta"] >= -1 and r["n"] >= 6)


def selected():
    for k in sorted(set(orbits()) | hosts() | supplement() | EXTRA):
        for r in json.loads((WORK/"contacts"/f"{k}.json").read_text()):
            if isolated(r):
                yield dict(kic=k, **r)


if __name__ == "__main__":
    keys = set(orbits()) | hosts() | supplement() | EXTRA
    todo = [k for k in keys if (WORK/"models"/f"{k}.json").exists()
            and not (WORK/"contacts"/f"{k}.json").exists()]
    with ProcessPoolExecutor(10) as pool:
        for i, _ in enumerate(pool.map(evaluate, todo), 1):
            if i % 500 == 0 or i == len(todo):
                print(i, "/", len(todo), flush=True)
