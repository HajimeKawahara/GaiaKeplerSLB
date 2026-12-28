"""Rank candidate profiles against smooth, triangular and fast-rise alternatives."""
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np

from slb.archive import save
from .inputs import WORK
from .light import CAD, curve

GRID = np.array(np.meshgrid(np.arange(-.3, .31, .06), np.linspace(.55, 1.55, 11))).reshape(2, -1)


def window(data, c, d, period=None):
    """Subtract a separate line per well-sampled visit, then coadd in phase bins."""
    t, p, sap, _, q = data
    if not period:
        selection = slice(*np.searchsorted(t, [c-2*d, c+2*d]))
        return (t[selection]-c)/d, p[selection], sap[selection]
    a = (t-c)/period
    cycle = np.rint(a).astype(int)
    x = (a-cycle)*period/d
    j = abs(x) < 2
    if not j.any():
        return [], [], []
    x, y, s, g = x[j], p[j], sap[j], cycle[j]
    g = (g-g.min())*18 + q[j]
    left, right = x < -.65, x > .65
    N = g.max()+1
    def count(w):
        return np.bincount(g, w, minlength=N)
    l, r = count(left), count(right)
    keep = (np.minimum(l, r) >= min(.45*d/CAD, 6)) & (count(abs(x)<.5) >= .50*d/CAD)
    if keep.sum() < 2:
        return [], [], []
    def trend(v):
        lo, hi = count(left*v)/l.clip(min=1), count(right*v)/r.clip(min=1)
        return lo[g], hi[g]
    xa, xb = trend(x)
    f = (x-xa)/np.maximum(xb-xa, .01)
    use = keep[g]
    for h in y, s:
        lo, hi = trend(h)
        h -= lo + f*(hi-lo)
    x, y, s = x[use], y[use], s[use]
    if len(x) < 180:
        return x, y, s
    # Equal phase bins prevent a few dense quarters from setting the shape.
    bins = ((x+2)*30).astype(int)
    freq = np.bincount(bins)
    ok = freq >= max(1., .25*freq.mean())
    return tuple(np.bincount(bins, z)[ok]/freq[ok] for z in (x, y, s))


def shape(data, c, d, period=None):
    x, p, s = window(data, c, d, period)
    if len(x) < 13:
        return {}
    B = np.array([np.ones_like(x), x, x*x]).T
    Q = np.linalg.qr(B)[0].T
    y = p - Q.T @ (Q @ p)
    sap = s - Q.T @ (Q @ s)
    u = (x[None, :] - GRID[0, :, None])/GRID[1, :, None]
    # Include a long-cadence edge and a mild limb-darkening term.
    a = np.maximum(.07, CAD/(d*GRID[1, :, None]))
    h = np.clip(.5+(.5-abs(u))/a, 0, 1)*(.63+.37*np.sqrt(np.maximum(0, 1-4*u*u)))
    alt = [np.exp(-2.773*u*u), np.maximum(0, 1-abs(u)),
           np.exp(np.minimum(0, -1.5*(u+.25)) - np.minimum(u+.25, 0)**2/.012)]
    M = np.vstack([h, *alt])
    M -= (M @ Q.T) @ Q
    norm = (M*M).sum(axis=1)
    val = np.maximum(0, M @ y) / np.sqrt(np.maximum(1e-10, norm))
    score = val.reshape((4, -1))
    j = score[0].argmax()
    if norm[j] < .5 or val[j] <= 0:
        return {}
    b, w = GRID[:, j]
    height = val[j] / np.sqrt(norm[j])
    other = score[1:].max()
    diff = y - height*M[j]
    n = len(x)
    err = max(1., np.sqrt((diff@diff)/max(n-5, 1)))
    sig = val[j]/err
    v = u[j]
    halves = []
    for sign in [-1, 1]:
        side = v*sign
        core, out = (side > 0) & (side < .46), (side > .55) & (side < 1.1)
        if min(core.sum(), out.sum()) < 1:
            return {}
        detr = diff+height*h[j]
        halves.append((np.median(detr[core])-np.median(detr[out]))/height)
    outer = abs(v) > .58
    return dict(center=c+b*d, duration=w*d, nbin=n, fit_ppm=height,
                sap_ppm=(sap@M[j])/norm[j], fit_snr=sig, edge=min(halves),
                trough=np.percentile(diff[outer], 5)/height if outer.any() else -10.,
                advantage=(val[j]**2-other**2)/err**2, alternative=("smooth","triangle","flare")[
                    int(score[1:].max(axis=1).argmax())])


def evaluate(k):
    dest = WORK/"models"/f"{k}.json"
    if dest.exists():
        return
    record = json.loads((WORK/"profiles"/f"{k}.json").read_text())
    data = curve(k)
    peaks, folds = [], []
    for r in record["peaks"]:
        m = shape(data, r["t"], r["w"]*CAD)
        if m:
            peaks.append(dict(**r, **{f"shape_{key}": value for key, value in m.items()}))
    for r in record["folds"]:
        if not r["keep"]:
            continue
        m = shape(data, r["t"], r["width"], r["period"])
        if m:
            folds.append(dict(**r, **{f"shape_{key}": value for key, value in m.items()}))
    save(dest, dict(kic=k, peaks=peaks, folds=folds))


if __name__ == "__main__":
    todo = sorted(int(f.stem) for f in (WORK/"profiles").glob("*.json")
                  if not (WORK/"models"/f.name).exists())
    with ProcessPoolExecutor(12) as pool:
        for i, _ in enumerate(pool.map(evaluate, todo), 1):
            if i % 200 == 0 or i == len(todo):
                print(i, "/", len(todo), flush=True)
