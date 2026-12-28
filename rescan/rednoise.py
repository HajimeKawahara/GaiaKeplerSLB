"""Recheck selected Kepler windows with a locally fitted correlated-noise null."""
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.signal import find_peaks

from joint.measurements import flux, series
from slb.archive import write
from .review import indexed, load
from .search import CAD, OUT, cached


def fit(t, y, err, w):
    """Profile a positive amplitude and integrate out a quadratic in each fit."""
    a = 20000*np.column_stack((t**0, t, t*t))
    C = np.diag(err*err)+a@a.T
    dt = abs(t[:, None]-t)
    u = t/w
    h = np.clip(.5+(.5-abs(u))/max(.07, CAD/w), 0, 1)*(.63+.37*np.sqrt(np.maximum(0, 1-4*u*u)))
    templates = np.column_stack([h, np.exp(-2.773*u*u), np.maximum(0, 1-abs(u)),
                                 np.exp(np.minimum(0, -1.5*(u+.25))-np.minimum(u+.25, 0)**2/.012)])
    data = np.column_stack([y-np.median(y), templates])
    @lru_cache(maxsize=200)
    def scores(v):
        white, red, tau = np.exp(v)
        cov = C+red**2*np.exp(-dt/tau)
        cov.ravel()[::len(t)+1] += white**2
        factor = cho_factor(cov)
        proj = data.T@cho_solve(factor, data)
        amp, prec = proj[0, 1:], np.diag(proj)[1:]
        val = proj[0, 0]+2*np.log(np.diag(factor[0])).sum()
        delta = np.maximum(0, amp)**2/prec
        return np.r_[val-delta, val], amp/prec, 1/np.sqrt(prec)
    def solve(i):
        def loss(x):
            n = scores(tuple(x))[0]
            return (n[i] if i != 1 else n[1:4].min())/len(t)
        bounds = [(-3., 9.), (-3., 10.), (-4.6, 1.1)]
        opts = [minimize(loss, np.log([.4*np.median(err), r, tau]), method="L-BFGS-B", bounds=bounds,
                         options=dict(eps=2.e-5, ftol=1.e-12, maxls=60)) for r, tau in ((100., .08), (500., .8))]
        best = min(opts, key=lambda f: f.fun)
        if not best.success:
            best = minimize(loss, best.x, method="Powell", bounds=bounds)
        return best
    pulse, other, null = [solve(i) for i in (0, 1, 4)]
    v, b, s = scores(tuple(pulse.x))
    alt = scores(tuple(other.x))[0][1:4]
    return dict(peak=b[0], error=s[0], z=b[0]/s[0], delta_null=null.fun*len(t)-v[0],
                alternative=["smooth", "triangle", "flare"][alt.argmin()], delta_other=alt.min()-v[0],
                white=np.exp(pulse.x[0]), red=np.exp(pulse.x[1]), tau=np.exp(pulse.x[2]), red_null=np.exp(null.x[1]),
                tau_null=np.exp(null.x[2]), converged=all(x.success for x in (pulse, other, null)))


def contact_times(records):
    """Check Q8 timing with Kepler alone, allowing for shape and duration."""
    from scipy.special import log_ndtr
    d = series(2161250)[8][1]
    for r in records:
        if r["event"] != "2161250-8-n+1":
            continue
        t, y, err = flux(d, r["band"])
        c, w = float(r["bkjd"]), float(r["days"])
        use = abs(t-c) < 3*w
        x, y, err = t[use]-c, y[use], err[use]
        y -= np.median(y)
        a = 2.e4*np.c_[x**0, x, x**2]
        cov = float(r["red"])**2*np.exp(-abs(x[:, None]-x)/float(r["tau"]))
        fac = cho_factor(cov+np.diag(err**2+float(r["white"])**2)+a@a.T)
        shifts = np.arange(-250, 251)*.001
        sep = abs(x[:, None]-shifts)
        for shape in ("box", "rounded"):
            ll = []
            for width in w*np.linspace(.7, 1.3, 241):
                h = np.clip(.5+(.5*width-sep)/(CAD if shape == "box" else .07*width), 0, 1)
                if shape == "rounded":
                    h *= .63+.37*np.sqrt(np.maximum(0, 1-(2*sep/width)**2))
                inv = cho_solve(fac, h)
                precision = (inv*h).sum(axis=0)
                z = (y@inv)/np.sqrt(precision)
                ll.append(.5*(z*z-np.log(precision))+log_ndtr(z))
            weights = np.exp(ll-np.max(ll)).sum(axis=0)
            cdf = (weights.cumsum()-.5*weights)/weights.sum()
            q = np.interp([.025, .16, .5, .84, .975], cdf, c+shifts)
            yield dict(number=2161250, band=r["band"], shape=shape, samples=len(x),
                       t025=q[0], t16=q[1], t50=q[2], t84=q[3], t975=q[4])


def background(k, c, w):
    """Allow shorter flanks for events near a gap and require equal or better off-time support."""
    t, p, _, _, q = cached(k)
    edges = np.searchsorted(t, np.r_[t, c][:, None]+w*np.arange(-1.5, 2, 1))
    n = np.diff(edges, axis=1)
    lower = np.minimum(np.ceil(.8*w/CAD), n[-1])
    out = dict(left=n[-1, 0], inside=n[-1, 1], right=n[-1, 2])
    if lower.min() < 3:
        return out
    f = np.diff(np.r_[0., np.cumsum(p, dtype=float)][edges], axis=1)/n.clip(min=1)
    diff = f[:, 1, None]-f[:, [0, 2]]
    same = q[edges[:, 0].clip(max=len(q)-1)] == q[edges[:, -1]-1]
    keep = ((n >= lower).all(axis=1) & same)[:-1] & (abs(t-c) > 2*w)
    weak = diff[-1].min()
    out.update(weaker_ppm=weak, centers=keep.sum())
    if weak > 0:
        for sign, key in ((1, "stronger_up"), (-1, "stronger_down")):
            value = (sign*diff[:-1]).min(axis=1)
            out[key] = len(find_peaks(np.where(keep, value, -np.inf), height=weak,
                                      distance=max(1, round(w/CAD)))[0])
    return out


def analyze(r):
    k, q = int(r["number"]), int(r["section"])
    c, w = float(r["bkjd"]), float(r["days"])
    result = []
    d = series(k)[q][1]
    counters = background(k, c, w)
    for band in ("pdc", "sap"):
        t, y, e = flux(d, band)
        use = abs(t-c) < np.clip(3*w, 1., 4.)
        x = t[use]-c
        rec = dict(event=r["event"], number=k, section=q, bkjd=c, days=w, band=band,
                   samples=len(x), **counters)
        if min(sum(x < -.5*w), sum(abs(x) <= .5*w), sum(x > .5*w)) >= 3:
            rec.update(fit(x, y[use], e[use], w))
        result.append(rec)
    return result


if __name__ == "__main__":
    chosen = {r["event"] for r in load("review") if int(r["centered"]) or
              any(r[k] and float(r[k]) < 20 for k in ("al_delta", "sb1_delta"))}
    chosen.update((r["clock"] or r["event"]) for r in load("other_seeds") if float(r["delta"]) < 20)
    chosen.update(indexed("prf"))
    chosen.update(("9654385-P1", "9654385-P2"))
    photos = [r for table in ("pixels", "repeat_images") for r in load(table)
              if int(r["number"]) < 100000000 and r["event"].split("/")[0] in chosen]
    with ProcessPoolExecutor(7) as pool:
        tests = [v for a in pool.map(analyze, photos) for v in a]
    write(OUT/"rednoise.csv", tests)
    write(OUT/"contact_times.csv", list(contact_times(tests)))
    print(len(tests), "checks", sum(r.get("converged") is False for r in tests), "warnings")
