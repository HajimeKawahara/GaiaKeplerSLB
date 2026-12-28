"""Check the inverted DR25 candidates at fixed phase in independent Gaia data."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import sys

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.spatial import cKDTree

from koifp.gaia import solve
from slb.archive import digest, rows, write
from slb.astrometry import ep, epochs, transit_means
from slb.catalog import query, targets, unit
from slb.field import neighbors, regions
from . import rvdata
from .review import load
from .search import OUT, WORK


def counterparts():
    x = targets()
    x = x[np.isin(x.number, [int(r["number"]) for r in load("invpc_records")])]
    tree = cKDTree(unit(x.ra, x.dec))
    tag = hashlib.sha256(x.tobytes()).hexdigest()[:16]
    fields = defaultdict(list)
    with ThreadPoolExecutor(3) as pool:
        jobs = [(n, size, x, tree, tag) for n, size in regions(x)]
        for path in pool.map(neighbors, jobs):
            for r in rows(path):
                fields[int(r["number"])].append((r, path))
    for k, kp in zip(x.number, x.kp):
        group = sorted(fields[k], key=lambda v: float(v[0]["separation"]))
        out = dict(number=k, within_two=sum(float(r["separation"]) < 2 for r, _ in group))
        if group:
            r, path = group[0]
            out.update(r, kp_minus_g=kp-float(r["g"]), sha256=digest(path))
            if len(group) > 1:
                z = group[1][0]
                out.update(next_arcsec=z["separation"], delta_g=float(z["g"])-float(r["g"]))
        yield out


def position(sid, period, center, star):
    t, y, err, X, n = transit_means(sid)
    phase = 2*np.pi*(t-center)/period
    A = np.c_[X, X[:, :2]*np.sin(phase[:, None])]
    B = np.c_[A, X[:, :2]*np.cos(phase[:, None])]

    def fit(design):
        def loss(j):
            sigma = np.hypot(err, j)
            return solve(design, y, sigma)[1]+2*np.log(sigma).sum()
        return minimize_scalar(loss, bounds=(0, 2), method="bounded")

    null, signal = fit(X), fit(A)
    sigma = np.hypot(err, signal.x)
    a, chi, cov = solve(A, y, sigma)
    axis = np.linalg.norm(a[-2:])
    px = a[4]-float(star["tentative_parallax_bias"] or 0)
    out = dict(visits=len(t), ccds=n, baseline=np.ptp(t), null_floor=null.x, floor=signal.x,
               gain=null.fun-signal.fun, quadrature_gain=chi-solve(B, y, sigma)[1],
               px=px, bias=star["tentative_parallax_bias"], px_err=np.sqrt(cov[4,4]), axis=axis,
               axis_err_max=np.sqrt(np.linalg.eigvalsh(cov[-2:,-2:]).max()),
               circular_K=2*np.pi*ep.AU_DAY*axis/px/period if px > 0 else None,
               al_sha=digest(epochs(sid)))
    if star["mass_flame"] and star["radius_flame"]:
        m, r = float(star["mass_flame"]), float(star["radius_flame"])
        ref = .2*(period/365.25)**(2/3)/(1.2*m+.2)**(2/3)
        out.update(primary=m, radius=r, ref_axis=ref*px, ref_K=2*np.pi*ep.AU_DAY*ref/period)
    t, y, err = rvdata.velocity(sid)
    out.update(valid_rv=len(t), rv_sha=digest(rvdata.rvfile(sid)))
    if len(t) >= 5:
        wave = -np.sin(2*np.pi*(t-center)/period)
        v, chi, cov = solve(np.c_[np.ones(len(t)), wave], y, err)
        out.update(signed_K=v[1], K_err=np.sqrt(cov[1,1]*max(1., chi/(len(t)-2))), rv_chi=chi)
    return out


def tests():
    sample = {r["number"]: r for r in load("invpc_counterparts")}
    path, = query(sorted(int(r["source_id"]) for r in sample.values()), True)
    stars = {r["source_id"]: r for r in rows(path)}
    periods = [(r["number"], r["name"], r["period"], r["epoch"]) for r in load("invpc_records")]
    periods.extend((r["number"], r["clock"], r["period"], r["shape_center"])
                   for r in load("invpc_periods") if r["method"] == "blind" and r["sign"] == "1")
    for k, key, p, c in periods:
        r = sample[k]
        sid = r["source_id"]
        out = dict(number=k, event=key, source_id=sid, period=p, bkjd=c, catalog_sha=digest(path))
        if float(r["separation"] or 99) <= 1 and abs(float(r["kp_minus_g"] or 99)) < 1:
            out.update(position(sid, float(p), float(c), stars[sid]), status="measured")
        else:
            out.update(status="uncertain match")
        yield out


def spectra():
    from joint import inputs
    from .rvs import fit
    curves = []
    for r in load("invpc_gaia"):
        if r["number"] not in ("9632829", "10782875") or "-F" in r["event"]:
            continue
        inputs.STARS[int(r["number"])] = r
        for strict in (False, True):
            model = dict(r, locked_P=r["period"], expected_K=r["circular_K"], locked_e=0,
                         omega_rad=0, tp_bkjd=float(r["bkjd"])-float(r["period"])/4)
            out, grid = fit(model, strict)
            if grid:
                curves.extend(grid)
                out["max_log_ratio"] = max(z["log_relative"] for z in grid)
                if r["number"] == "9632829":
                    out["log_at_59"] = next(z["log_relative"] for z in grid if z["K"] == 59)
            yield out
    write(OUT/"invpc_velocity_grid.csv", curves)


def centered():
    from koifp.detector import simultaneous, test
    from koifp.long import scan
    from . import search, rednoise
    search.WORK = WORK/"invpc"
    peers = simultaneous()
    ids = {x["number"]: x["source_id"] for x in load("invpc_counterparts")}
    for r in load("invpc_pixels"):
        if r["pixel_ok"] == "True":
            k, q = int(r["number"]), int(r["section"])
            c, w = float(r["bkjd"]), float(r["days"])
            check = test(k, q, c, w, peers)
            check.update(scan(k, ids[r["number"]], c))
            for z in rednoise.analyze(r):
                yield {**check, **z}


def tides(r):
    """Train a pulse and a broad tidal waveform on Q0–8. Score both in Q9–17."""
    from scipy.optimize import least_squares
    from scipy.stats import binned_statistic
    from . import search
    search.WORK = WORK/"invpc"
    k, P, c, w = (float(r[f]) for f in ("number", "period", "epoch", "duration"))
    t, p, _, _, q = search.cached(int(k))
    phase = ((t-c)/P+.5)%1-.5
    def median(early):
        mask = (q <= 8) == early
        y, edges, _ = binned_statistic(phase[mask], p[mask], statistic="median", bins=320, range=(-.5, .5))
        return .5*(edges[1:]+edges[:-1]), y
    x, train = median(True)
    test = median(False)[1]
    def pulse(z):
        u = (x-z[0])/z[1]
        return np.clip(.5+(.5-abs(u))/.12, 0, 1)*(.63+.37*np.sqrt(np.maximum(0, 1-4*u*u)))
    def tide(z):
        e, arg, periastron, sine = z
        f, g = ep.dynamics.axes(x, 1., e, arg, periastron)
        d = np.hypot(f, g)
        return (1-3*(sine*g/d)**2)/d**3
    def fit(fun, starts, bounds):
        def residual(z):
            h = fun(z)
            scale = max(0., (train-train.mean())@h/np.sum((h-h.mean())**2))
            return train-train.mean()-scale*(h-h.mean())
        best = min((least_squares(residual, init, bounds=bounds, x_scale="jac", max_nfev=600)
                    for init in starts), key=lambda s:s.cost)
        return best, train-best.fun
    a, box = fit(pulse, [[0., b*w/P] for b in (.6, 1., 1.4)], ([-.1, .002], [.1, .35]))
    b, wave = fit(tide, [[e, ang, 0., .5] for e in (.5, .85) for ang in np.arange(4)*np.pi/4],
                  ([0., -8., -.1, 0.], [.97, 8., .1, 1.]))
    out = dict(number=int(k), period=P, bkjd=c, duration=w, pulse_days=a.x[1]*P,
               ecc=b.x[0], arg=b.x[1], periastron_phase=b.x[2], sine=b.x[3],
               pulse_ok=a.success, tide_ok=b.success)
    for tag, model in (("flat", train.mean()), ("pulse", box), ("tide", wave)):
        delta = (test-model)**2
        out[tag+"_rms"] = np.sqrt(delta.mean())
        out[tag+"_near"] = np.sqrt(delta[abs(x)<3*w/P].mean())
    return out, x*P, test, box, wave


def coverage():
    """Separate gaps from local-profile requirements at the original inverted ephemerides."""
    from slb.archive import DATA, kepler_tars
    from slb.pixels import ROLLING
    from slb.pulse import sections, light
    from . import repeats, search, stack
    packages = kepler_tars()
    stars = {r["number"] for r in load("stack") if "F" in r["clock"] and stack.selected(r)}
    files = {r["product"]: r["sha256"] for r in load("invpc_files")}
    for r in load("invpc_records"):
        if r["number"] not in stars:
            continue
        k = int(r["number"])
        c, p, w = (float(r[key]) for key in ("epoch", "period", "duration"))
        curves = {"original": [], "rolling": []}
        for name, sha, source in sections(DATA/packages[k], k):
            assert files[name] == sha
            d, meta = light.extract(source, dict(number=k, mission="Kepler"), "")
            d["time"] += 2167.
            for mask, group in curves.items():
                if mask == "rolling":
                    d["flags"] &= ~ROLLING
                if light.assess(d)["status"] == "usable":
                    ok = light.which(d)
                    group.append(search.array({a: v[ok] for a, v in d.items()}, meta["section"]))
        for mask, group in curves.items():
            data = search.doubles(search.join(group))
            t = data[0]
            times = c+p*np.arange(np.ceil((t[0]-c)/p), np.floor((t[-1]-c)/p)+1)
            n = np.searchsorted(t,times+w/2)-np.searchsorted(t,times-w/2)
            visits = list(repeats.visits(data,c,p,w))
            yield dict(number=k, event=r["name"], mask=mask, retained=len(t), cycles=len(n), sampled=sum(n>0),
                       measured=len(visits), positive=sum(x["amp"]>0 for x in visits),
                       pdcsap=np.mean([x["amp"] for x in visits]), sap=np.mean([x["sap"] for x in visits]))


def single():
    """Conservative astrometric cost of a long circular orbit at the displaced Q10 rise."""
    r = next(x for x in load("invpc_pixels") if x["event"] == "10547494-10-n+2")
    ref = next(a for a in load("invpc_gaia") if a["number"] == r["number"])
    sid, center = ref["source_id"], float(r["bkjd"])
    t, y, err, X, _ = transit_means(sid)
    sigma = np.hypot(err, max(.08, float(ref["null_floor"])))
    base = solve(X, y, sigma)[1]
    bias, m = float(ref["bias"]), 1.2*float(ref["primary"])
    for P in np.geomspace(800., 3000., 41):
        a1 = .2*(P/365.25)**(2/3)/(m+.2)**(2/3)
        H = X[:, :2]*np.sin(2*np.pi*(t-center)/P)[:, None]
        a, chi, cov = solve(np.c_[X, H], y, sigma)
        axis = np.linalg.norm(a[5:])
        expected = (a[4]-bias)*a1
        # The sum of standard errors bounds the uncertainty for any orientation.
        err_max = np.sqrt(np.linalg.eigvalsh(cov[5:,5:]).max())+a1*np.sqrt(cov[4,4])
        lower = chi-base+(max(0., expected-axis)/err_max)**2
        yield dict(event=r["event"], bkjd=center, period=P, primary=m, min_mass=.2,
                   floor=max(.08, float(ref["null_floor"])), axis=axis, reference=expected,
                   err_max=err_max, lower_delta=lower)


if __name__ == "__main__":
    rvdata.WORK = WORK/"invpc"
    for name, method in (("counterparts", counterparts), ("coverage", coverage), ("gaia", tests),
                         ("spectra", spectra), ("centered", centered), ("single", single),
                         ("tides", lambda: (tides(r)[0] for r in load("invpc_records")
                                           if r["number"] in ("3750091", "10782875", "11719549")))):
        if len(sys.argv) == 1 or name in sys.argv:
            result = list(method())
            write(OUT/("invpc_"+name+".csv"), result)
            print(name, len(result), flush=True)
