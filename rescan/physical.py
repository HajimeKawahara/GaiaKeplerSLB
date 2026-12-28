"""Check scale and other visits even when the finite transit draw count is zero."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np
from slb.archive import rows, write
from slb.orbits import path
from slb.timing import jobs
from .repeats import visits
from .search import OUT, cached


def test(h, d, r, nodes):
    c, w, y = (float(r[k]) for k in ("bkjd", "days", "wide_ppm"))
    P = d["period"]
    dt = abs((c-d["t0"]+.5*P) % P-.5*P)
    # Relax impact, retaining the central duration, as in the original broader screen.
    m = d["m2"]
    a = 1.e6*np.where(m >= 1.2, d["amplitude_point"], d["amplitude_wd"])
    ratio = w/d["duration_central"]
    scale = (d["detached"] & (m >= .25) & (m < 100) & (y >= .05*a) & (y <= 3*a)
             & (ratio >= .18) & (ratio <= 3.))
    near = scale & (dt < np.maximum(.02*P, 1.5*w))
    inc = float(h["inc"] or 90.)
    err = float(h["inc_error"] or 0.)
    consistent = abs(inc-90) <= 3*err+.3
    out = dict(event=r["event"], number=r["number"], solution=h["solution"], kind=h["kind"],
               period=h["period"], period_err=h["period_error"], inc=h["inc"], inc_err=h["inc_error"],
               edge_assumed=h["edge_assumed"], consistent=consistent, m2=h["m2"], fallback=h["fallback"],
               central_d=h["central_d"], point95_ppm=np.percentile(d["amplitude_point"], 95)*1.e6,
               loose_scale=int(scale.sum()), loose_time=int(near.sum()), relaxed=bool(consistent and near.sum()>=4),
               scaled=sum(int(v["scale"]) for v in nodes))
    if scale.any():
        j = np.argmin(np.where(scale, dt, np.inf))
        out.update(closest_day=dt[j], close_ppm=a[j], close_duration=d["duration_central"][j])
    # Anchor to a scale-compatible transit, then a relaxed draw, then the nominal period.
    passed = [v for v in nodes if int(v["scale"])]
    if passed:
        j = int(max(passed, key=lambda v: int(v["scale"]))["draw"])
        out.update(draw=j, period_test=P[j], route="draw")
    elif near.any():
        indices = np.flatnonzero(near)
        score = (np.abs(np.log(y/a[near])) + np.abs(np.log(ratio[near])) +
                 dt[near]/np.maximum(.005*P[near], w) + np.minimum(.005*d["impact"][near], 2.))
        j = indices[score.argmin()]
        out.update(draw=j, period_test=P[j], route="relaxed")
    else:
        out.update(period_test=float(h["period"]), route="nominal")
    if "draw" in out:
        j = out["draw"]
        out.update(node=d["branch"][j], dt_d=dt[j], draw_ppm=a[j], impact=d["impact"][j])
    return out


def assess(task):
    k, events, sol, timing = task
    models, cycles = [], []
    for h in sol:
        if h["status"] != "ok":
            continue
        with np.load(path(h["solution"])) as store:
            d = dict(store)
        for r in events:
            z = test(h, d, r, [a for a in timing[r["event"]] if a["solution"] == h["solution"]])
            models.append(z)
            if not (z["scaled"] or z["relaxed"] or int(r["pass_draws"] or 0) or k in (4751561, 2161250)):
                continue
            c, w, y = (float(r[x]) for x in ("bkjd", "days", "wide_ppm"))
            if z["period_test"] < 4*w:
                continue
            outside = []
            data = cached(k, r["mode"])
            for v in visits(data, c, z["period_test"], w):
                miss = v["z"] < 2 and .8*y > 5*v["err"]
                rec = dict(event=r["event"], number=k, solution=h["solution"], missing=miss, **v)
                cycles.append(rec)
                if v["cycle"] != 0:
                    outside.append(rec)
            z.update(others=len(outside), bright=sum(v["clear"] for v in outside),
                     absent=sum(v["missing"] for v in outside))
            if outside:
                z["other_median"] = np.median([v["amp"] for v in outside])
    return models, cycles


def main():
    groups, timing = defaultdict(list), defaultdict(list)
    for r in rows(OUT/"events.csv"):
        if r["sign"] == "1":
            groups[int(r["number"])].append(r)
    for r in rows(OUT/"timing.csv"):
        timing[r["event"]].append(r)
    sol = jobs()
    todo = [(k, events, sol[k], {x["event"]: timing[x["event"]] for x in events})
            for k, events in groups.items()]
    results, cycles = [], []
    with ProcessPoolExecutor(4) as pool:
        for a, b in pool.map(assess, todo, chunksize=4):
            results.extend(a)
            cycles.extend(b)
    write(OUT/"physical.csv", results)
    write(OUT/"visits.csv", cycles)
    print(len(results), "solution checks", len(cycles), "visits")


def states(r, u, radius, chord):
    P, c, e, om = (float(r[x]) for x in ("locked_P","bkjd","locked_e","omega_rad"))
    v = np.zeros((u.size,25))
    v[:,:4] = P, c, e*np.cos(om), e*np.sin(om)
    v[:,4], v[:,6], v[:,7] = chord.ravel(), float(r["primary"]), float(r["radius"])*radius.ravel()
    v[:,9], v[:,12], v[:,13], v[:,14], v[:,22] = float(r["companion_mass_msun"]), u.ravel()**2, .5, 1., float(r["cold_wd_rsun"])
    return v


def passages(orbits, noise):
    """Predict one visit from the others at a fixed period and orbital scale."""
    from scipy.optimize import minimize
    from scipy.special import logsumexp
    from joint.model import _orbit
    from joint.measurements import flux, series
    from .review import load
    from .search import CAD

    def score(v, phot):
        return _orbit.calc(v, phot, np.empty((0,9)), np.empty((0,5)), 2)[:,0]

    def segment(t, y, e, mid, center, j, q):
        use = abs(t-mid) < 4.
        median = np.median(y[use])
        ratio = 1+median/1.e6
        x = t[use]-mid
        return np.column_stack((center+x,(y[use]-median)/ratio,e[use]/ratio,x,
                                np.full(len(x),j),np.full(len(x),q)))

    cycles = load("cycles")
    for key in ("12254688-P1", "7190639-P1", "9654385-P1", "9654385-P2"):
        r = orbits[key]
        k = int(r["number"])
        data = series(k)
        period, c, w = (float(r[h]) for h in ("locked_P", "bkjd", "central_width_days"))
        u, radius, b, dt = np.meshgrid([.3,.6,.85], [.9,1.,1.1], np.linspace(0,1,21),
                                      np.linspace(-.25,.25,81), indexing="ij")
        grid = states(r, u, radius, b)
        grid[:,1] += w*dt.ravel()
        base = np.flatnonzero((b==0)&(dt==0)&(u==.6)&(radius==1.)).item()
        for band in ("pdc", "sap"):
            scores, records = [], []
            for a in cycles:
                if a["clock"] != key or a["clear"] != "True":
                    continue
                q, j = int(a["section"]), int(a["cycle"])
                meta, d = data[q]
                center = c+j*period
                assert abs(float(a["bkjd"])-center) < 1.e-5
                t, y, e = flux(d, band)

                phot = segment(t, y, e, center, center, j, q)
                train = phot[abs(phot[:,3]) > .85*w] if noise == "flanks" else phot
                null = grid[[base]].copy()
                null[:,14] = 0.

                def loss(x):
                    null[0,15:18] = x
                    return -score(null, train)[0]/len(train)

                options = [minimize(loss, np.log([.4*np.median(train[:,2]),red,tau]), method="L-BFGS-B",
                                    bounds=[(-3.,9.),(-3.,10.),(-4.6,1.1)], options=dict(eps=2.e-5,maxls=60))
                           for red,tau in ((100.,.08),(500.,.8))]
                fit = min(options, key=lambda f:f.fun)
                assert fit.success
                grid[:,14] = meta["crowding"] if band == "sap" else 1.
                grid[:,15:18] = null[0,15:18] = fit.x
                z = score(grid, phot)-score(null, phot)[0]
                scores.append(z)
                records.append(dict(clock=key, number=k, cycle=j, section=q, band=band, noise=noise,
                                    bkjd=center, duration=w, dilution=grid[0,14], points=len(phot),
                                    white=np.exp(fit.x[0]), red=np.exp(fit.x[1]), tau=np.exp(fit.x[2]),
                                    nominal=z[base], best=z.max()))
            total = np.sum(scores,axis=0)
            best = total.argmax()
            for rec, z in zip(records,scores):
                training = total-z
                selected = training.argmax()
                q, j, center = rec["section"], rec["cycle"], rec["bkjd"]
                t, y, e = flux(data[q][1], band)
                pair = grid[[base,selected]].copy()
                pair[:,14] = 0.,rec["dilution"]
                pair[:,15:18] = np.log([rec["white"],rec["red"],rec["tau"]])
                assert np.isclose(np.diff(score(pair,segment(t, y, e, center, center, j, q)))[0],z[selected],atol=1.e-5)
                other = []
                for mid in np.arange(t.min()+4.,t.max()-4.,.1*w):
                    if abs(mid-center) > 2*w:
                        ref = segment(t, y, e, mid, center, j, q)
                        n = np.histogram(ref[:,3], w*np.arange(-1.5,2))[0]
                        if n.min() >= .55*w/CAD:
                            other.append(np.diff(score(pair,ref))[0])
                yield dict(**rec, common=z[best], predictive=logsumexp(total)-logsumexp(training),
                           from_others=z[selected], comparisons=len(other), above=int(np.sum(np.asarray(other) >= z[selected])),
                           b=b.flat[best], radius_scale=radius.flat[best], u=u.flat[best], dt=w*dt.flat[best])


def restrict(task):
    """Profile the same passage with a lower bound on the mass of a dark companion."""
    from scipy.optimize import least_squares
    from .epoch import ep, model
    from .rvdata import velocity
    r, star, seed = task
    t, rv, sigma = velocity(r["source_id"])
    m, _, bias = model(star, seed)
    c, p, e, w = [float(r[h]) for h in ("bkjd", "locked_P", "locked_e", "omega_rad")]
    primary = 1.2*float(r["primary"])
    radius = e/np.sqrt(ep.MAX_E**2-e**2)
    u, v = radius*np.array([np.cos(w), np.sin(w)])
    z = m.evaluate([p, c, u, v], True)
    angle = np.arctan2(z["north_coeff"], z["east_coeff"])
    assert np.isclose(z["chi2"], float(r["locked_chi"]))
    results = []
    for floor in (0., .08):
        err = np.hypot(m.err, floor)

        def residual(x, info=False):
            P, ecc, omega = x[:3]
            tp = c-ep.fore(P, ecc, omega)
            A = ep.dynamics.apparent(m.t, m.base, P, ecc, omega, tp, 0.)
            if len(x) == 3:
                B, y = A/err[:, None], m.al/err
                return B@np.linalg.lstsq(B, y, rcond=None)[0]-y
            phi, mass = x[3:]
            axis = (P/365.25)**(2/3)*mass/(primary+mass)**(2/3)
            d = axis*(A[:, 5:] @ [np.cos(phi), np.sin(phi)])
            A[:, 4] += d
            B, y = A[:, :5]/err[:, None], (m.al+bias*d)/err
            coef = np.linalg.lstsq(B, y, rcond=None)[0]
            if info:
                return coef[4]-bias, axis, tp
            return B@coef-y

        def best(starts, bounds):
            fit = min((least_squares(residual, x, bounds=bounds, x_scale="jac", max_nfev=1000)
                       for x in starts), key=lambda f:f.cost)
            if not fit.success:
                fit = least_squares(residual, fit.x, bounds=bounds, method="dogbox", x_scale="jac",
                                    jac="3-point", max_nfev=4000)
            return fit

        points = [(p, e, w), (p, .05, w)]
        for P in (m.p-.9*m.span, p, m.p+.9*m.span):
            points.extend((P, .95, phi) for phi in (-1.8, -1.57, -1.3, 1.57))
        prior, references = [], points.copy()
        lo, hi = [m.p-m.span, 0], [m.p+m.span, ep.MAX_E]
        for limit in (.4, .2):
            bounds = (lo+[-np.inf, -np.inf, limit], hi+[np.inf, np.inf, 1.4])
            starts = [[P, a, b, angle+s, limit] for P, a, b in points for s in (0., np.pi)]
            fit = best(starts+prior, bounds)
            references.append(fit.x[:3])
            prior = [fit.x]
            px, axis, tp = residual(fit.x, True)
            P, ecc, omega, _, mass = fit.x
            K = 2*np.pi*ep.AU_DAY*axis/P/np.sqrt(1-ecc*ecc)
            total = axis*(primary+mass)/mass
            point = 3650.5*mass*total*(1-ecc*ecc)/(1+ecc*np.sin(omega))/float(r["radius"])**2
            test = {}
            if len(t) >= 5:
                curve = ep.rv((P, K, ecc, omega, tp, 0.), t)
                def chi(z):
                    return np.sum(((z-np.average(z, weights=sigma**-2))/sigma)**2)
                test["rv_delta_constant"] = chi(rv-curve)-chi(rv)
            results.append(dict(event=r["event"], number=r["number"], floor=floor,
                                reference_mass=r["companion_mass_msun"], primary=primary, lower=limit,
                                mass=mass, period=P, eccentricity=ecc, omega=omega, parallax=px, axis=axis,
                                K=K, point_ppm=point, periastron_au=total*(1-ecc), **test,
                                chi=2*fit.cost, converged=fit.success,
                                edge=bool(min(P-lo[0], hi[0]-P, ecc, hi[1]-ecc) < 1.e-5)))
        ref = best(references, (lo+[-np.inf], hi+[np.inf]))
        for row in results[-2:]:
            row.update(reference_chi=2*ref.cost, reference_ok=ref.success, delta=row["chi"]-2*ref.cost)
    return results


def mass_checks(data):
    from .epoch import tasks
    todo = [r for r in data if r["floor"] == "0.0" and r["locked_bound"] == "False" and float(r["delta"]) < 20
            and r["companion_mass_msun"] and (float(r["companion_mass_msun"]) < .2 or r["number"] in ("2161250", "5015667"))]
    with ProcessPoolExecutor(6) as pool:
        return [v for group in pool.map(restrict, tasks(todo)) for v in group]


def profiles(orbits):
    """Can a short chord still give the observed contrast above the adjacent data?"""
    from joint.model import predict
    from .review import indexed
    events = indexed("events")
    bg = indexed("background")
    for r in orbits:
        key = r.get("event")
        if not key or r["status"] != "tested" or r.get("floor") == "0.08" or r["locked_bound"] == "True":
            continue
        k = int(r["number"])
        if k >= 100000000 or float(r["delta"]) >= 20 or not r.get("cold_wd_rsun") or bg[key]["valid"] != "True":
            continue
        c, w = float(r["bkjd"]), float(events[key]["days"])
        P = float(r["locked_P"])
        if 1.5*w > 2.5 or 3*w >= P or 1.3*float(r["radius"])*.00466 > float(r["separation_au"]):
            continue
        t, p, s, _, _ = cached(k)
        i = np.searchsorted(t, c+w*np.arange(-1.5, 2))
        times = t[i[0]:i[-1]]
        weight = np.repeat(np.array([-.5,1.,-.5])/np.diff(i), np.diff(i))
        obs = p[i[0]:i[-1]]@weight
        assert np.isclose(obs, float(bg[key]["middle_ppm"]), atol=1.e-5)
        b = np.r_[np.arange(0,.9,.01), np.linspace(.9,1.05,301)]
        u, radius, chord = np.meshgrid([.3,.6,.85], [.85,1.,1.15], b, indexing="ij")
        v = states(r, u, radius, chord)
        lens, shadow = predict(v, times, 1, threads=1).transpose(2,0,1)
        raw = lens@weight
        net = raw+shadow@weight
        best = net.argmax()
        yield dict(number=k, event=key, solution=r["solution"], days=w, central_days=r["central_width_days"],
                   pdcsap=obs, sap=s[i[0]:i[-1]]@weight, point_max=raw.max(), wd_max=net[best],
                   nominal_max=net.reshape(u.shape)[1,1].max(), impact=v[best,4], radius=v[best,7],
                   u=u.ravel()[best], mass=v[best,9])


if __name__ == "__main__":
    if "--profiles" in sys.argv:
        write(OUT/"mass_bounds.csv", mass_checks(rows(OUT/"epoch.csv")))
        write(OUT/"chords.csv", list(profiles(r for name in ("epoch", "other_seeds") for r in rows(OUT/(name+".csv")))))
        orbits = {r["clock"]:r for r in rows(OUT/"locked.csv")}
        write(OUT/"passages.csv", [r for noise in ("all","flanks") for r in passages(orbits, noise)])
    else:
        main()
