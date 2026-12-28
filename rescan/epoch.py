"""Compare a free Gaia orbit with a central passage at each new measured time."""
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np
from astropy.time import Time
from scipy.optimize import least_squares

from koifp.gaia import solve
from slb.archive import PILOT, digest, rows, write
from slb.astrometry import ep, epochs, orbit, projected, transit_means
from slb.orbits import CAT, TCB_RATE, record
from slb.pulse import clean
from .rvdata import rvfile, velocity
from slb.timing import PHASES
from .search import OUT, roster


def model(star, h):
    if h["table"] == "oo":
        return orbit(int(h["number"]))
    x = record(h)
    p = x["period"]*TCB_RATE
    reference = 2451545.+(float(star["ref_epoch"])-2000)*365.25
    tp = Time(reference+x["t_periastron"], format="jd", scale="tcb").tdb.jd-2454833
    seed = dict(p=p, dp=x["period_error"]*TCB_RATE, e=x["eccentricity"], tp=tp,
                omega=np.deg2rad(x["arg_periastron"]), ci=np.cos(np.deg2rad(x["inclination"])))
    al = transit_means(h["source_id"])
    return ep.Conjunction(al, [np.empty(0)]*3, seed), al[-1], float(star["tentative_parallax_bias"] or 0)


def locked(m, start, c, fixed=None):
    """Profile both node starts, keeping the cycle label at the measured pulse."""
    lo, hi = m.p-m.span, m.p+m.span
    def params(v):
        return np.r_[v[0], c, v[1:]] if fixed is None else np.r_[fixed, c, v]
    bounds = ([lo, -8., -8.], [hi, 8., 8.]) if fixed is None else (-8., 8.)
    def optimize(x, limit, method="trf"):
        return least_squares(lambda v: m.evaluate(params(v)), x, bounds=bounds, x_scale="jac",
                             method=method, max_nfev=limit)
    options = []
    for sign in (1, -1, 0):
        z = sign*start[2:4]
        x = np.r_[start[0], z] if fixed is None else z
        options.append(optimize(x, 2000))
        if fixed is None and sign:
            span = ep.event(start, sign < 0)-c
            cycles = round(span/start[0])
            if cycles and lo < span/cycles < hi:
                options.append(optimize(np.r_[span/cycles, z], 2000))
    fit = min(options, key=lambda v: v.cost)
    if not fit.success:
        fit = optimize(fit.x, 20000)
    if not fit.success:
        fit = optimize(fit.x, 5000, "dogbox")
        fit["dogbox"] = True
    return params(fit.x), fit


def compare(m, fits, c, fixed=None):
    free = fits["free"]
    # The original solver restricts cos(i) to +/-0.8. A competing orbit may be face-on.
    expanded = bool(free.active_mask[-1])
    bounds = ([m.p-m.span, m.c0-.56*m.p, -8, -8, -1], [m.p+m.span, m.c0+.56*m.p, 8, 8, 1])
    if expanded or not free.success:
        free = least_squares(m.evaluate, free.x, bounds=bounds, x_scale="jac", max_nfev=2000)
    z, fit = locked(m, fits["central"].x, c, fixed)
    # A nested constrained fit can reveal a missed local minimum of the free orbit.
    restart = bool(fit.cost < free.cost and abs(z[0]-m.p) <= m.span)
    if restart:
        seed = np.r_[z, 0.]
        seed[1] += z[0]*round((m.c0-c)/z[0])
        free = least_squares(m.evaluate, seed, bounds=bounds, x_scale="jac", max_nfev=2000)
    if not free.success:
        free = least_squares(m.evaluate, free.x, bounds=bounds, x_scale="jac", jac="3-point", max_nfev=10000)
    return free, z, fit, expanded, restart


def diagnostic(m, c, star, bias, velocities, fixed=None):
    fits, _ = m.solve()
    free, z, fit, expanded, restart = compare(m, fits, c, fixed)
    pred = projected(m, free, c)
    result = m.evaluate(z, True)
    P, e, w, tp, _ = ep.decode(z)
    px = result["parallax"]-bias
    row = dict(free_P=pred["period"], free_err=pred["period_err"], free_i=pred["inc"],
               nearest=pred["foreground"], offset_error=pred["formal_days"], free_chi=pred["chi2"],
               free_dof=pred["dof"], free_bound=bool(np.any(free.active_mask)), expanded=expanded, restart=restart,
               locked_P=P, locked_e=e, omega_rad=w, tp_bkjd=tp, locked_chi=result["chi2"],
               delta=result["chi2"]-pred["chi2"], outside_period_window=abs(P-m.p) > m.span+1.e-8,
               locked_bound=bool(np.any(fit.active_mask)), converged=free.success and fit.success, px=px)
    if fixed is None and (cov := ep.covariance(fit)) is not None:
        row["locked_P_err"] = np.sqrt(cov[0, 0])
    if px > 0:
        K = 2*np.pi*ep.AU_DAY*result["axis"]/px/P/np.sqrt(1-e*e)
        row["expected_K"] = K
        if star["mass_flame"] and star["radius_flame"]:
            primary = dict(primary_mass_msun=star["mass_flame"], primary_radius_rsun=star["radius_flame"])
            row.update(ep.dynamics.scales(primary, [P, K, e, w, tp, 0.], 0.))
    t, y, err = velocities
    if len(y) >= 5:
        wave = ep.rv((P, 1., e, w, tp, 0.), t)
        basis = np.c_[np.ones(len(t)), wave]
        a, chi, cov = solve(basis, y, err)
        drop = np.argmax(abs((basis@a-y)/err))
        keep = np.arange(len(y)) != drop
        b, other, var = solve(basis[keep], y[keep], err[keep])
        row.update(signed_K=a[1], K_err=np.sqrt(cov[1,1]*max(1., chi/(len(y)-2))), rv_chi=chi,
                   drop_bkjd=t[drop], drop_K=b[1], drop_err=np.sqrt(var[1,1]*max(1., other/(len(y)-3))),
                   drop_chi=other)
    return row


def process(task):
    r, star, h = task
    sid = r["source_id"]
    fixed = float(r["period"]) if "clock" in r else None
    c = float(r["shape_center"] if fixed else r["bkjd"])
    velocities = velocity(sid)
    assert all(v["source_id"] == sid for v in rows(rvfile(sid)))
    info = dict(number=r["number"], source_id=sid, bkjd=c, valid_rv=len(velocities[0]), rv_sha=digest(rvfile(sid)))
    if fixed:
        info["clock"] = r["clock"]
    else:
        info["event"] = r["event"]
    if not h:
        return [dict(info, status="SB1 only")]
    m, n, bias = model(star, h)
    info.update(seed=h["table"], al_sha=digest(epochs(sid)), transits=len(m.t), ccds=n,
                solution=f'{r["number"]}-{h["table"]}-{h["row"]}',
                primary=star["mass_flame"], radius=star["radius_flame"])
    result = []
    for floor in ((0.,) if fixed or h.get("alternate") else (0., .08)):
        m.err = np.hypot(m.err, floor)
        m.rhs = m.al/m.err
        result.append(dict(info, status="tested", floor=floor, **diagnostic(m, c, star, bias, velocities, fixed)))
    return clean(result)


def tasks(events, alternate=False):
    stars = {x["number"]: x for x in rows(CAT/"matches.csv")}
    orbit_rows = {}
    for h in rows(CAT/"solutions.csv"):
        if h["modeled"] == "1" and h["kind"] != "SB1":
            orbit_rows.setdefault(h["number"], []).append(h)
    todo = []
    for r in events:
        k = r["number"]
        seeds = sorted(orbit_rows.get(k, []), key=lambda v: v["table"] != "oo")
        if alternate:
            todo.extend((r, stars[k], dict(h, alternate=True)) for h in seeds[1:])
        else:
            todo.append((r, stars[k], seeds[0] if seeds else None))
    return todo


def singles():
    """No selection on image scores, inclination, predicted height or sampled conjunctions."""
    return [r for r in rows(OUT/"events.csv") if r["sign"] == "1" and r["source_id"]]


def repeats():
    stars = roster()
    centered = {v["event"].split("/")[0] for v in rows(OUT/"repeat_images.csv") if v["pixel_ok"] == "True"}
    return [dict(r, source_id=stars[int(r["number"])]["source_id"]) for r in rows(OUT/"periodic.csv")
            if int(r["clear"]) >= 2 and (r["consistent_period"] == "True" or r["clock"] in centered)]


def displaced(task):
    """Repeat the continuous timing fit at 16 phases with the same free benchmark."""
    r, star, h = task
    m = model(star, h)[0]
    fits, _ = m.solve()
    tests = []
    for j in range(PHASES):
        shift = j/PHASES if j <= PHASES//2 else j/PHASES-1
        c = float(r["bkjd"])+shift*m.p
        free, z, fit, _, restart = compare(m, fits, c)
        tests.append(dict(event=r["event"], number=r["number"], mission=r["mission"], sign=r["sign"],
                          shift=shift, bkjd=c, catalog_P=m.p, locked_P=z[0], free_chi=2*free.cost,
                          locked_chi=2*fit.cost, locked_bound=bool(np.any(fit.active_mask)),
                          restart=restart, dogbox=fit.get("dogbox", False), converged=free.success and fit.success))
    best = min(x["free_chi"] for x in tests)
    return [dict(x, delta=x["locked_chi"]-best) for x in tests]


def controls():
    """Keep same-star dips separate from the phase comparison on the full rise sample."""
    positive = singles()
    stars = {r["number"] for r in positive}
    both = positive+[r for r in rows(OUT/"events.csv") if r["sign"] == "-1" and r["number"] in stars]
    return [job for job in tasks(both) if job[2]]


def counts(tests):
    centered = {r["event"] for r in rows(OUT/"pixels.csv") if r["pixel_ok"] == "True"}
    dips = {r["number"] for r in tests if r["sign"] == "-1"}
    for mission in ("Kepler", "K2"):
        sample = [r for r in tests if r["mission"] == mission and int(r["number"]) not in PILOT]
        for shift in sorted({r["shift"] for r in sample}):
            group = [r for r in sample if r["shift"] == shift]
            for label in ("rises", "centered", "shared rises", "shared dips"):
                subset = [r for r in group if r["sign"] == ("-1" if label == "shared dips" else "1")
                          and (label != "centered" or r["event"] in centered)
                          and (not label.startswith("shared") or r["number"] in dips)]
                for limit in (1, 4, 20):
                    passed = {r["number"] for r in subset if r["converged"] and not r["locked_bound"]
                              and r["delta"] <= limit}
                    yield dict(mission=mission, sample=label, shift=shift, limit=limit, windows=len(subset),
                               stars=len({r["number"] for r in subset}), passed=len(passed))


if __name__ == "__main__":
    if "--phases" in sys.argv:
        with ProcessPoolExecutor(8) as pool:
            tests = [r for group in pool.map(displaced, controls()) for r in group]
        write(OUT/"epoch_shifts.csv", tests)
        write(OUT/"epoch_shift_counts.csv", list(counts(tests)))
        sys.exit()
    one, many = singles(), repeats()
    with ProcessPoolExecutor(4) as pool:
        for name, todo in (("epoch", tasks(one)), ("locked", tasks(many)),
                           ("other_seeds", tasks(one+many, alternate=True))):
            data = [r for group in pool.map(process, todo) for r in group]
            write(OUT/(name+".csv"), data)
            print(name, len(todo), "fits", len(data), "checks", flush=True)
