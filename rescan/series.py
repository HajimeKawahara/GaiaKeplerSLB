"""Difference images and fixed-period Gaia checks for plausible repeating signals."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
import sys

import numpy as np
from scipy.optimize import least_squares
from koifp.gaia import solve
from slb.archive import rows, write, save
from slb.astrometry import ep
from slb.inventory import contents, paths
from slb.pulse import clean
from .epoch import model, tasks
from .images import measure
from .rvdata import velocity
from .search import OUT, WORK, roster


def targets():
    stars = roster()
    for r in rows(OUT/"periodic.csv"):
        if int(r["clear"]) >= 2:
            yield dict(r, source_id=stars[int(r["number"])]["source_id"])


def images(job):
    k, selected = job
    out = []
    info = contents(k)[0]
    for q, events in selected.items():
        dest = WORK/"series"/f"{k}-{q}.json"
        data = json.loads(dest.read_text()) if dest.exists() else []
        if [(r["event"], r["bkjd"], r["days"]) for r in data] != [
                (r["event"], r["bkjd"], r["days"]) for r in events]:
            data = clean(list(measure(info[q][0], events)))
            save(dest, data)
        out.extend(data)
    return out


def additional(r, star, seed):
    """Allow the observed long orbit and a separate circular edge-on companion."""
    m, _, bias = model(star, seed)
    p, c = float(r["period"]), float(r["shape_center"])
    t, v, sigma = velocity(star["source_id"], WORK/"stack" if r["extra"] else WORK)
    spec = dict(valid_rv=len(t))
    h = m.base[:, :2]*np.sin(2*np.pi*(m.t-c)/p)[:, None]
    m.span = .45*m.p
    start = m.solve()[0]["free"].x
    bounds = ([m.p-m.span, m.c0-m.p, -8, -8, -1], [m.p+m.span, m.c0+m.p, 8, 8, 1])
    for floor in (0., .08):
        err = np.hypot(m.err, floor)
        for mass in (0., None, .2, .4):
            axis = 0 if not mass else (p/365.25)**(2/3)*mass/(1.2*float(star["mass_flame"])+mass)**(2/3)

            def residual(x, details=False):
                basis = ep.dynamics.apparent(m.t, m.base, *ep.decode(x[:5]))
                y = m.al
                if mass is None:
                    basis = np.c_[basis, h]
                elif mass:
                    shift = axis*(h @ [np.cos(x[5]), np.sin(x[5])])
                    basis[:, 4] += shift
                    y = y + bias*shift
                a, chi, _ = solve(basis, y, err)
                return (a, chi) if details else (basis@a-y)/err

            if mass:
                points = [np.r_[start, u] for u in np.arange(8)*np.pi/4]
                limits = (np.r_[bounds[0], -np.inf], np.r_[bounds[1], np.inf])
            else:
                points, limits = [start], bounds
            f = min((least_squares(residual, x, bounds=limits, x_scale="jac", max_nfev=2000)
                     for x in points), key=lambda v: v.cost)
            if mass == 0:
                start = f.x
                if len(t) >= 6:
                    period, ecc, omega, tp, _ = ep.decode(start)
                    outer = ep.rv((period, 1., ecc, omega, tp, 0.), t)
                    inner = -np.sin(2*np.pi*(t-c)/p)
                    values, stat, cov = solve(np.c_[np.ones(len(t)), outer, inner], v, sigma)
                    spec.update(outer_K=values[1], inner_K=values[2], rv_chi=stat,
                                K_err=np.sqrt(cov[2,2]*max(1., stat/(len(t)-3))))
            a, chi = residual(f.x, True)
            px = a[4]-bias
            yield dict(number=r["number"], clock=r["clock"], inner_P=p, floor=floor, transits=len(m.t),
                       outer_P=f.x[0], primary_test=1.2*float(star["mass_flame"]), parallax=px,
                       inner_mass="free axis" if mass is None else mass,
                       inner_mas=np.linalg.norm(a[7:]) if mass is None else axis*px, chi2=chi,
                       bound=bool(f.active_mask.any()), converged=f.success, **spec,
                       test_K=2*np.pi*ep.AU_DAY*axis/p if mass else None)


def second_orbits():
    from .stack import selected
    extra = {r["clock"] for r in rows(OUT/"stack_aliases.csv")}
    stack = {r["clock"] for r in rows(OUT/"stack.csv") if selected(r)}
    periods = {r["solution"]:float(r["period"]) for r in rows(OUT.parent/"orbits.csv") if r["status"]=="ok"}
    for r, star, seed in tasks(list(targets())):
        key = r["clock"]
        if not seed:
            continue
        outer = periods.get(f'{r["number"]}-{seed["table"]}-{seed["row"]}', 0)
        if key == "8249933-P1" or (key in stack and 3*float(r["period"]) < outer):
            yield from additional(dict(r, extra=key in extra), star, seed)


if __name__ == "__main__":
    if "--additional" in sys.argv:
        results = list(second_orbits())
        write(OUT/"additional.csv", results)
    else:
        paths()
        by_clock = defaultdict(list)
        for x in rows(OUT/"cycles.csv"):
            if x["clear"] == "True":
                by_clock[x["clock"]].append(x)
        subset = defaultdict(lambda: defaultdict(list))
        for r in targets():
            visits = sorted(by_clock[r["clock"]], key=lambda x: -float(x["z"]))[:6]
            for v in visits:
                subset[int(r["number"])][int(v["section"])].append(dict(
                    event=r["clock"]+"/"+v["cycle"], bkjd=float(v["bkjd"]), days=float(r["shape_duration"])))
        results = []
        with ThreadPoolExecutor(4) as pool:
            for i, part in enumerate(pool.map(images, subset.items()), 1):
                results.extend(part)
                if i % 25 == 0:
                    print(i, len(subset), len(results), flush=True)
        write(OUT/"repeat_images.csv", results)
    print(len(results), "checks")
