"""Test measured pulse times against the Gaia spectroscopic orbit solutions."""
from collections import defaultdict
from unittest.mock import patch

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

from slb.archive import digest, rows, write
from slb.astrometry import ep, epochs, transit_means
from slb.orbits import CAT, record
from scripts.search.selection6 import rv
from .epoch import compare, singles, repeats
from .rvdata import velocity
from .search import OUT


def windows():
    for r in singles():
        yield r, (r["event"], [float(r["bkjd"])], None, float(r["days"]))
    centers = defaultdict(list)
    for v in rows(OUT/"cycles.csv"):
        if v["clear"] == "True":
            centers[v["clock"]].append(float(v["bkjd"]))
    for r in repeats():
        yield r, (r["clock"], centers[r["clock"]], float(r["period"]), float(r["shape_duration"]))


def fit(r, window, star, h, phase=False):
    uid, times, period, width = window
    x = next(rv.spectroscopic([record(h)]))
    x["tp"] += 2167.  # The shared velocity code uses BTJD. We use BKJD.
    data = velocity(r["source_id"])
    out = dict(number=r["number"], event=uid, source_id=r["source_id"], seed=h["kind"], rv_sha=r["rv_sha"],
               visits=len(times), valid_rv=len(data[0]), catalog_P=x["p"], catalog_K=x["K"],
               primary=star["mass_flame"], radius=star["radius_flame"])
    assert len(data[0]) == int(r["valid_rv"])
    args = data, [x], np.array(times), period or x["p"], width
    z = rv.epoch_fit(*args)
    if "free" in z and not z["success"]:
        def extended(fun, x0, **kwargs):
            z = least_squares(fun, x0, **dict(kwargs, max_nfev=5000))
            if not z.success:
                b = least_squares(fun, z.x, **dict(kwargs, max_nfev=2000, method="dogbox"))
                z = least_squares(fun, b.x, **dict(kwargs, max_nfev=7500, x_scale=1., jac="3-point"))
            return z
        with patch.object(rv, "least_squares", extended):
            z = rv.epoch_fit(*args)
        out.update(retry=True)
    if "free" in z:
        f, g = z["free"], z["foreground"]
        primary = dict(primary_mass_msun=out["primary"], primary_radius_rsun=out["radius"])
        out.update(free_P=f["theta"][0], free_K=f["theta"][1], free_e=f["theta"][2], free_chi=f["chi2"],
                   nearest_days=f["max_offset"], locked_P=g["theta"][0], locked_K=g["theta"][1], locked_e=g["theta"][2],
                   locked_chi=g["chi2"], delta=z["delta_chi2"], converged=f["converged"] and g["converged"],
                   outside_period_window=z["outside_period_window"],
                   **ep.dynamics.scales(primary, g["theta"], 0.))
        if phase:
            out.update(locked_omega=g["theta"][3], locked_tp=g["theta"][4], locked_gamma=g["theta"][5])
    return out


def sky_fit(r, star, al, floor):
    """For an SB1-only seed, compare the RV-predicted dark axis to a free photocentre."""
    t, y, err, base, n = al
    p, k, e, w, tp = (float(r["locked_"+key]) for key in ("P", "K", "e", "omega", "tp"))
    axis = p*k*np.sqrt(1-e*e)/(2*np.pi*ep.AU_DAY)
    bias = float(star["tentative_parallax_bias"] or 0.)
    err = np.hypot(err, floor)
    a = ep.dynamics.apparent(t, base, p, e, w, tp, 0.)/err[:, None]
    b = y/err

    def solve(x, z):
        par, _, rank, _ = np.linalg.lstsq(x, z, rcond=None)
        assert rank == x.shape[1]
        return np.sum((z-x@par)**2), par

    def dark(node):
        # The orbital displacement scales with the bias-corrected parallax.
        shift = axis*(a[:, 5:] @ [np.cos(node), np.sin(node)])
        x = a[:, :5].copy()
        x[:, 4] += shift
        return solve(x, b+bias*shift)

    null, _ = solve(a[:, :5], b)
    free, par = solve(a, b)
    # Also release the orientation at fixed period, eccentricity and periastron time.
    g = ep.dynamics.axes(t, p, e, w, tp)[1]
    tilted, shape = solve(np.column_stack((a, a[:, :2]*g[:, None])), b)
    major, minor = np.linalg.svd(shape[5:].reshape(2, 2), compute_uv=False)
    step = 2*np.pi/64
    start = min(step*np.arange(64), key=lambda x: dark(x)[0])
    opt = minimize_scalar(lambda x: dark(x)[0], bounds=(start-step, start+step), method="bounded")
    assert opt.success
    chi, constrained = dark(opt.x)
    return dict(number=r["number"], event=r["event"], source_id=r["source_id"],
                al_sha=digest(epochs(r["source_id"])), transits=len(t), ccds=n, floor=floor,
                bias=bias, null_chi=null, tilted_chi=tilted, major_mas=major, minor_mas=minor,
                free_chi=free, free_px=par[4]-bias,
                free_mas=np.linalg.norm(par[5:]), dark_px=constrained[4]-bias,
                dark_au=axis, dark_mas=axis*(constrained[4]-bias), node=opt.x % (2*np.pi),
                dark_chi=chi, delta=chi-free, vs_null=chi-null)


def joint_fit(r, al, floor, h, c, period=None):
    """Release the RV elements and fit the AL and velocity transits together."""
    x = next(rv.spectroscopic([record(h)]))
    x.update(tp=x["tp"]+2167., ci=0.)
    t, y, err, base, n = al
    m = ep.Conjunction((t, y, np.hypot(err, floor), base, n), velocity(r["source_id"]), x)
    fits, _ = m.solve()
    free, z, lock, _, _ = compare(m, fits, c, period)
    a, b = (m.evaluate(q, True) for q in (free.x, z))
    return dict(free_period=a["period_days"], free_inc=a["inclination_deg"], free_kms=a["signed_k"],
                free_joint=a["chi2"], free_al=a["al_chi2"], free_velocity=a["rv_chi2"],
                joint_P=b["period_days"], joint_kms=b["signed_k"], locked_joint=b["chi2"],
                joint_al=b["al_chi2"], joint_velocity=b["rv_chi2"], joint_delta=b["chi2"]-a["chi2"],
                joint_converged=free.success and lock.success, free_bound=bool(np.any(free.active_mask)),
                locked_bound=bool(np.any(lock.active_mask)), outside=abs(b["period_days"]-m.p) > m.span+1.e-8)


def positions(results, stars):
    al = {}
    seeds = models()
    periods = {r["clock"]: float(r["period"]) for r in rows(OUT/"periodic.csv")}
    only = {r.get("event") or r.get("clock"): float(r["bkjd"]) for name in ("epoch", "locked")
            for r in rows(OUT/(name+".csv")) if r["status"] == "SB1 only"}
    for r in results:
        if r["event"] not in only:
            continue
        sid = r["source_id"]
        if sid not in al:
            al[sid] = transit_means(sid)
        for floor in (0., .08):
            d = sky_fit(r, stars[r["number"]], al[sid], floor)
            d.update(joint_fit(r, al[sid], floor, seeds[r["number"]], only[r["event"]], periods.get(r["event"])))
            yield d


def returns(r, period, error):
    """Hold out the discovery and check local contrasts near its spectroscopic period."""
    from .background import contrast
    from .search import cached
    t, p, s, _, q = cached(int(r["number"]), r["mode"])
    c, w = float(r["bkjd"]), float(r["days"])
    periods = period+error*np.linspace(-3, 3, 161)
    j = np.arange(np.ceil((t[0]-c-.5*w)/periods.min()), np.floor((t[-1]-c+.5*w)/periods.min())+1)
    centers = c+w*np.linspace(-.5, .5, 11)[None, :, None]+periods[:, None, None]*j[j != 0]
    if not centers.size:
        return dict(trials=0)
    ok, pd = contrast(t, p, q, centers.ravel(), w)
    _, sap = contrast(t, s, q, centers.ravel(), w)
    ok = ok.reshape(centers.shape)
    kept = ok.any(axis=2)
    out = dict(trials=kept.sum())
    if kept.any():
        a, b = (x.mean(axis=1).reshape(centers.shape) for x in (pd, sap))
        m = [np.nanmedian(np.where(ok[kept], x[kept], np.nan), axis=1) for x in (a, b)]
        count = ok[kept].sum(axis=1)
        out.update(minimum=count.min(), maximum=count.max(), best_weaker_median=np.minimum(*m).max())
        mid = ok[80, 5]
        if mid.any():
            out.update(measured=mid.sum(), median_pdc=np.median(a[80, 5, mid]), median_sap=np.median(b[80, 5, mid]))
    return out


def followup(results, stars, seeds):
    """Review isolated events with a broadly compatible RV cost, mass, height and width."""
    from . import localize
    from .review import indexed
    events, px, prf, single = map(indexed, ("events", "pixels", "prf", "concentration"))
    only = {r["event"] for r in rows(OUT/"epoch.csv") if r["status"] == "SB1 only"}
    localize.paths()
    for r in results:
        key, k = r["event"], r["number"]
        if key not in only or float(r["delta"]) >= 20:
            continue
        v = events[key]
        a = float(v["wide_ppm"])/float(r["uniform_point_ppm"])
        d = float(v["days"])/float(r["central_width_days"])
        if not (.1 <= a <= 3 and .18 <= d <= 3 and .18 <= float(r["companion_mass_msun"]) <= 2.1):
            continue
        sigma = next(rv.spectroscopic([record(seeds[k])]))["dp"]
        out = dict(event=key, number=k, height_ratio=a, width_ratio=d, sigma=sigma,
                   **returns(v, float(r["locked_P"]), sigma))
        if v["mission"] == "Kepler":
            if key not in prf:
                localize.fields([stars[k]])
                localize.calibration(px[key])
                prf[key] = localize.measure((stars[k], [px[key]]))[0]
                single[key] = localize.concentration({**px[key], **prf[key]})
            out.update({x: prf[key][x] for x in ("field_sha", "prf_sha", "fixed_ppm", "offset",
                                                  "injection_95", "target_loss", "nearest_loss")})
            out.update({x: single[key][x] for x in ("target_z", "peak_z", "others_z")})
        yield out


def models():
    sb1 = {}
    for r in rows(CAT/"solutions.csv"):
        if r["modeled"] == "1" and r["kind"] in ("SB1", "AstroSpectroSB1"):
            if r["kind"] == "SB1" or r["number"] not in sb1:
                sb1[r["number"]] = r
    return sb1


if __name__ == "__main__":
    sources = {r["source_id"]: r for r in rows(OUT/"rv_sources.csv")}
    sb1 = models()
    stars = {s["number"]: s for s in rows(CAT/"matches.csv")}
    results = []
    for r, w in windows():
        k = r["number"]
        if k in sb1:
            source = sources[r["source_id"]]
            results.append(fit(dict(r, valid_rv=source["valid"], rv_sha=source["sha256"]), w,
                               stars[k], sb1[k], phase=True))
    write(OUT/"sb1.csv", results)
    print(len(results), "spectroscopic checks")
    write(OUT/"sb1_sky.csv", list(positions(results, stars)))
    write(OUT/"sb1_followup.csv", list(followup(results, stars, sb1)))
