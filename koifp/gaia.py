"""Independent Gaia checks for the missed event and the inverted-run comparison."""
import numpy as np
from astropy.time import Time
from scipy.optimize import least_squares, minimize_scalar
from urllib.parse import urlencode
from slb.archive import get, rows, write
from slb.astrometry import epochs, ep, orbit, projected, transit_means
from slb.catalog import CAT, TAP
from slb.orbits import mass_root
from scripts.search.selection6 import gaia_rvs as sp, rvs_score as sc
from .inputs import OUT, RAW

STARS = {2161250: ("2051797656466491520", 797.478, 1222., 6.3),
         9449320: ("2107412638219912192", 177.1370581, 88.91318664, 18.),
         10389280: ("2131430988692043008", 414.8270456, 358.8042023, None)}


def bkjd(t):
    return Time(2455197.5, t, format="jd", scale="tcb").tdb.jd - 2454833.


def spectra(k):
    sid, t0, p, expected = STARS[k]
    data = sp.read(epochs(sid, "EPOCH_SPECTRUM_RVS"), [sid])
    data.sort("obs_time_rv")
    t = bkjd(np.asarray(data["obs_time_rv"]))
    y, e = [np.ma.asarray(data[name], dtype=float).filled(np.nan) for name in ("flux", "flux_error")]
    use = np.sum(np.isfinite(y+e) & (e > 0), axis=1) > 850
    use &= (np.asarray(data["normalisation_method"]) == 3) & ~np.asarray(data["is_contaminated"], bool)
    ab = sc.prepare(y[use], e[use])[0].sum(axis=1)
    scale = max(1., np.mean(sc.strength(ab)[:, abs(sc.V) > 350]**2))
    sine = -np.sin(2*np.pi*(t[use]-t0)/p)
    fits, _ = sc.optimize(ab/scale, sine, expected)
    return [dict(kic=k, spectra=len(data), used=int(use.sum()), variance_scale=scale,
                 model=name, signed_K=K, gamma=g, score=z) for name, (K, g, z) in fits.items()]


def velocity(sid):
    v = [r for r in rows(epochs(sid, "EPOCH_PARAMETERS_RVS_SINGLE"))
         if r["rv_validity_flag"] == "true" and r["rv_invalid_reason"] == "0"]
    if not v:
        return np.empty((3, 0))
    t, rv, err = np.array([[float(r[x]) for x in
                            ("obs_time_rv", "radial_velocity", "radial_velocity_error")] for r in v]).T
    return bkjd(t), rv, err


def solve(A, y, err):
    b, z = A / err[:, None], y / err
    coef = np.linalg.lstsq(b, z, rcond=None)[0]
    res = z - b @ coef
    return coef, res @ res, np.linalg.inv(b.T @ b)


def circular(k):
    sid, epoch, period, _ = STARS[k]
    t, y, e, X, _ = transit_means(sid)
    phase = 2*np.pi*(t-epoch)/period
    H = X[:, :2]*np.sin(phase[:, None])
    A = np.column_stack([X, H])
    # Include a per-transit noise floor if the nominal uncertainties are too small.
    def loss(j):
        v = np.hypot(j, e)
        return solve(A, y, v)[1] + 2*np.log(v).sum()
    jitter = minimize_scalar(loss, bounds=(0, 1), method="bounded").x
    err = np.hypot(e, jitter)
    coeff, chi, cov = solve(A, y, err)
    full = np.column_stack([A, X[:, :2]*np.cos(phase[:, None])])
    b = dict(kic=k, per=period, bkjd=epoch, n=len(y), jitter=jitter, axis_mas=np.linalg.norm(coeff[-2:]),
             axis_max_se=np.sqrt(np.linalg.eigvalsh(cov[-2:, -2:]).max()), chi=chi,
             gain=solve(X, y, err)[1]-chi, penalty=chi-solve(full, y, err)[1])
    t, rv, e = velocity(sid)
    b["valid_rvs"] = len(t)
    if len(t):
        v = -np.sin(2*np.pi*(t-epoch)/period)
        r, chi, cov = solve(np.c_[np.ones(len(t)), v], rv, e)
        b.update(K=r[1], K_err=np.sqrt(cov[1, 1]*max(1., chi/(len(t)-2))),
                 gamma=r[0], rv_chi=chi, dof=len(t)-2)
    return b


def source(sid):
    req = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv",
               QUERY=f"SELECT * FROM gaiadr4.gaia_source WHERE source_id={sid}")
    src = get(TAP+"?"+urlencode(req), RAW/(sid+".csv"))
    star = next(rows(src))
    assert star["source_id"] == sid
    return star


def eccentric(k, jitter):
    """Lower bound on the astrometric cost at a minimum dark companion mass."""
    sid, c, P, _ = STARS[k]
    px = float(source(sid)["parallax"])
    # Use a relatively heavy primary and a very light companion to minimize reflex motion.
    m1, m2 = 1.5, .2
    axis_au = (P/365.25)**(2/3)*m2/(m1+m2)**(2/3)
    scale = axis_au*px
    k0 = 2*np.pi*axis_au*149597870.7/(86400*P)
    t, y, e, X, _ = transit_means(sid)
    e = np.hypot(e, jitter)
    tr, v, er = velocity(sid)
    er = er*max(1., np.sqrt(solve(np.ones((len(v), 1)), v, er)[1]/(len(v)-1)))
    base = solve(X, y, e)[1]
    vbase = solve(np.ones((len(v), 1)), v, er)[1]
    answer = []
    for ecc in np.arange(20)*.05:
        beta = np.sqrt(1-ecc**2)
        records = []
        for arg in np.deg2rad(np.arange(0, 360, 5) if ecc > 0 else [0]):
            # A foreground lens puts the primary at maximum line-of-sight distance
            # in the circular case, at true longitude pi/2 for any edge-on orbit.
            f0 = np.pi/2-arg
            a = np.arctan2(beta*np.sin(f0), ecc+np.cos(f0))
            M = (a-ecc*np.sin(a)+2*np.pi*(np.r_[t, tr]-c)/P+np.pi) % (2*np.pi)-np.pi
            E = M + .85*ecc*np.sign(np.sin(M))
            for _ in range(10):
                E -= (E-ecc*np.sin(E)-M)/(1-ecc*np.cos(E))
            assert max(abs(E-ecc*np.sin(E)-M)) < 1.e-9
            along = (np.cos(E)-ecc)*np.cos(arg)-beta*np.sin(E)*np.sin(arg)
            H = X[:, :2]*along[:len(t), None]
            fit, chi, cov = solve(np.column_stack([X, H]), y, e)
            # The minimum eigenvalue of the two-coordinate precision matrix
            # bounds the loss for all nodes and all axes >= scale.
            radius = np.linalg.norm(fit[-2:])
            penalty = max(0, scale-radius)**2/np.linalg.eigvalsh(cov[-2:, -2:]).max()
            wave = (along/(1-ecc*np.cos(E)) + ecc*np.cos(arg))[len(t):]
            r, cost, var = solve(np.c_[np.ones(len(v)), wave], v, er)
            chi_rv = cost + max(0, k0/beta-r[1])**2/var[1, 1]
            records.append((chi+penalty-base, chi_rv-vbase))
        ast, rv = np.array(records).T
        answer.append(dict(kic=k, ecc=ecc, primary=m1, minimum_m2=m2, minimum_axis=scale,
                           minimum_K=k0/beta, min_al_cost=ast.min(), min_rv_cost=rv.min(),
                           min_combined_cost=(ast+rv).min()))
    return answer


def constrained():
    """Compare the free Gaia-only fit with a central pulse at the published time."""
    k = 2161250
    c = STARS[k][1]
    star = next(r for r in rows(CAT/"matches.csv") if int(r["number"])==k)
    primary = float(star["mass_flame"])
    results = []
    for floor in (0., .06, .12):
        m, _, bias = orbit(k)
        m.err = np.hypot(m.err, floor)
        m.rhs = m.al/m.err
        fits, _ = m.solve()
        free = projected(m, fits["free"], c)
        a = fits["central"].x
        j = round((a[1]-c)/a[0])
        assert free["node"] == 0
        def at_epoch(v):
            return np.r_[v[0], c+j*v[0], v[1:]]
        fit = least_squares(lambda v:m.evaluate(at_epoch(v)), a[[0,2,3]], x_scale="jac")
        assert fit.success
        z = at_epoch(fit.x)
        d = m.evaluate(z, True)
        p, e, omega, tp, _ = ep.decode(z)
        a1 = d["axis"]/(d["parallax"]-bias)
        mass = mass_root(a1**3/(p/365.25)**2, primary)
        results.append(dict(kic=k, floor_mas=floor, free_chi=free["chi2"], free_dof=free["dof"],
            free_period=free["period"], free_epoch=free["foreground"], free_err=free["formal_days"],
            locked_chi=d["chi2"], locked_dof=free["dof"]+2, delta=d["chi2"]-free["chi2"],
            locked_period=p, formal_error=ep.covariance(fit)[0,0]**.5, eccentricity=e, bkjd=c,
            corrected_px=d["parallax"]-bias, a1_au=a1, primary=primary, dark_secondary=mass,
            k_kms=2*np.pi*a1*ep.AU_DAY/p/np.sqrt(1-e**2)))
    return results


if __name__ == "__main__":
    al = [circular(k) for k in STARS]
    write(OUT/"gaia.csv", al)
    write(OUT/"velocity.csv", [r for k in STARS if STARS[k][-1] for r in spectra(k)])
    write(OUT/"eccentric.csv", eccentric(9449320, al[1]["jitter"]))
    model, _, bias = orbit(2161250)
    result, _ = model.solve()
    write(OUT/"gaia_only.csv", [dict(model=k, **projected(model, r, 797.478))
                                for k, r in result.items()])
    write(OUT/"constrained.csv", constrained())
