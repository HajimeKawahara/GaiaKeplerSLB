"""Conditional lens tests on two targets from the inverted DR25 run."""
import numpy as np
from scipy.optimize import minimize

from joint.measurements import flux, series
from joint.model import _orbit, predict
from slb.archive import write
from slb.astrometry import transit_means
from slb.pixels import CAD, ROLLING
from .review import load
from .search import OUT, WORK


def windows(r, band="pdc", half=.62, allow=0, parity=None):
    period, center = float(r.get("period", 0)), float(r["bkjd"])
    blocks = []
    for quarter, (_, d) in sorted(series(int(r["number"])).items()):
        t, y, err = flux(d, band, allow)
        cycles = np.unique(np.rint((t-center)/period)).astype(int) if period else [0]
        for i in cycles:
            if parity is not None and i % 2 != parity:
                continue
            mid = center+i*period
            use = abs(t-mid) < half
            x = t[use]-mid
            if min((x < -.18).sum(), (x > .18).sum()) < 5 or (abs(x) < .11).sum() < 3:
                continue
            ref = np.median(y[use][abs(x) > .18])
            scale = 1+ref/1e6
            blocks.append(np.column_stack((t[use], (y[use]-ref)/scale, err[use]/scale, x,
                                           np.full(x.size, i), np.full(x.size, quarter))))
    return np.concatenate(blocks)


def sky(r, nodes=128):
    """Profile position, motion, parallax, node and both inclination signs."""
    t, y, err, x, _ = transit_means(r["source_id"])
    sigma = np.hypot(err, float(r["floor"]))
    y = y-float(r["bias"])*x[:, 4]
    phase = 2*np.pi*(t-float(r["bkjd"]))/float(r["period"])
    f = -np.sin(phase)[:, None]*x[:, :2]
    g = np.cos(phase)[:, None]*x[:, [1, 0]]*[-1, 1]
    # Project out the four position and motion terms. Fit the corrected
    # parallax to its annual factor plus the orbit in au at each node.
    reduced = np.linalg.qr(np.c_[x, f, g, y]/sigma[:, None], mode="r")[4:, 4:]
    gram = reduced.T@reduced
    null = gram[0, -1]**2/gram[0, 0]
    node = np.arange(nodes)*(2*np.pi/nodes)
    u = np.array([np.cos(node), np.sin(node)])
    shape = np.vstack([np.ones(2*nodes), np.c_[u, u], np.c_[u, -u]])
    i, j = np.tril_indices(5)
    linear = (gram[-1, :5, None]*shape).T
    quad = (shape[i]*shape[j]*(gram[i, j]*(2-(i == j)))[:, None]).T

    def gain(axis, ci):
        p = np.array([np.ones_like(axis), axis, axis, axis*ci, axis*ci])
        chi = np.maximum(0, linear@p)**2/(quad@(p[i]*p[j]))
        return .5*(chi.max(axis=0)-null)
    return gain


def score(v, data):
    return _orbit.calc(np.atleast_2d(v), data, np.empty((0, 9)), np.empty((0, 5)), 4)


def noise(v, data):
    def loss(logs):
        v[15:18] = logs
        return -score(v, data)[0, 0]
    sol = minimize(loss, np.log([60., 160., .18]), method="L-BFGS-B",
                   bounds=[(-3., 8.5), (-3., 9.), (-5., .7)])
    assert sol.success
    v[15:18] = sol.x
    return -sol.fun


def profiles():
    r = next(z for z in load("invpc_gaia") if z["event"] == "009632829-01")
    grid = [z for z in load("invpc_velocity_grid") if z["event"] == r["event"] and z["strict"] == "False"]
    speed, logrv = np.array([[float(z["K"]), float(z["log_relative"])] for z in grid]).T
    tests = dict(standard={}, sap=dict(band="sap"), rolling=dict(allow=ROLLING), longer=dict(half=1.),
                 even=dict(parity=0), odd=dict(parity=1), smaller={}, larger={}, low_mass={},
                 weak_limb={}, strong_limb={}, diluted={}, fine={})
    for name, kwargs in tests.items():
        scale = 2 if name == "fine" else 1
        sky_gain = sky(r, 128*scale)
        data = windows(r, **kwargs)
        v = np.zeros(25)
        v[0], v[1], v[6], v[7] = (float(r[x]) for x in ("period", "bkjd", "primary", "radius"))
        v[9], v[12], v[13] = 1.2, .36, .5
        null = noise(v, data)
        v[6] *= .9 if name == "low_mass" else 1.
        v[7] *= {"smaller": .9, "larger": 1.1}.get(name, 1.)
        v[12] = {"weak_limb": .4, "strong_limb": .8}.get(name, .6)**2
        v[14] = .9 if name == "diluted" else 1.
        base = dict(event=r["event"], test=name, visits=len(np.unique(data[:, 4])), cadences=len(data),
                    primary=v[6], radius=v[7], limb=np.sqrt(v[12]), fraction=v[14],
                    white=np.exp(v[15]), red=np.exp(v[16]), tau=np.exp(v[17]))
        for model, end in (("point", 100), ("cold_wd", 56)):
            mass, b = np.meshgrid(np.arange(20*scale, end*scale+1)/(40*scale),
                                  np.arange(100*scale+1)/(100*scale), indexing="ij")
            states = np.tile(v, (mass.size, 1))
            states[:, 9], states[:, 4] = mass.ravel(), b.ravel()
            if model == "cold_wd":
                z = (states[:, 9]/1.44)**(2/3)
                states[:, 22] = .0112*np.sqrt(1/z-z)
            y = score(states, data)
            phot, k = y[:, 0]-null, y[:, 8]
            axis = y[:, 9]*states[:, 9]/(states[:, 6]+states[:, 9])
            pos = sky_gain(axis, y[:, 7])
            assert speed.min() <= k.min() < k.max() <= speed.max()
            vel = np.interp(k, speed, logrv)
            total = phot+pos+vel
            idx = np.arange(len(mass))*mass.shape[1]
            best = idx+total.reshape(mass.shape).argmax(axis=1)
            alone = idx+phot.reshape(mass.shape).argmax(axis=1)
            peak = predict(states[best], v[1], 1)[:, 0].sum(axis=1)
            for j, i in enumerate(best):
                yield dict(base, model=model, mass=states[i, 9], flux_best=phot[alone[j]],
                           flux_impact=states[alone[j], 4], hours=48*np.sqrt(1-states[i, 4]**2)/y[i, 12],
                           impact=states[i, 4], peak=peak[j], K=k[i], axis_au=axis[i],
                           flux=phot[i], position=pos[i], velocity=vel[i], total=total[i])


def parity():
    """Measure the same pulse on both cycle parities and test two specified dip times."""
    r = next(z for z in load("invpc_gaia") if z["event"] == "009632829-01")
    wd = max((z for z in load("invpc_mass") if z["test"] == "fine" and z["model"] == "cold_wd"),
             key=lambda z: float(z["total"]))
    v = np.zeros(25)
    v[0], v[1], v[6], v[7] = (float(r[x]) for x in ("period", "bkjd", "primary", "radius"))
    v[4], v[9], v[12:14] = float(wd["impact"]), float(wd["mass"]), [.36, .5]
    z = (v[9]/1.44)**(2/3)
    v[22] = .0112*np.sqrt(1/z-z)
    for name, options in (("standard", {}), ("sap", dict(band="sap")),
                          ("rolling", dict(allow=ROLLING)), ("longer", dict(half=1.))):
        for place, delay in (("pulse", 0.), ("half", v[0]/2), ("late", v[0]/2+.52)):
            data = windows(dict(r, bkjd=v[1]+delay), **options)
            v[14] = 0.
            noise(v, data)
            white, red, tau = np.exp(v[15:18])
            v[14] = 1.
            visits = []
            for cycle, quarter in np.unique(data[:, 4:6], axis=0):
                t, y, err, x = data[(data[:, 4] == cycle) & (data[:, 5] == quarter), :4].T
                if place == "pulse":
                    h = predict(v, t, 1)[0].sum(axis=1)/float(wd["peak"])
                else:
                    h = np.clip(.5+(float(wd["hours"])/48-abs(x))/CAD, 0., 1.)
                cov = np.diag(err**2+white**2)+red**2*np.exp(-abs(x[:, None]-x)/tau)
                design = np.c_[h, np.ones_like(x), x, x*x]
                inv = np.linalg.solve(cov, design).T
                var = np.linalg.inv(inv@design)
                visits.append((cycle, quarter, var[0]@inv@y, 1/var[0, 0]))
            i, q, y, w = np.array(visits).T

            def estimate(use):
                even, odd = [np.average(y[use & (i%2 == k)], weights=w[use & (i%2 == k)]) for k in (0, 1)]
                return np.array([np.average(y[use], weights=w[use]), even, odd, odd-even])

            quarters = np.unique(q)
            full = estimate(np.ones(len(i), bool))
            loo = np.array([estimate(q != a) for a in quarters])
            error = loo.std(axis=0)*np.sqrt(len(quarters)-1)
            out = dict(event=r["event"], test=name, place=place, delay_days=delay,
                       quarters=len(quarters), visits=len(i), even=(i%2 == 0).sum(), odd=(i%2 == 1).sum(),
                       white=white, red=red, tau=tau)
            for j, key in enumerate(("all", "even", "odd", "difference")):
                out[key+"_ppm"], out[key+"_err"] = full[j], error[j]
            yield out


def example():
    """Check one long eccentric counterexample to the short circular test on KIC 10547494."""
    from koifp.gaia import solve
    from .rvdata import velocity
    r = next(z for z in load("invpc_pixels") if z["event"] == "10547494-10-n+2")
    ref = next(z for z in load("invpc_gaia") if z["number"] == r["number"])
    t, y, err, x, _ = transit_means(ref["source_id"])
    y -= x[:, 4]*float(ref["bias"])
    tr, rv, er = velocity(ref["source_id"], WORK/"invpc")
    data = windows(r, half=1.)
    v = np.zeros(25)
    # A rounded trial chosen after exploring long orbits. No estimate of the orbital period.
    p, ecc, w, m = 10000., .895, 1.685, .44
    v[:6] = p, float(r["bkjd"]), ecc*np.cos(w), ecc*np.sin(w), -.825, 3.46
    v[6], v[7], v[9], v[11], v[12], v[13] = float(ref["primary"]), float(ref["radius"]), m, 1., .36, .5
    z = (m/1.44)**(2/3)
    v[22] = .0112*np.sqrt(1/z-z)
    baseline = noise(v, data)
    v[14] = 1.
    fit = score(v, data)[0]
    trial = x.copy()
    trial[:, 4] += (predict(v, t, 2)[0]*x[:, :2]).sum(axis=1)
    wave = predict(v, tr)[0]
    for floor in (0., .08):
        sigma = np.hypot(err, floor)
        par, chi, _ = solve(trial, y, sigma)
        for cut in (False, True):
            keep = abs(rv-np.median(rv)) < 5*er if cut else np.ones(len(rv), bool)
            weights = 1/(er[keep]**2+1)
            def cost(a):
                return np.sum(weights*(a-np.average(a, weights=weights))**2)
            yield dict(event=r["event"], period=p, e=ecc, omega=w, impact=v[4], node=v[5],
                       primary=v[6], radius=v[7], mass=m, hours=48*np.sqrt(1-v[4]**2)/fit[12],
                       K=fit[8], peak=predict(v, v[1], 1).sum(), points=len(data), flux=fit[0]-baseline,
                       floor=floor, visits=len(t), parallax=par[4], al_chi=chi,
                       al_delta=chi-solve(x, y, sigma)[1], clip=cut, velocities=keep.sum(),
                       rv_delta=cost((rv-wave)[keep])-cost(rv[keep]))


if __name__ == "__main__":
    write(OUT/"invpc_mass.csv", list(profiles()))
    write(OUT/"invpc_parity.csv", list(parity()))
    write(OUT/"invpc_example.csv", list(example()))
