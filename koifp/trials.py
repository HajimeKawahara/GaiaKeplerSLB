"""Measure how often a period and phase scan can match the weak 88.9 d signal."""
import json
import numpy as np
from slb.archive import write
from .inputs import WORK, OUT
from .light import CAD, curve
from .profile import local_noise

K = 9449320


def run():
    t, p, s, n, q = curve(K)
    noise = local_noise(p, q)
    r = next(r for r in json.loads((WORK/"profiles"/f"{K}.json").read_text())["folds"]
             if r["fixed"])
    d = r["width"]
    prefix = np.r_[0., p.cumsum()]

    def stack(c, per):
        # Vectorized equivalent of profile.repeated for the PDCSAP statistic.
        time = c[:, None] + per[:, None]*np.arange(17)
        idx = np.searchsorted(t, time[:, :, None] + d*np.arange(-1.5, 2))
        count = np.diff(idx)
        ok = (count[:, :, 1] >= max(2., .62*d/CAD)) & (count[:, :, ::2].min(axis=2) >= .5*d/CAD)
        quarter = q[np.minimum(idx[:, :, 0], len(q)-1)]
        ok &= quarter == q[idx[:, :, -1]-1]
        z = np.diff(prefix[idx])/count.clip(min=1)
        z = ok*(z[:, :, 1] - .5*(z[:, :, 0]+z[:, :, 2]))
        N = ok.sum(axis=1)
        var = np.sum(ok*noise[quarter]**2*((1/count.clip(min=1)) @ [.25, 1., .25]), axis=1)
        v = np.sum(z*z, axis=1)-z.sum(axis=1)**2/N.clip(min=1)
        err = np.sqrt(np.maximum(var, N/(N-1).clip(min=1)*v))
        return z.sum(axis=1)/err.clip(min=.01), N

    ref, n = stack(np.array([r["t"]]), np.array([r["period"]]))
    assert np.isclose(ref[0], r["sn"]) and n[0] == 3
    rng = np.random.default_rng(9449320)
    summary = []
    # Conditional on the observed trace and its gaps. Count alternative maxima,
    # not independent experiments or a formal false-alarm probability.
    for label in ("fixed_period", "80_to_100_days"):
        groups = []
        for i in range(128):
            P = np.full(8192, r["period"]) if label == "fixed_period" else rng.uniform(80, 100, 8192)
            c = t.min()-2*d + P*rng.random(len(P))
            z, count = stack(c, P)
            # Exclude repeats of the observed window, including near aliases.
            same = np.zeros(len(P), bool)
            for j in (0, 5, 9, 13):
                a = r["t"]+j*r["period"]-c
                same |= abs(a-P*np.rint(a/P)) < 2*d
            groups.append(z[(count >= 3) & ~same])
        allz = np.concatenate(groups)
        mx = np.array([max(z) for z in groups])
        summary.append(dict(kic=K, search=label, period=r["period"], bkjd=r["t"], days=d,
            observed=ref[0], blocks=len(groups), per_block=len(P), valid=len(allz),
            ge=int(sum(allz >= ref[0])), max_z=mx.max(), ge_blocks=int(sum(mx >= ref[0])),
            median_max=np.median(mx), q95_max=np.quantile(mx, .95)))
    write(OUT/"trial_counts.csv", summary)


if __name__ == "__main__":
    run()
