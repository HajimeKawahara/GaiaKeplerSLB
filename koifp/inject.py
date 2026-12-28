"""A conditional recovery diagnostic in the fourteen quarters of KIC 2161250."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from slb.archive import DATA, write
from slb.pulse import fast, load
from .audit import KIC, D, EPOCH
from .inputs import OUT
from .light import paths, CAD
from .scan import contrasts, singles


def compare(pair):
    f, raw = pair
    q = f["section"]
    t, n = raw["time"], raw["cadence"]
    cad = f["cadence_days"]
    rng = np.random.default_rng(KIC+q)
    grid = np.arange(t.min()+1, t.max()-1, cad)
    data = []
    y, s = [(raw[key]/np.median(raw[key])-1)*1e6 for key in ("pdc", "sap")]
    # Restrict to places that sample both the pulse and its immediate flanks.
    for c in rng.uniform(t.min()+3*D, t.max()-3*D, 2048):
        if abs(c-EPOCH)<4*D or any(np.sum(abs(t-c-j*D)<.5*D)<.8*D/cad for j in (-1,0,1)):
            continue
        a = ((t-c)/D)**2
        u = np.where(a<.25, .63+.37*np.sqrt(np.maximum(0, 1-4*a)), 0.)
        # 1620 ppm is the mean excess across the published interval.
        pulse = u*(1620/(.63+.37*np.pi/4))
        p, sap = y+pulse, s+pulse
        old = []
        for w in fast.DURATIONS:
            z = fast.scan(t, p*1e-6, grid, w, cad)
            scale = max(1., fast.robust_sigma(z))
            use = abs(grid-c)<D/4
            if np.any(np.isfinite(z[use])):
                old.append((np.nanmax(z[use])/scale, w))
        new = []
        for w, ok, amp, sa, z, sharp, noise in contrasts(t, p, sap, n, np.full(len(t), q)):
            new.extend(r for r in singles(t, w, amp, sa, z, sharp, noise) if abs(r["t"]-c)<D/4)
        z, w = max(old)
        best = max(new, key=lambda r:r["score"], default={})
        data.append(dict(quarter=q, injected=c, old_grid=z, width=w, old_pass=z>=5,
                         new_score=best.get("score"), new_width=best.get("w"),
                         new_resolved=bool(best)))
        if len(data) == 48:
            break
    return data


if __name__=="__main__":
    with ProcessPoolExecutor(7) as pool:
        out = pool.map(compare, load(DATA/paths()[KIC], KIC))
        write(OUT/"injections.csv", [x for v in out for x in v])
