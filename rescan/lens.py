"""Fit KIC 2161250 with the existing joint model in a separate process."""
import sys
import numpy as np

from joint import inputs, model, sample, eclipse, posterior, diagnostics, refine, primary, spectra
from joint.combine import combine, load
from joint.measurements import flux
from joint.rv_checks import predictive
from slb.archive import rows, write
from slb.catalog import CAT
from .search import OUT

KIC = 2161250


def configure():
    r = next(r for r in rows(OUT/"events.csv") if r["event"] == "2161250-8-n+1")
    inputs.STARS[KIC] = next(x for x in rows(CAT/"matches.csv") if x["number"] == str(KIC))
    inputs.PRI[KIC] = [(8, float(r["bkjd"]))]
    # Initialize near the central AL solution. All seven values vary in the fit.
    model.SEED[KIC] = (1235.27, -.08965, .0427, .35, .99252, .46, .4374)


def trimmed(*args):
    """Exclude the two days on either side of gaps and quarter edges."""
    t, y, e = flux(*args)
    boundaries = np.flatnonzero(np.diff(t) > .35)
    edges = t[np.r_[0, boundaries, boundaries+1, len(t)-1]]
    keep = np.min(abs(t[:, None]-edges), axis=1) > 2.
    return t[keep], y[keep], e[keep]


def sensitivity():
    from unittest.mock import patch
    from scipy.special import logsumexp
    from joint.alternate import OPTIONS
    from joint.combine import weights, quantile
    a = load(KIC, "refined")
    q, z = a["q"], a["z"]
    before = a["base"]+a["rv"]-a["proposal"]
    t = q[:, 1]+z[:, 14]
    variants = {**OPTIONS, "sap_trim": dict(band="sap"), "pdc_trim": dict(band="pdc")}
    for label in ["base", *variants]:
        if label == "base":
            v = a["stats"]
        else:
            with patch.object(eclipse, "flux", trimmed if label.endswith("_trim") else flux):
                table, matrix, records = eclipse.build(KIC, **variants[label])
            write(OUT/f"eclipse_noise_{label}.csv", records)
            v = eclipse.evaluate(q, z, table, matrix)
        lw = before+eclipse.score(q, v)
        w = weights(lw)
        g = np.bincount(a["group"], weights=w)
        reverse = before+eclipse.score(q, v, -1)
        neg = np.bincount(a["group"], weights=weights(reverse))
        r = dict(number=KIC, variant=label, log_eclipse=logsumexp(lw)-logsumexp(before),
                 log_reverse=logsumexp(reverse)-logsumexp(before), kish=1/(g@g), max_group=g.max(),
                 reverse_kish=1/(neg@neg), best_time=t[lw.argmax()], reverse_time=t[reverse.argmax()])
        r["stable"] = r["kish"] >= 100 and r["max_group"] < .05
        if not r["stable"]:
            yield r
            continue
        r.update(near1324=w[abs(t-1324.10)<.3].sum(), near1399=w[abs(t-1399.57)<.3].sum())
        for name, x in (("P", q[:, 0]), ("mass", q[:, 9]), ("temp", np.exp(q[:, 10]))):
            for u, y in zip((16, 50, 84), quantile(x, w)):
                r[f"{name}{u}"] = y
        print(label, r, flush=True)
        yield r


if __name__ == "__main__":
    configure()
    stage = sys.argv[1]
    if stage == "base":
        sample.sample(KIC, first=int(sys.argv[2]), ensembles=1, burn=12000, draws=180000, thin=180, threads=2)
    elif stage in ("other", "narrow", "flags"):
        sample.sample(KIC, tag=stage, ensembles=2, burn=3200, draws=10000, threads=2)
    elif stage == "eclipse":
        tab, mat, records = eclipse.build(KIC)
        write(OUT/"eclipse_noise.csv", records)
        np.savez(inputs.WORK/f"{KIC}_precision.npz", table=tab, precision=mat)
    elif stage == "combine":
        for tag in ("base", "other", "narrow", "flags"):
            combine(KIC, tag)
    elif stage == "refine":
        # The base runs already have the length required by joint.refine.
        for i in range(4):
            path = inputs.WORK/f"{KIC}_long_{i}.npz"
            source = inputs.WORK/f"{KIC}_base_{i}.npz"
            if not path.exists():
                path.symlink_to(source.name)
            assert path.samefile(source)
        # Proposal centers from the narrow peaks in the first importance pass.
        refine.BASE[KIC] = (-.09, .10)
        refine.KNOTS[KIC] = [(t, None) for t in (1324.10, 1399.57, 1394.71, 1246.95, 1259.80, 1302.27)]
        refine.refine(KIC, reps=11)
    elif stage == "report":
        a = load(KIC, "refined")
        posterior.OUT = primary.OUT = OUT
        names = ["posterior", "coverage", "windows", "rv_forecast", "sensitivity"]
        for name, records in zip(names, posterior.publish(KIC, a), strict=True):
            write(OUT/f"lens_{name}.csv", records)
        write(OUT/"lens_mixing.csv", list(diagnostics.mixing(KIC, "base")))
        write(OUT/"lens_precision.csv", list(diagnostics.precision(KIC, a)))
        write(OUT/"lens_velocity.csv", list(predictive(KIC, a)))
        write(OUT/"lens_primary.csv", primary.observations(KIC))
        write(OUT/"lens_spectra.csv", [spectra.check(KIC, strict, False) for strict in (False, True)])
    elif stage == "rear":
        write(OUT/"lens_rear.csv", list(sensitivity()))
    elif stage == "verify":
        from joint.verify import check
        m = model.Model(KIC)
        with np.load(OUT/f"{KIC}.npz") as f:
            write(OUT/"lens_numerics.csv", [check(m, x, z) for x, z in zip(f["q"][::512], f["z"][::512])])
    else:
        raise ValueError(stage)
