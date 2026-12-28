"""Test the astrometric velocity prediction in the Gaia Ca II triplet spectra."""
import numpy as np
from scipy.special import logsumexp

from joint import inputs, spectra
from joint.combine import weights, quantile
from slb.archive import digest, rows, write
from slb.astrometry import ep, epochs
from slb.catalog import CAT
from .review import load
from .search import OUT

GRID = np.arange(-100., 100.01, .5)


def selected():
    seen = set()
    for r in load("epoch")+load("locked")+load("other_seeds"):
        if r["status"] != "tested" or r["locked_bound"] != "False" or r.get("floor") == "0.08":
            continue
        key = r.get("clock") or r["event"]
        if key not in seen and (float(r["delta"]) < 20 or key == "211996306-P1"):
            seen.add(key)
            yield r


def fit(r, strict):
    k = int(r["number"])
    sid = inputs.STARS[k]["source_id"]
    assert r["source_id"] == sid
    key = r.get("clock") or r["event"]
    p, amp, e, w, tp = (float(r[h]) for h in ("locked_P", "expected_K", "locked_e", "omega_rad", "tp_bkjd"))
    out = dict(event=key, number=k, source_id=sid, strict=strict, period=p, dark_K=amp,
               sha256=digest(epochs(sid, "EPOCH_SPECTRUM_RVS")))
    if "solution" in r:
        out["solution"] = r["solution"]
    t = spectra.selected(k, strict)[0]
    out.update(visits=len(t))
    if len(t) < 3 or len(np.unique(spectra.sc.groups(t))) < 2:
        return out, []
    t, lines, scale = spectra.prepare(k, strict)
    ab = lines.sum(axis=1)
    wave = ep.rv((p, 1., e, w, tp, 0.), t)
    v = np.r_[amp, 0., -amp, GRID][:, None]*wave
    def score(speed, data=ab):
        return logsumexp(spectra.grid_likelihood(speed, data, 0., 0.)[0], axis=1)
    ll = score(v)
    assert np.isfinite(ll).all()
    lo, med, hi = quantile(GRID, weights(ll[3:]))
    # Transits less than two days apart stay together.
    blocks = spectra.sc.groups(t)
    normal = spectra.sc.values(ab, v[:3, None, :]+spectra.GAMMA[:, None])
    drops = []
    for j in np.unique(blocks):
        part = normal[..., blocks != j].sum(axis=-1)
        a, b, _ = logsumexp(spectra.integrated(*part), axis=-1)
        drops.append(a-b)
    out.update(scale=scale, groups=len(drops), K16=lo, K50=med, K84=hi,
               log_pred_constant=ll[0]-ll[1], log_pred_reversed=ll[0]-ll[2],
               min_drop=min(drops), max_drop=max(drops))
    for j in range(3):
        a, b = score(v[:2], lines[:, j])
        out[f"line{j+1}"] = a-b
    if k == 249234732:
        offsets = np.arange(128)*p/128
        phases = [ep.rv((p, amp, e, w, tp+dt, 0.), t) for dt in offsets]
        out["best_phase_log_pred_constant"] = score(np.array(phases)).max()-ll[1]
    curve = [dict(event=key, strict=strict, K=a, log_relative=b-ll[1]) for a, b in zip(GRID, ll[3:])]
    return out, curve


if __name__ == "__main__":
    targets = list(selected())
    ids = {r["number"] for r in targets}
    inputs.STARS.update({int(r["number"]): r for r in rows(CAT/"matches.csv") if r["number"] in ids})
    results, curves = [], []
    for r in targets:
        for strict in (False, True):
            summary, curve = fit(r, strict)
            results.append(summary)
            if summary["number"] in (249234732, 7811112, 9703584, 2161250, 12254688, 7190639):
                if summary["event"].endswith(("-P1", "-n+1", "-n+47", "-n+4")):
                    curves.extend(curve)
            print(summary["event"], strict, summary["visits"], summary.get("log_pred_constant"), flush=True)
    write(OUT/"spectra.csv", results)
    write(OUT/"velocity_grid.csv", curves)
