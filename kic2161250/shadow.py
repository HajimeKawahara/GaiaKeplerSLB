"""Calibrate a search for an isolated eclipse against the fitted Kepler noise."""
from unittest.mock import patch
import numpy as np

from .followup import KIC, OUT, inputs, write
from joint import eclipse
from rescan.lens import trimmed
from slb.pixels import CAD


def search(case, table, precision, trials):
    # Before fitting a secondary, 99% of conjunction times span BKJD 1157–1521.
    t = np.arange(115000, 153001, 2)/100.
    width = np.arange(75, 151, 5)/100.
    mid, dur = (a.ravel() for a in np.meshgrid(t, width))
    sample = np.flatnonzero((table[:, 0] > t.min()-1) & (table[:, 0] < t.max()+1))
    indices = np.flatnonzero(np.isin(table[:, 4], np.unique(table[sample, 4])))
    time = table[indices, 0]
    rng = np.random.default_rng(KIC)
    noise = np.empty((len(time), trials))
    variance = np.zeros(len(mid))
    for block in np.split(np.arange(len(indices)), np.flatnonzero(np.diff(table[indices, 4]))+1):
        use = indices[block]
        assert np.array_equal(table[use, 3], np.arange(len(use)))
        # If P is the projected precision, P times a null residual has covariance P.
        chol = np.linalg.cholesky(precision[use, :len(use)])
        noise[block] = chol @ rng.standard_normal((len(use), trials))
        u = time[block]
        near = np.flatnonzero((mid > u[0]-.8) & (mid < u[-1]+.8))
        for j in np.array_split(near, 1+len(near)//1024):
            h = np.clip(.5+(.5*dur[j, None]-abs(mid[j, None]-u))/CAD, 0., 1.)
            variance[j] += ((h@chol)**2).sum(axis=1)

    # Sum full exposures with a cumulative sum and integrate both partial edges.
    assert np.min(np.diff(time)) > .99*CAD
    def box(values, j):
        def integral(edge):
            i = np.searchsorted(time, edge-CAD/2)
            total = values[i]
            for m in (i, i+1):
                q = m.clip(max=len(time)-1)
                frac = np.clip(.5+(edge-time[q])/CAD, 0., 1.)*(m < len(time))
                mask = frac > 0
                total[mask] += frac[mask, None]*(values[q[mask]+1]-values[q[mask]])
            return total
        return integral(mid[j]+dur[j]/2)-integral(mid[j]-dur[j]/2)

    count = box(np.arange(len(time)+1)[:, None].astype(float), slice(None)).ravel()
    use = np.flatnonzero((count*CAD > .80*dur) & (variance > 0))
    sigma = np.sqrt(variance[use])
    obs = np.r_[0., -table[indices, 1].cumsum()][:, None]
    z = box(obs, use).ravel()/sigma
    for k in np.arange(0, len(use), 5001):
        j = use[k]
        h = np.clip(.5+(.5*dur[j]-abs(mid[j]-time))/CAD, 0., 1.)
        np.testing.assert_allclose([h.sum(), -h@table[indices, 1]/sigma[k]], [count[j], z[k]], atol=1e-8)
    mock = np.vstack([np.zeros(trials), noise.cumsum(axis=0)])
    del noise
    maxima, minima = np.full((2, trials), -np.inf)
    for i in range(0, len(use), 128):
        j = use[i:i+128]
        v = box(mock, j)/np.sqrt(variance[j, None])
        maxima = np.maximum(maxima, v.max(axis=0))
        minima = np.maximum(minima, -v.min(axis=0))
    peaks = []
    for sign, label in [(1, "dip"), (-1, "rise")]:
        selected = []
        for k in np.argsort(-sign*z):
            j = use[k]
            if all(abs(mid[j]-a) > 1.5 for a in selected):
                selected.append(mid[j])
                dist = maxima if sign == 1 else minima
                peaks.append(dict(case=case, kind=label, rank=len(selected), bkjd=mid[j], width_d=dur[j],
                    covered=count[j]*CAD/dur[j], depth_ppm=z[k]/sigma[k], error_ppm=1/sigma[k],
                    score=sign*z[k], windows=len(use), exceed=int((dist >= sign*z[k]).sum()),
                    either=int((np.maximum(maxima, minima) >= sign*z[k]).sum()), trials=trials))
                if len(selected) == 12:
                    break
    if case == "base":
        write(OUT/"eclipse_null.csv", [dict(max_dip=a, max_rise=b) for a, b in zip(maxima, minima)])
    print(case, peaks[0], flush=True)
    return peaks


if __name__ == "__main__":
    with np.load(inputs.WORK/f"{KIC}_precision.npz") as f:
        results = search("base", f["table"], f["precision"], 16384)
    for case, options in [("flags", dict(allow=8192|128)), ("short", dict(spacing=5.)),
                          ("pdc_trim", dict(band="pdc")), ("sap_trim", dict(band="sap"))]:
        with patch.object(eclipse, "flux", trimmed if case.endswith("_trim") else eclipse.flux):
            tab, mat, _ = eclipse.build(KIC, **options)
        results.extend(search(case, tab, mat, 4096))
    write(OUT/"eclipse_scan.csv", results)
