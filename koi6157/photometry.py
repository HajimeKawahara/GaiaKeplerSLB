"""Exposure-integrated depths, with errors from displaced measurements."""
import numpy as np
from .data import C, CAD, D, FRONT, KOI, SECOND, OUT, WORK, curves, series, box, write


def weights(t, centers, width=D, half=.5, cadence=CAD, pos=None):
    """Linear depth estimator at arbitrary centers, with missing samples removed."""
    n = int(np.ceil(half/cadence))+2
    idx = (np.searchsorted(t, centers)[:, None]+np.arange(-n, n))
    valid = (idx >= 0) & (idx < len(t))
    idx = idx.clip(0, len(t)-1)
    x = (t[idx]-centers[:, None])/half
    valid &= abs(x) < 1
    h = np.clip((width/2-abs(x)*half)/cadence+.5, 0., 1.)*valid
    cov = h.sum(axis=1)*cadence/width
    good = (cov > .60) & np.all([((x*s > .5*width/half) & valid).sum(axis=1)
                                  >= max(4, .4*half/cadence) for s in (-1, 1)], axis=0)
    a = np.stack((np.ones_like(x), x, x*x), axis=2)
    if pos is not None:
        a = np.concatenate((a, pos[idx]), axis=2)
    a = np.where(valid[:, :, None], a, 0.)
    u = np.zeros_like(h)
    # Batch over time shifts, leaving the same weights for each pixel.
    m = a[good]
    g = h[good, :, None]
    b = m.swapaxes(1, 2)
    if pos is None:
        beta = np.linalg.solve(b@m, b@g)
    else:
        beta = np.linalg.pinv(b@m, rcond=1e-12)@(b@g)
    w = (m@beta-g)[:, :, 0]
    u[good] = w/np.sum(w*w, axis=1)[:, None]
    return idx, u, cov, good


def depths(t, y, centers, width=D, half=.5, cadence=CAD):
    idx, u, cov, ok = weights(t, centers, width, half, cadence)
    return np.where(ok, np.sum(u*y[idx], axis=1), np.nan), cov


def controls(t, c, half, cadence=CAD):
    # Match the epoch's nominal cadence offset without repeating the event.
    trial = c+cadence*np.arange(np.ceil((t[0]-c)/cadence), (t[-1]-c)/cadence, 3.)
    return trial[np.all(abs(trial[:, None]-np.r_[c, FRONT]) > half+1., axis=1)]


def run():
    details, tests, folded = [], [], []
    for clock, (epoch, period, hours) in (("KOI", KOI), ("DV", SECOND)):
        for band, allow, half in ([(b, 0, h) for b in ("PDCSAP_FLUX","SAP_FLUX","DV2")
                                   for h in (.2,.3,.5,1.,2.)]+[("PDCSAP_FLUX", 8320, .5)]):
            table = []
            for n in range(len(C)):
                q, c = n+2, epoch+n*period
                t, y = series(q, band, allow)
                shift = controls(t, c, half)
                # Limit memory for two-day windows.
                z = [depths(t, y, a, hours/24, half) for a in np.array_split(np.r_[c, shift], 6)]
                depth, null = z[0][0][0], np.concatenate([r[0] for r in z])[1:]
                null = null[np.isfinite(null)]
                ok = np.isfinite(depth)
                sigma = np.std(null, ddof=1)
                info = dict(clock=clock, band=band, allowed=allow, half_d=half, cycle=n, quarter=q,
                            bkjd=c, coverage=z[0][1][0], depth_ppm=depth if ok else "",
                            noise_ppm=sigma, controls=len(null))
                if half == .5 and not allow:
                    details.append(info)
                if not ok:
                    continue
                table.append((n, depth, sigma))
                if clock == "KOI" and band == "PDCSAP_FLUX" and half == .5 and not allow:
                    d = curves()[q]
                    sel = abs(t-c)<half
                    x = t[sel]-c
                    residual = y[sel]+depth*box(x)
                    flux = y[sel]-np.polyval(np.polyfit(x,residual,2),x)
                    k = d["CADENCENO"][np.searchsorted(d["TIME"],t[sel])].astype(int)
                    folded.extend(zip(np.full(len(x),n),x,flux,k))
            nn, a, scatter = np.asarray(table).T
            err = np.linalg.norm(scatter)/len(a)
            loo = (a.sum()-a)/(len(a)-1)
            row = dict(clock=clock, band=band, allowed=allow, half_d=half, count=len(a),
                       positive=sum(a>0), depth_ppm=a.mean(), noise_ppm=err,
                       fixed_score=a.mean()/err, early_ppm=a[:7].mean(), late_ppm=a[7:].mean(),
                       even_ppm=a[nn%2==0].mean(), odd_ppm=a[nn%2==1].mean(),
                       loo_min_ppm=loo.min(), loo_max_ppm=loo.max())
            tests.append(row)
            if half==.5:
                print(clock, band, allow, len(a), np.round([a.mean(), err, a.mean()/err], 2))
    write(OUT/"events.csv", details)
    write(OUT/"depths.csv", tests)
    np.save(WORK/"fold.npy", np.array(folded))


if __name__ == "__main__":
    run()
