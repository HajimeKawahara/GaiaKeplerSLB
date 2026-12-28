"""Look for rapid motion through the K2 stamps, including off-aperture pixels."""
from concurrent.futures import ProcessPoolExecutor
from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from slb.archive import rows, write
from slb.inventory import contents, paths
from slb.pixels import mad, product, read
from .search import OUT


def maxima(a, center):
    """Measure the brightest standardized residual per cadence within seven hours."""
    h = (a.time-center)*24
    use = np.isfinite(a.pos).all(axis=1)
    outside = use & (abs(h) > 8)
    if outside.sum() < 36:
        return
    for i in np.flatnonzero(use & (abs(h) <= 7)):
        xy, dt = a.pos-a.pos[i], a.time-a.time[i]
        d = np.sum((xy/.04)**2, axis=1)+(dt/5)**2
        near = np.argsort(np.where(outside, d, np.inf))[:36]
        design = np.column_stack([np.ones(len(near)), xy[near], dt[near]])
        baseline = a.matrix[near]
        diff = a.matrix[i]-np.linalg.lstsq(design, baseline, rcond=None)[0][0]
        score = diff/np.maximum(mad(baseline), a.errors[i])
        j = score.argmax()
        yield dict(cadence=a.cadence[i], hours=h[i], x=a.xy[j, 0], y=a.xy[j, 1],
                   point_x=a.pos[i, 0], point_y=a.pos[i, 1], z=score[j], ppm=diff[j])


def residuals(r):
    """Separate an apparent flash lasting only a few exposures from motion across the stamp."""
    k, q = int(r["number"]), int(r["section"])
    c, w = float(r["bkjd"]), float(r["days"])
    info = contents(k)[0][q][0]
    a = read(info)
    with fits.open(product(info)) as hd:
        mat = WCS(hd[2].header, naxis=2).pixel_scale_matrix*3600
    h = (a.time-c)*24
    valid = np.isfinite(a.pos).all(axis=1)
    off = valid & (abs(h) > .6*24*w+1)
    assert off.sum() >= 36
    for i in np.flatnonzero(valid & (abs(h) <= 4)):
        xy, dt = a.pos-a.pos[i], a.time-a.time[i]
        distance = np.sum((xy/.02)**2, axis=1)+(dt/3)**2
        near = np.argsort(np.where(off, distance, np.inf))[:36]
        X = np.column_stack([np.ones(len(near)), 100*xy[near], dt[near]])
        Y = a.matrix[near]
        weight = 1/(.2+distance[near])
        for _ in range(3):
            z = np.sqrt(weight[:, None])
            fit = np.linalg.lstsq(z*X, z*Y, rcond=None)[0]
            residual = Y-X@fit
            sd = np.maximum(np.median(a.errors[near], axis=0), mad(residual))
            weight /= np.maximum(1., np.max(abs(residual/sd), axis=1)/6)
        excess = a.matrix[i]-fit[0]
        score = excess/np.maximum(sd, a.errors[i])
        bright = np.where(score >= 3, excess, 0)
        out = dict(event=r["event"], cadence=a.cadence[i], hours=h[i], inside=abs(h[i]) <= 12*w,
                   ppm=excess[a.body].sum(), wide=excess.sum(), peak=score.max(), pixels=(bright > 0).sum())
        if bright.sum() > 0:
            xy = bright@a.xy/bright.sum()-a.ax-a.pos[i]
            east, north = mat@xy
            out.update(dx=xy[0], dy=xy[1], offset=np.linalg.norm(xy), east=east, north=north)
        yield out


def short_events(targets):
    """Extend the short image test to strong K2 pulses shared by all reductions."""
    scores = {}
    for r in rows(OUT/"alternate.csv"):
        if r["method"] != "k2sff" or r["extension"] == "BESTAPER":
            scores.setdefault(r["test"], {})[r["method"]] = float(r["z"] or "-inf")
    for r in targets:
        key = r["event"]
        z = list(scores[key].values())
        short = float(r["days"]) < .2
        if (short and r["pixel_ok"] == "True" and "/" not in key or
                len(z) == 4 and min(z) >= 3 and (short or max(z) >= 25)):
            yield r


def context(r):
    from astropy.timeseries import LombScargle
    from .search import cached
    k, q = int(r["number"]), int(r["section"])
    c, w = float(r["bkjd"]), float(r["days"])
    t, y, _, _, sections = cached(k)
    outside = (sections == q) & (abs(t-c) > w)
    ls = LombScargle(t[outside], y[outside])
    f, power = ls.autopower(minimum_frequency=.05, maximum_frequency=8, samples_per_peak=8)
    return dict(event=r["event"], number=k, section=q, days=w, samples=outside.sum(),
                period=1/f[power.argmax()], power=power.max(),
                native_inside=(abs(t-c) < .5*w).sum(), motion_inside=(abs(cached(k, "motion")[0]-c) < .5*w).sum())


def track(data, target):
    """Fit a common straight track across the target using both flanks."""
    bright = [r for r in data if r["z"] >= 8]
    info = dict(cadences=len(data), bright=len(bright), track=False)
    if len(bright) < 7:
        return info
    t = np.array([r["hours"] for r in bright])
    xy = np.array([[r["x"]-r["point_x"], r["y"]-r["point_y"]] for r in bright])
    i, j = np.where((t[:, None] < -1) & (t[None, :] > 1))
    if not len(i):
        return info
    speed = (xy[j]-xy[i])/(t[j]-t[i])[:, None]
    pred = xy[i, None, :] + speed[:, None, :]*(t-t[i, None])[:, :, None]
    dist = np.linalg.norm(pred-xy, axis=2)
    mask = dist[np.argmax((dist < 1.).sum(axis=1))] < 1.
    for _ in range(2):
        if mask.sum() < 7 or min((t[mask] < -1).sum(), (t[mask] > 1).sum()) < 3:
            return info
        origin, rate = np.linalg.lstsq(np.c_[np.ones(mask.sum()), t[mask]], xy[mask], rcond=None)[0]
        residual = np.linalg.norm(xy-origin-t[:, None]*rate, axis=1)
        mask = residual < 1.
    if mask.sum() < 7 or min((t[mask] < -1).sum(), (t[mask] > 1).sum()) < 3:
        return info
    v = np.linalg.norm(rate)
    length = v*np.ptp(t[mask])
    offset = np.linalg.norm(origin-target)
    info.update(track=length >= 3 and offset <= 2, aligned=mask.sum(), span_px=length,
                x0=origin[0], y0=origin[1], vx=rate[0], vy=rate[1], offset_px=offset,
                rms_px=np.mean(residual[mask]**2)**.5)
    return info


def check(r):
    k, q = int(r["number"]), int(r["section"])
    a = read(contents(k)[0][q][0])
    assert a.sha256 == r["sha256"]
    summary, points = [], []
    for shift in (0, -2.5, 2.5):
        dates = list(maxima(a, float(r["bkjd"])+shift))
        info = dict(event=r["event"], number=k, section=q, shift=shift,
                    target_x=a.ax[0], target_y=a.ax[1], **track(dates, a.ax))
        summary.append(info)
        if info["track"] or (not shift and k == 246420312):
            points.extend(dict(event=r["event"], shift=shift, **d) for d in dates)
    return summary, points


if __name__ == "__main__":
    paths()
    targets = [r for name in ("pixels", "repeat_images") for r in rows(OUT/(name+".csv"))
               if int(r["number"]) >= 100000000]
    with ProcessPoolExecutor(5) as pool:
        tests, points = zip(*pool.map(check, targets))
    results = [t for group in tests for t in group]
    write(OUT/"tracks.csv", results)
    write(OUT/"track_points.csv", [v for group in points for v in group])
    focused = [r for r in targets if r["pixel_ok"] == "True" and "/" not in r["event"]]
    short = list(short_events(targets))
    write(OUT/"k2_context.csv", [context(r) for r in focused])
    write(OUT/"short_tracks.csv", [row for r in short for row in residuals(r)])
    print(len(results), "windows", [(r["event"], r["shift"]) for r in results if r["track"]])
