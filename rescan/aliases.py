"""Check shorter periods and adjacent dips without using the selected pulse samples."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from astropy.timeseries import LombScargle

from slb.archive import DATA, rows, write
from slb.catalog import CAT
from . import search
from .background import contrast
from .search import CAD, OUT, cached
from .series import targets


def test(r):
    k = int(r["number"])
    t, p, _, _, q = cached(k, r["mode"])
    c, w, P = [float(r[key]) for key in ("shape_center", "shape_duration", "period")]
    phase = (t-c+P/2) % P-P/2
    use = abs(phase) > w
    z = dict(number=k, clock=r["clock"], period=P, duration=w, outside=use.sum())
    if use.sum() >= 300:
        ls = LombScargle(t[use], p[use])
        f, power = ls.autopower(minimum_frequency=max(.01, 2/np.ptp(t)), maximum_frequency=2.)
        i = power.argmax()
        z.update(variability_period=1/f[i], power=power[i], ratio=P*f[i])
    # Inspect the same width at intermediate cycles of P/j, excluding original pulses.
    tests = []
    for j in range(2, 13):
        if P/j < 3*w:
            break
        turns = np.arange(np.ceil((t.min()-c)*j/P), np.floor((t.max()-c)*j/P)+1)
        times = c+turns[turns % j != 0]*P/j
        ok, diff = contrast(t, p, q, times, w)
        if ok.sum() >= 3:
            weak = diff[ok].min(axis=1)
            tests.append((np.median(weak), j, len(weak), (weak > 0).sum()))
    if tests:
        h, j, n, good = max(tests)
        z.update(divisor=j, intermediate=n, above_both=good, weaker_flank_ppm=h)
    # A local maximum bracketed by deep dips can imitate a short positive pulse.
    mask = (abs(phase) < 3*w) & (abs(phase) > .65*w)
    if mask.sum() > 10:
        z.update(center_ppm=np.median(p[abs(phase) < .45*w]), side_p05_ppm=np.percentile(p[mask], 5),
                 side_median_ppm=np.median(p[mask]))
    return z


def transit_windows():
    """Use the original KOI and K2 ephemerides, independently of disposition."""
    hosts = defaultdict(list)
    for r in rows(DATA/"external/koi.csv"):
        if all(r[k] for k in ("koi_period", "koi_time0bk", "koi_duration")):
            hosts[r["kepid"]].append((r["kepoi_name"], float(r["koi_period"]), float(r["koi_time0bk"]),
                                      float(r["koi_duration"])/24))
    for r in rows(DATA/"external/k2pc.csv"):
        if r["pl_tranmid"] and r["pl_trandur"]:
            hosts[r["epic_hostname"].removeprefix("EPIC ")].append(
                (r["epic_candname"], float(r["pl_orbper"] or 0), float(r["pl_tranmid"])-2454833,
                 float(r["pl_trandur"])/24))
    return hosts


def masked(r, data, catalog, visits):
    t, p, s, _, q = data
    key = r.get("clock") or r["event"]
    w = float(r.get("shape_duration") or r["days"])
    half = min(.42*float(r.get("period") or 1.e6), max(.7, 3.5*w))
    for v in visits:
        c, section = float(v["bkjd"]), int(v["section"])
        i, j = np.searchsorted(t, [c-half, c+half])
        x = t[i:j]-c
        y = np.c_[p[i:j], s[i:j]]
        inside = abs(x) <= .45*w
        off = abs(x) >= .65*w
        ok = q[i:j] == section
        remove = np.zeros(len(x), bool)
        for _, period, epoch, duration in catalog:
            d = t[i:j]-epoch
            if period:
                d -= np.round(d/period)*period
            remove |= abs(d) < .6*duration+.5*CAD
        out = dict(event=key, number=r["number"], cycle=v.get("cycle"), section=section, bkjd=c, days=w,
                   names=" ".join(a[0] for a in catalog), removed=(ok & remove).sum(),
                   central_removed=(ok & remove & inside).sum())
        for label in ("original", "masked"):
            a, b = ok & inside, ok & off
            if a.sum() >= 3 and min(sum(x[b] < 0), sum(x[b] > 0)) >= 6:
                basis = np.c_[x**0, x, x*x]
                fit = np.linalg.lstsq(basis[b], y[b], rcond=None)[0]
                out[label], out[label+"_sap"] = (y[a]-basis[a]@fit).mean(axis=0)
            ok &= ~remove
        yield out


def eclipses(r, data):
    """Measure contrasts over an orbit and check repeated dips well away from the rise."""
    t, p, s, _, q = data
    c, w, P = (float(r[key]) for key in ("shape_center", "shape_duration", "period"))
    n = min(4096, 2*int(np.ceil(2*P/w)))
    phase = np.arange(n)/n
    cycles = np.arange(np.floor((t[0]-c)/P), np.floor((t[-1]-c)/P)+1)
    times = c+P*(cycles[:, None]+phase)
    ok, pd = contrast(t, p, q, times.ravel(), w)
    _, sap = contrast(t, s, q, times.ravel(), w)
    ok = ok.reshape(times.shape)
    count = ok.sum(axis=0)
    use = (np.minimum(phase, 1-phase)*P >= 2*w) & (count >= max(3, .7*count[0]))
    out = dict(clock=r["clock"], number=r["number"], mode=r["mode"], period=P,
               days=w, phases=n, tested=use.sum())
    if not use.any():
        return out
    flux = np.stack([pd, sap], axis=-1).reshape(*times.shape, 2, 2)
    points = np.ma.array(flux.mean(axis=2), mask=np.repeat(~ok[:, :, None], 2, axis=2))
    med = np.ma.median(points, axis=0).filled(np.nan)
    center = np.median(med[use], axis=0)
    spread = 1.4826*np.median(abs(med[use]-center), axis=0)
    low = np.where(use, med[:, 0], np.inf).argmin()
    out.update(background=center[0], scatter=spread[0], sap_background=center[1], sap_scatter=spread[1],
               low_phase=phase[low])
    for tag, j in (("rise", 0), ("half", n//2), ("low", low)):
        idx = ok[:, j]
        out[tag+"_n"] = count[j]
        if idx.any():
            out[tag+"_ppm"], out[tag+"_sap"] = med[j]
            out[tag+"_coherent"] = ((1 if j == 0 else -1)*flux[idx, j] > 0).all(axis=(1,2)).sum()
            for first, mask in (("even", cycles % 2 == 0), ("odd", cycles % 2 == 1)):
                if (idx & mask).any():
                    out[tag+"_"+first] = np.median(flux[idx & mask, j, :, 0].mean(axis=1))
    return out


if __name__ == "__main__":
    known = defaultdict(list)
    for r in rows(OUT.parent/"orbits.csv"):
        if r["status"] == "ok":
            known[int(r["number"])].append(float(r["period"]))
    with ProcessPoolExecutor(5) as pool:
        result = list(pool.map(test, targets()))
    for r in result:
        r["catalog_periods"] = " ".join(map(str, known[r["number"]]))
    write(OUT/"aliases.csv", result)
    print(len(result), "period tests")
    base = search.WORK
    binaries = defaultdict(list)
    for r in rows(CAT/"ephemerides.csv"):
        if r["name"] == "EB":
            binaries[r["number"]].append(r["period"])
    hosts = transit_windows()
    checks, masks = [], []
    for group in ("", "invpc", "k2fp"):
        search.WORK = base/group
        tag = group+"_" if group else ""
        windows = defaultdict(list)
        for v in rows(OUT/(tag+"cycles.csv")):
            windows[v["clock"]].append(v)
        for sheet in (tag+"events", tag+"periods" if group else "periodic"):
            for r in rows(OUT/(sheet+".csv")):
                if r["sign"] != "1" or not (r.get("event") or r.get("clock")):
                    continue
                k = r["number"]
                scan = r.get("clock") and int(r["clear"]) >= 3
                if k not in hosts and not scan:
                    continue
                data = cached(int(k), r["mode"])
                if k in hosts:
                    masks.extend(masked(r, data, hosts[k], windows[r["clock"]] if "clock" in r else [r]))
                if scan:
                    check = eclipses(r, data)
                    check["eb_periods"] = " ".join(binaries[k])
                    checks.append(check)
    write(OUT/"eclipses.csv", checks)
    write(OUT/"transit_masks.csv", masks)
    print(len(checks), "eclipse tests", len(masks), "transit masks")
