"""Compare each rise to events of the same duration elsewhere in the same light curve."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.signal import find_peaks
from scipy.special import ndtri

from koifp.light import mad
from koifp.profile import profile
from slb.archive import rows, write
from .search import CAD, OUT, cached, record


def coincidences(events, repeats):
    """Count other targets at the same spacecraft time, across the whole field."""
    stars, sections = defaultdict(list), defaultdict(list)
    for r in events + repeats:
        stars[int(r["number"])].append(r)
    for k, group in stars.items():
        t, _, _, n, q = cached(k)
        for r in group:
            c = float(r["bkjd"])
            j = np.argmin(abs(t-c))
            sec = int(r["section"])
            assert q[j] == sec
            cadence = n[j] + (c-t[j])/CAD
            sections[k < 100000000, sec].append((r, cadence))
    for group in sections.values():
        for r, c in group:
            near = [s for s, t in group if s["number"] != r["number"] and "sign" in s and abs(t-c) <= 2.]
            out = dict(event=r["event"], number=r["number"], section=r["section"], channel=r["channel"],
                       cadence=c)
            for sign, key in [("1", "up"), ("-1", "down")]:
                peers = [s for s in near if s["sign"] == sign]
                out[key] = len({s["number"] for s in peers})
                out[key+"_channels"] = len({s["channel"] for s in peers})
                out[key+"_same"] = len({s["number"] for s in peers if s["channel"] == r["channel"]})
            yield out


def contrast(t, p, q, c, w):
    """Mean excess over each neighboring window, avoiding gaps and section boundaries."""
    edges = np.searchsorted(t, c[:, None] + w*np.arange(-1.5, 2, 1))
    n = np.diff(edges, axis=1)
    flux = np.diff(np.r_[0, np.cumsum(p)][edges], axis=1) / n.clip(min=1)
    valid = (n.min(axis=1) >= .55*w/CAD) & (n[:, 1] >= .6*w/CAD)
    valid &= q[edges[:, 0].clip(max=len(q)-1)] == q[edges[:, -1]-1]
    return valid, flux[:, 1, None] - flux[:, [0, 2]]


def compare(r):
    k, c, w = int(r["number"]), float(r["bkjd"]), float(r["days"])
    t, p, s, n, q = cached(k, r["mode"])
    ok, d = contrast(t, p, q, np.r_[t, c], w)
    peaks = [x for x in record(k)["peaks"] if x["mode"] == r["mode"]]
    out = dict(event=r["event"], number=k, mode=r["mode"], bkjd=c, days=w, valid=bool(ok[-1]),
               positive=sum(x["sign"] == 1 and bool(x.get("strong")) for x in peaks),
               negative=sum(x["sign"] == -1 and bool(x.get("strong")) for x in peaks))
    other = ok[:-1] & (abs(t-c) > 2*w)
    if ok[-1] and other.sum() > 20:
        height = d[-1].min()
        reference = d[:-1].mean(axis=1)[other]
        out.update(centers=int(other.sum()), weak_ppm=height, middle_ppm=d[-1].mean(),
                   scatter_ppm=mad(reference), robust_z=d[-1].mean()/max(1., mad(reference)))
        if height > 0:
            for sign, name in [(1, "rises"), (-1, "dips")]:
                v = (sign*d[:-1]).min(axis=1)
                indices = find_peaks(np.where(other, v, -np.inf), height=height,
                                     distance=max(1, round(w/CAD)))[0]
                out[name] = len(indices)
    return out


def season(row):
    """Where do the strongest off-time contrasts fall as Kepler rolls between quarters?"""
    from slb.inventory import contents
    k, c, w = int(row["number"]), float(row["bkjd"]), float(row["days"])
    if "mission" in row:
        channels = {q: int(r[0]["channel"]) for q, r in contents(k)[0].items()}
        mode = "native"
    else:
        from joint.measurements import series
        channels = {q: int(r[0]["channel"]) for q, r in series(k).items()}
        mode = "invpc/native"
    t, p, s, _, q = cached(k, mode)
    ok, diff = contrast(t, p, q, np.r_[t, c], w)
    _, raw = contrast(t, s, q, np.r_[t, c], w)
    use = ok[:-1] & (abs(t-c) > 2*w)
    ch = channels[int(row["section"])]
    same = np.isin(q, [j for j, detector in channels.items() if detector == ch])
    out = dict(event=row["event"], number=k, sign=row["sign"], channel=ch,
               centers=use.sum(), same_centers=(use & same).sum())
    for prefix, changes in (("", diff), ("sap_", raw)):
        if ok[-1]:
            out[prefix+"event_ppm"] = (int(row["sign"])*changes[-1]).min()
            out[prefix+"mean_ppm"] = int(row["sign"])*changes[-1].mean()
        for sign, suffix in ((1, "up"), (-1, "down")):
            label = prefix+suffix
            excess = (sign*changes[:-1]).min(axis=1)
            peaks = find_peaks(np.where(use, excess, -np.inf), height=0,
                               distance=max(1, round(w/CAD)))[0]
            top = peaks[np.argsort(-excess[peaks])[:20]]
            out[label] = len(top)
            out[label+"_same"] = int(same[top].sum())
            out[label+"_quarters"] = " ".join(map(str, np.unique(q[top[same[top]]])))
            if len(top):
                out[label+"_bkjd"] = t[top[0]]
                out[label+"_ppm"] = excess[top[0]]
    return out


def seasons():
    from slb.inventory import paths
    paths()
    windows = [r for r in rows(OUT/"events.csv") if r["mission"] == "Kepler"]
    windows.extend(rows(OUT/"invpc_events.csv"))
    with ProcessPoolExecutor(6) as pool:
        write(OUT/"seasons.csv", list(pool.map(season, windows, chunksize=4)))
    write(OUT/"invpc_channel.csv", list(channel_images()))


def channel_images():
    """Compare the three strongest rises per visit to channel 50 on KIC 10547494."""
    from astropy.io import fits
    from joint.measurements import series
    from slb.pixels import check, product, read
    k = 10547494
    r = next(v for v in rows(OUT/"invpc_pixels.csv") if v["event"] == "10547494-10-n+2")
    w = float(r["days"])
    t, p, _, _, q = cached(k, "invpc/native")
    ok, d = contrast(t, p, q, t, w)
    h = d.min(axis=1)
    for section, (f, _) in sorted(series(k).items()):
        if int(f["channel"]) != int(r["channel"]):
            continue
        stamp = read(f)
        header = fits.getheader(product(f), 2)
        xy = stamp.xy+[header["CRVAL1P"], header["CRVAL2P"]]
        peaks = find_peaks(np.where(ok & (q == section), h, -np.inf), distance=round(w/CAD))[0]
        for rank, j in enumerate(peaks[np.argsort(-h[peaks])[:3]], 1):
            result, detail = check(stamp, t[j], w, True, trials=401)
            out = dict(event=r["event"], section=section, rank=rank, bkjd=t[j], days=w, ppm=h[j],
                       product=stamp.file, sha256=stamp.sha256, status=result["status"])
            if detail:
                y, err, _, _ = detail
                profile, z = stamp.response/err, y/err
                i = z.argmax()
                keep = np.arange(z.size) != i
                out.update(column=xy[i, 0], row=xy[i, 1], fraction=stamp.response[i], peak_z=z[i],
                           profile_z=z@profile/np.linalg.norm(profile),
                           other_z=z[keep]@profile[keep]/np.linalg.norm(profile[keep]))
            yield out


def repeat(r, h, grid):
    """Propagate the local AL period error at a fixed pulse epoch to nearby cycles."""
    k = int(r["number"])
    t, p, s, n, q = cached(k, r["mode"])
    c, w, a = (float(r[x]) for x in ("bkjd", "days", "wide_ppm"))
    P, err = float(h["locked_P"]), float(h["locked_P_err"])
    periods = P + err*ndtri((np.arange(161)+.5)/161)
    if periods.min() <= 4*w:
        return
    counts = [dict(event=r["event"], trial=i, period=p, in_span=0, measured=0, missing=0,
                   similar=0, cycles=[]) for i, p in enumerate(periods)]
    for j in range(int(np.ceil((t[0]-c)/periods.min())), int(np.floor((t[-1]-c)/periods.min()))+1):
        if not j:
            continue
        centers = c + j*periods
        covered = np.flatnonzero((centers >= t[0]) & (centers <= t[-1]))
        if not len(covered):
            continue
        fits = []
        half = max(.4, 3*w)
        for idx in covered:
            x, trial = centers[idx], counts[idx]
            trial["in_span"] += 1
            i, u = np.searchsorted(t, [x-half, x+half])
            if i < u and q[i] == q[u-1] and (v := profile(t, p, s, x, w, half)):
                v["missing"] = int(v["z"] < 2 and .8*a > 5*v["err"])
                v["similar"] = int(v["z"] >= 3 and v["sap_z"] >= 2 and .6*a <= v["amp"] <= 1.5*a
                                   and v["contrast"] > .3*v["amp"])
                trial["measured"] += 1
                trial["missing"] += v["missing"]
                trial["similar"] += v["similar"]
                if v["similar"]:
                    trial["cycles"].append(str(j))
                fits.append(v)
        out = dict(event=r["event"], number=k, cycle=j, period=P, error=err, predicted=c+j*P,
                   trials=len(periods), in_span=len(covered), measured=len(fits))
        if fits:
            out.update(median_ppm=np.median([v["amp"] for v in fits]),
                       maximum_ppm=max(v["amp"] for v in fits),
                       missing=sum(v["missing"] for v in fits), similar=sum(v["similar"] for v in fits))
        yield out
    if any(v["in_span"] for v in counts):
        grid.extend(dict(v, cycles=" ".join(v["cycles"])) for v in counts)


if __name__ == "__main__":
    signed = list(rows(OUT/"events.csv"))
    events = {r["event"]: r for r in signed if r["sign"] == "1"}
    modes = {r["clock"]: r["mode"] for r in rows(OUT/"periodic.csv")}
    windows = [dict(r, mode=modes[r["event"].split("/")[0]]) for r in rows(OUT/"repeat_images.csv")]
    write(OUT/"coincidence.csv", list(coincidences(signed, windows)))
    with ProcessPoolExecutor(4) as pool:
        bg = list(pool.map(compare, [*events.values(), *windows], chunksize=4))
    write(OUT/"background.csv", bg)
    grid = []
    data = [a for h in rows(OUT/"epoch.csv") if h["floor"] == "0.0" and h["locked_P_err"]
            and h["locked_bound"] == "False" and float(h["delta"]) < 20
            for a in repeat(events[h["event"]], h, grid)]
    write(OUT/"recurrence.csv", data)
    write(OUT/"recurrence_periods.csv", grid)
    print(len(bg), "contrasts", len(data), "additional cycle tests")
    seasons()
