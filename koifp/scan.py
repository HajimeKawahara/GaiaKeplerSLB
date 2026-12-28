"""Search for isolated pulses and fold the signed contrasts on archive periods."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import time

import numpy as np
from scipy.signal import find_peaks

from slb.archive import DATA, save
from .inputs import WORK, EXTRA, clocks
from .light import CAD, curve, mad, paths, quarters

WIDTHS = (3, 5, 7, 11, 17, 25, 37, 53, 75, 99, 123)


def contrasts(t, p, s, n, q):
    """Center minus adjacent windows, with separate checks of the two edges."""
    edges = quarters(q)
    i = n - n[0] + 2 * max(WIDTHS)
    size = i[-1] + 2 * max(WIDTHS) + 2
    sums = np.zeros((3, size))
    sums[0, i + 1], sums[1, i + 1], sums[2, i + 1] = 1, p, s
    np.cumsum(sums, axis=1, out=sums)
    sigma = np.zeros_like(p)
    bounds = np.zeros_like(n)
    for sl in edges:
        sigma[sl] = max(1., mad(np.diff(p[sl])) / np.sqrt(2))
        bounds[sl] = np.minimum(n[sl] - n[sl.start], n[sl.stop-1] - n[sl])

    def mean(lo, hi):
        count, a, b = (u[hi] - u[lo] for u in sums)
        denom = np.maximum(1, count)
        return count, a / denom, b / denom

    for w in WIDTHS:
        h = w // 2
        lo, hi = i - h, i + h + 1
        nc, pc, sc = mean(lo, hi)
        nl, pl, slf = mean(lo - w, lo)
        nr, pr, sr = mean(hi, hi + w)
        ok = (bounds >= w + h) & (nc >= .68*w) & (np.minimum(nl, nr) >= .55*w)
        amp = pc - .5*(pl + pr)
        sap = sc - .5*(slf + sr)
        white = sigma * np.sqrt(1.5 / w)
        noise = white.copy()
        for sl in edges:
            u = amp[sl][ok[sl]]
            if len(u) > 20:
                noise[sl] = np.maximum(noise[sl], mad(u))
        z = np.where(ok, amp / noise, 0.)
        # A sharp rise AND a sharp fall can survive a large full-quarter scatter.
        b = max(2, round(w*.20))
        inner_l, a, _ = mean(lo, lo + b)
        outer_l, l, _ = mean(lo - b, lo)
        inner_r, d, _ = mean(hi - b, hi)
        outer_r, r, _ = mean(hi, hi + b)
        # Subtract the local slope. A smooth maximum has little discontinuity.
        al, a2, _ = mean(lo+b, lo+2*b)
        bl, l2, _ = mean(lo-2*b, lo-b)
        ar, d2, _ = mean(hi-2*b, hi-b)
        br, r2, _ = mean(hi+b, hi+2*b)
        step_l = 1.5*(a-l) - .5*(a2-l2)
        step_r = 1.5*(d-r) - .5*(d2-r2)
        flank = np.minimum(step_l, step_r) / (sigma * np.sqrt(5/b))
        edge_ok = np.minimum.reduce([inner_l, inner_r, outer_l, outer_r, al, bl, ar, br]) >= .55*b
        sharp = np.where(ok & edge_ok & (w >= 7), np.minimum(amp/white, 4*flank), 0.)
        yield w, ok, amp, sap, z, sharp, noise


def singles(t, w, amp, sap, z, sharp, noise):
    score = np.maximum(z, np.minimum(sharp / 2., 2.5*z))
    j = find_peaks(score, height=4., distance=max(w//2, 1))[0]
    j = j[sap[j] > 0.]
    if len(j) > 50:
        j = j[np.argsort(-score[j])[:50]]
    for i in j:
        yield dict(i=int(i), t=t[i], w=w, a=amp[i], sap=sap[i], z=z[i],
                   edge=sharp[i], score=score[i], noise=noise[i])


def folded(t, period, epoch, scales):
    """Search every phase, with one sample closest to the phase per cycle."""
    bins = round(period/CAD)
    # Fix the phase grid without reference to measured flux.
    u = (t - epoch) * bins / period
    phase = np.rint(u).astype(int) % bins
    use = np.ones(len(t), bool)
    dup = np.flatnonzero((phase[1:] == phase[:-1]) & (np.diff(t) < 1.5*CAD))
    err = abs(u - np.rint(u))
    use[dup + (err[dup + 1] > err[dup])] = False
    best = {}
    near = np.flatnonzero(np.minimum(np.arange(bins), bins-np.arange(bins))*period/bins <= 2.5)
    for w, ok, z in scales:
        if 3*w > bins:
            break
        good = ok & use
        x = phase[good]
        count = np.bincount(x, minlength=bins)
        if count.max() < 2:
            continue
        value = np.clip(z[good], -7., 7.)
        y = np.bincount(x, value, minlength=bins)
        score = y / np.sqrt(np.maximum(1, count))
        score[count < max(2, .4*count.max())] = -np.inf
        j = np.argmax(score)
        for label, pos in (("all", j), ("near", near[np.argmax(score[near])])):
            if np.isfinite(score[pos]) and (label not in best or best[label]["z"] < score[pos]):
                v = value[x == pos]
                best[label] = dict(t=epoch + ((pos+bins//2) % bins - bins//2) * period/bins,
                                   w=w, z=score[pos], count=len(v), positive=int((v > 0).sum()),
                                   loo=(v.sum()-v.max())/np.sqrt(len(v)-1))
    return best


def scan(k, trials):
    path = WORK / "windows" / f"{k}.json"
    if path.exists():
        return
    t, p, s, n, q = curve(k)
    events, keep, scales = [], [], []
    if len(t):
        for w, ok, amp, sap, z, sharp, noise in contrasts(t, p, s, n, q):
            events.extend(singles(t, w, amp, sap, z, sharp, noise))
            scales.append((w, ok, z))
        for r in sorted(events, key=lambda r: -r["score"]):
            if all(abs(r["t"] - a["t"]) > .55*max(r["w"], a["w"])*CAD for a in keep):
                keep.append(r)
            if len(keep) == 80:
                break
    folds = []
    for name, period, epoch, hours in trials:
        best = folded(t, period, epoch, scales) if len(t) else {}
        ref = dict(name=name, period=period, epoch=epoch, hours=hours)
        folds.append(dict(ref, search="all", **best.get("all", {})))
        if best.get("near") and best["near"] != best["all"] and not name.startswith("INV"):
            folds.append(dict(ref, search="near", **best["near"]))
    save(path, dict(kic=k, samples=len(t), quarters=len(np.unique(q)), singles=keep, folds=folds))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--available", action="store_true")
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("stars", nargs="*", type=int)
    args = parser.parse_args()
    group = clocks()
    keys = args.stars or sorted(group, key=lambda k: k not in EXTRA)
    todo = [k for k in keys if not (WORK/"windows"/f"{k}.json").exists()
            and (not args.available or (DATA/paths()[k]).exists())]
    paths()
    start = time.monotonic()
    print("Scanning", len(todo), flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for i, _ in enumerate(pool.map(scan, todo, [group[k] for k in todo]), 1):
            if i % 100 == 0 or i == len(todo):
                print(i, "elapsed", round(time.monotonic()-start), flush=True)


if __name__ == "__main__":
    main()
