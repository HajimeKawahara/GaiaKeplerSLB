"""Test new peak pairs near the Gaia periods and assess all selected repeat clocks."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations
import json
import sys

import numpy as np
from koifp.profile import local_noise, profile
from slb.archive import PILOT, rows, save, write
from slb.catalog import CAT
from slb.orbits import path
from slb.pulse import clean
from slb.screen import gzip_writer
from slb.timing import PHASES, jobs
from .folds import compact, evaluate
from .search import OUT, WORK, cached, record, roster


def proposed(peaks, h):
    """Use the closest integer cycle count. Retain up to three strong pairs per solution."""
    P, sigma = float(h["period"]), float(h["period_error"] or 0.)
    if P < 1:
        return []
    pairs = []
    for a, b in combinations(peaks, 2):
        dt = abs(a["center"]-b["center"])
        j = max(1, round(dt/P))
        d = .5*(a["duration"]+b["duration"])
        if (dt/j < 10*d or abs(dt-j*P) > 3*j*sigma+.5*d
                or not .5 < a["duration"]/b["duration"] < 2
                or not .5 < a["fit_ppm"]/b["fit_ppm"] < 2):
            continue
        strength = min(a["advantage"], b["advantage"])
        pairs.append(dict(method="pair", seed=h["solution"], t=min(a["center"], b["center"]),
                          period=dt/j, width=d, score=strength, gap=j))
    return sorted(pairs, key=lambda r: -r["score"])[:3]


def pairs(task):
    k, solutions, sign = task
    group, found = defaultdict(list), []
    for x in record(k)["peaks"]:
        if (x["sign"] == sign and x.get("advantage", 0) > 0 and x["fit_sn"] >= 5
                and .09 <= x["duration"] <= 2.65):
            group[x["mode"]].append(x)
    total = 0
    for mode, peaks in group.items():
        trials = [r for h in solutions if h["status"] == "ok" for r in proposed(peaks, h)]
        seen = set()
        if trials:
            data = compact(k, mode, sign)
            noise = local_noise(data[1], data[-1])
        for r in trials:
            key = (r["t"], r["period"], r["width"])
            if key in seen:
                continue
            seen.add(key)
            total += 1
            result = evaluate(data, r, noise)
            if result and result["selected"]:
                found.append(dict(number=k, mode=mode, **result))
    return total, found


def visits(data, c, P, d):
    t, p, s, _, q = data
    for j in range(int(np.ceil((t[0]-c)/P)), int(np.floor((t[-1]-c)/P))+1):
        a = c + j*P
        h = max(.4, 3*d)
        sl = slice(*np.searchsorted(t, [a-h, a+h]))
        if q[sl].size == 0 or np.ptp(q[sl]):
            continue
        r = profile(t, p, s, a, d, h)
        if r:
            clear = r["z"] >= 3 and r["sap_z"] >= 2 and min(r["linear"], r["contrast"]) > .3*r["amp"]
            yield dict(cycle=j, bkjd=a, section=q[sl.start], clear=bool(clear), **r)


def agreement(solutions, r, visits):
    P, c, d, v = (r[x] for x in ("period", "shape_center", "shape_duration", "shape_fit_ppm"))
    clear = [x for x in visits if x["clear"]]
    near = [h for h in solutions if h["status"] == "ok" and
            abs(P-float(h["period"])) <= 3*float(h["period_error"] or 0)+.5*d]
    if not near:
        return dict(consistent_period=False)
    results, shifts = [], set()
    for h in near:
        with np.load(path(h["solution"])) as x:
            p, t = x["period"], x["t0"]
            wd, pt = x["amplitude_wd"]*1e6, x["amplitude_point"]*1e6
            plausible = ((x["usable_wd"] & (.1*wd <= v) & (v <= 3*wd)) |
                         (x["usable_nsbh"] & (.1*pt <= v) & (v <= 3*pt)))
            plausible &= (.4*x["duration"] <= d) & (d <= 2.5*x["duration"])
            # For a linear ephemeris the two endpoints bound all intervening residuals.
            times = [clear[0]["bkjd"], clear[-1]["bkjd"]] if len(clear) >= 2 else [c]
            span = times[-1]-times[0]
            def residual(shift):
                delta = times[0]-t-p*shift/PHASES
                delta -= p*np.rint(delta/p)
                return np.maximum(abs(delta), abs(delta+span-p*round(span/P)))
            resid = residual(0)
            good = resid <= .5*d
            if len(clear) >= 2 and plausible.any():
                shifts.update(i for i in range(PHASES) if np.any(plausible & (residual(i) <= .5*d)))
            z = dict(consistent_period=True, solution=h["solution"], gaia_period=h["period"],
                     scale_draws=int(plausible.sum()), time_draws=int(good.sum()),
                     matching=int(np.sum(good & plausible)) if len(clear) >= 2 else 0,
                     timed_visits=len(clear) if len(clear) >= 2 else 0)
            if plausible.any():
                j = np.argmin(np.where(plausible, resid, np.inf))
                z.update(nearest_widths=resid[j]/d, draw=int(j), node=x["branch"][j])
            results.append(z)
    best = max(results, key=lambda z: (z["matching"], -z.get("nearest_widths", 1.e12), z["time_draws"]))
    return dict(best, shift_bins=" ".join(map(str, sorted(shifts))))


def export(keys, sol, sign, prefix):
    prior = defaultdict(list)
    for h in rows(CAT/"ephemerides.csv"):
        prior[int(h["number"])].append(h["name"])
    pair_data = json.loads((WORK/(prefix+"pairs.json")).read_text())
    groups = defaultdict(list)
    for r in pair_data["selected"]:
        groups[r["number"]].append(r)
    archive = defaultdict(list)
    for r in rows(OUT/"archive.csv"):
        if r["sign"] == str(sign) and r["selected"] == "True":
            for field in ("period", "shape_center", "shape_duration", "shape_fit_ppm", "shape_advantage"):
                r[field] = float(r[field])
            archive[int(r["number"])].append(r)
    results, cycles, census = [], [], []
    for k in keys:
        if not (WORK/"native"/f"{k}.npz").exists():
            continue
        folded = json.loads((WORK/(prefix+"folds")/f"{k}.json").read_text())
        chosen = groups[k]+[x for x in folded.pop("folds") if x["selected"]]+archive[k]
        census.append(dict(folded, pairs=pair_data["counts"][str(k)], archive_selected=len(archive[k]),
                           selected=len(chosen)))
        for j, r in enumerate(chosen, 1):
            key = f"{k}-{'P' if sign == 1 else 'D'}{j}"
            c, P, d = r["shape_center"], r["period"], r["shape_duration"]
            checks = list(visits(cached(k, r["mode"], sign), c, P, d))
            good = [x for x in checks if x["clear"]]
            evidence = agreement(sol[k], r, checks)
            misses = sum(r["shape_fit_ppm"] > 5*x["err"] and x["z"] < 2 for x in checks)
            results.append(dict({**r, "number": k}, sign=sign, clock=key, prior=" ".join(prior[k]),
                                checked=len(checks), clear=len(good), missing=misses, **evidence))
            cycles.extend(dict(clock=key, number=k, **x) for x in checks)
    write(OUT/(prefix+"folds.csv"), census)
    write(OUT/(prefix+"periodic.csv"), sorted(results, key=lambda x: -x["shape_advantage"]))
    if sign < 0:
        stream, writer = gzip_writer(OUT/"inverted_cycles.csv.gz", list(cycles[0]))
        with stream:
            writer.writerows(cycles)
    else:
        write(OUT/"cycles.csv", cycles)
    print(len(results), "selected clocks", len(cycles), "visits")


if __name__ == "__main__":
    sol = jobs()
    sign = -1 if "--inverted" in sys.argv else 1
    prefix = "inverted_" if sign < 0 else ""
    keys = sorted(set(roster()) | set(PILOT))
    if "--pairs" in sys.argv:
        counts, chosen = {}, []
        with ProcessPoolExecutor(5) as pool:
            tasks = ((k, sol[k], sign) for k in keys)
            for k, (total, selected) in zip(keys, pool.map(pairs, tasks, chunksize=16)):
                counts[k] = total
                chosen.extend(selected)
        save(WORK/(prefix+"pairs.json"), clean(dict(counts=counts, selected=chosen)))
        print(sum(counts.values()), "pair trials", len(chosen), "selected")
    else:
        export(keys, sol, sign, prefix)
