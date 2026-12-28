"""Export the review lists, including comparison objects and failed pixel tests."""
from collections import Counter, defaultdict
import json

import numpy as np
from slb.archive import rows, write, digest
from slb.orbits import path
from .contacts import selected
from .inputs import CACHE, DATA, RESULTS, RAW, WORK, OUT, CONTROLS, EXTRA, RUNS, HISTORY
from .inputs import hosts, supplement, sample, earlier
from .light import curve, CAD, mad
from .profile import profile
from .rescue import orbits


def record(stage, k):
    return json.loads((WORK/stage/f"{k}.json").read_text())


def centered(r):
    z, pr, wide, off, lim, bright = (float(v) if (v:=r.get("corrected_"+x)) not in ("",None) else -9
        for x in ("sum_z", "profile_z", "wide_z", "offset_px", "q95_px", "brightest_px"))
    return min(z, pr) > 4 and wide > 2 and 0 <= off <= lim and 0 <= bright < 1.7


def pulse(r):
    return ("shape_edge" in r and r["shape_edge"] > .55 and r["shape_fit_snr"] >= 5 and
            r["shape_advantage"] > 0 and r["shape_sap_ppm"] > .25*r["shape_fit_ppm"] and
            r["shape_trough"] > -.65 and .09 < r["shape_duration"] <= 2.6 and
            r["shape_duration"] < r["period"]*.10)


def priority(r):
    return (pulse(r) and r["shape_duration"] < r["period"]*.032 and
            r["score"] >= 7 and r["cycles"] >= 3)


def visits(k, c, P, d):
    t, p, s, _, q = curve(k)
    a, b = int(np.ceil((t.min()-c)/P)), int(np.floor((t.max()-c)/P))
    for j in range(a, b+1):
        x = c+j*P
        h = max(.4, 3*d)
        group = q[abs(t-x) < h]
        if not len(group) or np.ptp(group):
            continue
        z = profile(t, p, s, x, d, h)
        if z:
            yield dict(kic=k, cycle=j, epoch=c, period=P, bkjd=x,
                       days=d, quarter=int(group[0]), **z)


def recurrence(k, r):
    v = list(visits(k, r["shape_center"], r["period"], r["shape_duration"]))
    good = [x for x in v if x["z"] >= 3 and x["sap_z"] >= 2 and
            min(x["linear"], x["contrast"]) > .3*x["amp"]]
    result = dict(wide_visits=len(v), clear=len(good),
                  seasons=len({x["quarter"] % 4 for x in good}),
                  clear_quarters=" ".join(str(x["quarter"]) for x in good))
    if v:
        amp = np.array([x["amp"] for x in v])
        result.update(wide_median=np.median(amp), wide_mad=mad(amp),
                      wide_positive=int(sum(amp>0)))
    return result


def geometry(group, r):
    """Permissive check on existing draws. A coincidence alone is weak evidence."""
    d, v, c = r["days"], r["wide_ppm"], r["bkjd"]
    near = []
    for h in group:
        with np.load(path(h["solution"])) as x:
            p = x["period"]
            dt = (x["t0"]-c+p*.5) % p-p*.5
            amp = np.where(x["usable_wd"], x["amplitude_wd"], x["amplitude_point"])*1e6
            use = (x["usable"] & (amp > .5*v) & (amp < 2*v) &
                   (x["duration"] >= .5*d) & (x["duration"] < 2*d))
            if use.any():
                j = np.argmin(np.where(use, abs(dt), np.inf))
                near.append(dict(solution=h["solution"], delta_d=dt[j], units=abs(dt[j])/d,
                                 predicted_ppm=amp[j], predicted_days=x["duration"][j],
                                 pass_draws=int(np.sum(use & (abs(dt)<=d))),
                                 closest_period=p[j]))
    return min(near, key=lambda r: r["units"]) if near else {}


def main():
    primary, history, gaia = hosts(), supplement(), orbits()
    matched = {int(r["number"]) for r in rows(RESULTS/"coverage.csv") if r["mission"]=="Kepler"}
    eb = {int(x.split(",")[0]):float(x.split(",")[1])
          for x in (DATA/"external/eb.csv").read_text().splitlines() if x[:1].isdigit()}
    koi = defaultdict(set)
    for r in sample()+earlier():
        koi[int(r["kepid"])].add(r["kepoi_name"])
    phot = list(selected())
    counts = Counter(r["kic"] for r in phot)
    px = {(int(r["kic"]), float(r["bkjd"])):r for r in rows(OUT/"pixels.csv")}
    assert len(px)==len(phot)
    def source(k):
        return "primary" if k in primary else "history" if k in history else (
            "comparison" if k in EXTRA else "orbit")
    def meta(k):
        return dict(kic=k, sample=source(k), fp_kois=" ".join(sorted(koi[k])),
                    previous=k in matched, long_orbit=k in gaia, eb_period=eb.get(k))
    images = []
    for r in phot:
        k = r["kic"]
        x = px[k, r["bkjd"]]
        images.append(dict(meta(k), **r, channel=x["channel"], pixel_ok=centered(x),
                           **geometry(gaia.get(k, []), r)))
    write(OUT/"isolated.csv", images)
    ok = Counter(r["kic"] for r in images if r["pixel_ok"])
    ref = defaultdict(list)
    for r in rows(RESULTS/"pilot/windows.csv"):
        if r["sign"] == "1":
            ref[int(r["number"])].append((float(r["expected_bkjd"]),r["eligible"],r["matched"]))
    survey, folds, controls = [], [], []
    timing_sample = primary | history | EXTRA
    for k in sorted(timing_sample | set(gaia)):
        w = record("windows", k)
        z = record("models", k)
        free = record("blind", k)["folds"] if k in timing_sample else []
        bank = [r for r in w["folds"] if r["search"]=="all"]
        chosen = [r for r in z["folds"] if pulse(r)]
        other = [r for r in free if priority(r)]
        survey.append(dict(meta(k), quarters=w["quarters"], samples=w["samples"],
            clocks=len(bank), inverted=sum(r["name"].startswith("INV") for r in bank),
            scorable=sum("z" in r for r in bank), finalists=len(chosen), free_peaks=len(free),
            free_finalists=len(other), peaks=len(w["singles"]), fits=len(z["peaks"]),
            isolated=counts[k], pixel_ok=ok[k]))
        for r in chosen + other:
            folds.append(dict(meta(k), **r, **recurrence(k, r)))
        if k in CONTROLS:
            for c,eligible,old in sorted(ref[k]):
                if not w["singles"]:
                    continue
                a = min(w["singles"], key=lambda r: abs(r["t"]-c))
                at = abs(a["t"]-c) <= max(.10, .5*a["w"]*CAD)
                controls.append(dict(kic=k, expected=c, old_eligible=eligible, old_matched=old,
                   found=at, closest=a["t"],
                   offset_h=24*(a["t"]-c), width_h=24*CAD*a["w"], score=a["score"],
                   isolated=any(abs(r["bkjd"]-c)<.5*r["days"] for r in images if r["kic"]==k)))
    folds.sort(key=lambda r:-r["shape_advantage"])
    write(OUT/"survey.csv", survey)
    write(OUT/"periodic.csv", folds)
    write(OUT/"controls.csv", controls)
    files = ([RAW/f"{table}.csv" for table in ("cumulative", *HISTORY, *RUNS)] +
             [RAW/"invinput.tar.gz", RAW/"invout.txt", DATA/"external/eb.csv",
              DATA/"kepler/lightcurves/checksums.md5", RAW/"kepler-self-lensing-gaia-dr4_note.pdf"])
    write(OUT/"inputs.csv", [dict(file=str(f.relative_to(DATA)), sha256=digest(f)) for f in files])
    assert all(any(x["kic"]==k and x["found"] for x in controls) for k in CONTROLS)


if __name__ == "__main__":
    main()
