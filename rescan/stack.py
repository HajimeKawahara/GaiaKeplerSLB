"""Combine difference-image measurements across every covered visit of a positive fold."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import sys

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from slb import pixels
from slb.archive import write
from slb.inventory import contents, paths
from .images import stamp
from .review import load
from .search import OUT


def jobs():
    for prefix in ("", "invpc_", "k2fp_"):
        periods = load(prefix+"periods" if prefix else "periodic")
        clocks = {r["clock"]: r for r in periods if not prefix or r["selected"] == "True" and r["sign"] == "1"}
        sections = defaultdict(lambda: defaultdict(list))
        for r in load(prefix+"cycles"):
            if (a := clocks.get(r["clock"])):
                k = int(a["number"])
                sections[k][int(r["section"])].append(dict(r, period=float(a["period"]), days=float(a["shape_duration"])))
        if prefix:
            info = {(int(r["number"]), int(r["section"])): dict(r, number=int(r["number"]), section=int(r["section"]),
                    mission="Kepler" if prefix=="invpc_" else "K2") for r in load(prefix+"files")}
        for k, group in sections.items():
            files = {q: info[k, q] for q in group} if prefix else {q: a[0] for q, a in contents(k)[0].items() if q in group}
            yield k, files, dict(group)


def combine(clock, group):
    measured = [r for r in group if r["status"] == "measured"]
    row = dict(number=group[0]["number"], clock=clock, covered=len(group), measured=len(measured),
               sections=len({r["section"] for r in measured}), clear=sum(r["clear"] for r in measured))
    if not measured:
        return row
    for key in ("sum", "profile", "wide"):
        y = np.array([r[key+"_ppm"] for r in measured])
        s = np.array([r[key+"_err"] for r in measured])
        w = s**-2
        mean = w@y/w.sum()
        scale = max(1., np.linalg.norm((y-mean)/s)/np.sqrt(max(1, len(y)-1)))
        row.update({key+"_ppm": mean, key+"_err": scale/np.sqrt(w.sum()), key+"_z": mean*np.sqrt(w.sum())/scale})
        if key == "sum":
            keep = np.arange(len(y)) != np.argmax(y/s)
            if keep.any():
                row["omit_z"] = w[keep]@y[keep]/np.sqrt(w[keep].sum())/scale
            row["positive"] = (y > 0).sum()
            if mean > 0:
                # Adding the empirical aperture profile leaves the centered moments unchanged.
                flux, east, north = sum(r.pop("moments")*wi for r, wi in zip(measured, w))/w.sum()
                radii = np.hypot(east[1:], north[1:])/np.maximum(abs(flux[1:]+mean), 1.e-8)
                row.update(east=east[0]/mean, north=north[0]/mean,
                           arcsec=np.hypot(east[0], north[0])/mean, q95=np.quantile(radii, .95))
    return row


def process(job):
    k, files, sections = job
    by_clock = defaultdict(list)
    rng = np.random.default_rng(k)
    for q, visits in sections.items():
        f = files[q]
        a = stamp(f)
        with fits.open(pixels.product(f)) as hd:
            mat = WCS(hd[2].header, naxis=2).pixel_scale_matrix*3600
        assert 3.8 < np.sqrt(abs(np.linalg.det(mat))) < 4.2
        offsets = (a.xy-(a.response*a.body)@a.xy)@mat.T
        operator = np.c_[a.body, offsets*a.body[:, None]]
        for v in visits:
            z, data = pixels.check(a, float(v["bkjd"]), v["days"], motion=True, period=v["period"])
            r = dict(number=k, clock=v["clock"], cycle=v["cycle"], section=q, bkjd=v["bkjd"], days=v["days"],
                     clear=v["clear"]=="True", product=a.file, sha256=a.sha256, status=z["status"])
            if data:
                r.update({key: val for key, val in z.items() if key.startswith(("sum_", "profile_", "wide_"))})
                image, _, control, _ = data
                trials = control@operator
                r["moments"] = np.vstack([image@operator, trials[rng.integers(len(trials), size=1024)]]).T
            by_clock[v["clock"]].append(r)
    summary = [combine(clock, group) for clock, group in by_clock.items()]
    rows = [r for group in by_clock.values() for r in group]
    for r in rows:
        r.pop("moments", None)
    return summary, rows


def selected(r):
    """Exploratory consistency check after combining visits."""
    return (int(r["measured"]) >= 2 and min(float(r[k]) for k in ("profile_z", "sum_z")) > 4
            and float(r["wide_z"]) > 2 and float(r["omit_z"]) >= 3 and float(r["arcsec"]) <= float(r["q95"]))


def follow():
    from . import aliases, epoch, margin
    clocks = {r["clock"] for r in load("stack") if selected(r)}
    clocks -= {r["clock"] for r in epoch.repeats()}
    stars = epoch.roster()
    sample = [dict(r, source_id=stars[int(r["number"])]["source_id"]) for r in load("periodic") if r["clock"] in clocks]
    times = defaultdict(list)
    for r in load("stack_visits"):
        if r["status"] == "measured":
            times[r["clock"]].append(float(r["bkjd"]))
    write(OUT/"stack_aliases.csv", [aliases.test(r) for r in sample])
    margin.orbit(sample, "stack", times)


if __name__ == "__main__":
    if "--orbit" in sys.argv:
        follow()
        sys.exit()
    paths()
    summary, records = [], []
    with ProcessPoolExecutor(3) as pool:
        for i, (a, b) in enumerate(pool.map(process, jobs()), 1):
            summary.extend(a)
            records.extend(b)
            if i%25 == 0:
                print(i, "targets", len(records), "visits", flush=True)
    write(OUT/"stack.csv", summary)
    write(OUT/"stack_visits.csv", records)
    print(len(summary), len(records))
