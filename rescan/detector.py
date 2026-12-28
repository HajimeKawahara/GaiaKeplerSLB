"""Channel checks and extra photometry for specific Kepler windows."""
from collections import defaultdict
import csv
import gzip
import sys
import numpy as np

from joint import centroid, channel, dips, masks
from joint.measurements import flux, series
from koifp.profile import profile
from slb.archive import DATA, RESULTS, write
from slb.inventory import contents, paths
from slb.pixels import read, check
from .lens import KIC, inputs, configure
from .review import indexed, load
from .search import OUT, WORK

REAR = [(14, 1324.10, 1.22), (15, 1399.57, 1.08), (15, 1394.71, .98)]


def windows():
    events = indexed("pixels")
    for key in ("2161250-8-n+1", "7811112-7-n+47", "5080346-3-n+1", "9703584-12-n+4",
                "4751561-9-n+1", "5015667-8-n+1", "5545740-9-n+1", "6021575-12-n+6",
                "7207127-11-n+18", "7460399-12-n+7", "11128172-10-n+38",
                "9881137-4-n+1", "8085011-15-n+3"):
        r = events[key]
        k = int(r["number"])
        inputs.PRI[k] = [(int(r["section"]), float(r["bkjd"]))]
        inputs.DUR[k] = float(r["days"])
        dips.CANDIDATES[k] = REAR if k == KIC else []
        yield k
    r = next(r for r in load("periodic") if r["clock"] == "11284400-P2")
    k = int(r["number"])
    inputs.PRI[k] = [(int(z["section"]), float(z["bkjd"])) for z in load("cycles") if z["clock"] == r["clock"]]
    inputs.DUR[k] = float(r["shape_duration"])
    dips.CANDIDATES[k] = []
    yield k


def channels(numbers):
    stars = defaultdict(list)
    with gzip.open(RESULTS/"products.csv.gz", "rt") as stream:
        for r in csv.DictReader(stream):
            if r["status"] == "usable" and int(r["number"]) < 100000000:
                stars[int(r["section"]), int(r["channel"])].append(int(r["number"]))
    for k in numbers:
        channel.WORK = inputs.WORK if k == KIC else WORK
        for s, item in sorted(contents(k)[0].items()):
            if k == KIC or s in dict(inputs.PRI[k]):
                yield from channel.run(k, s, stars[s, int(item[0]["channel"])])


def paired(d, allow=0):
    t, p, _ = flux(d, allow=allow)
    u, s, _ = flux(d, "sap", allow)
    t, ip, js = np.intersect1d(t, u, return_indices=True)
    return t, p[ip], s[js]


def flagged(k=11284400):
    for s, c in inputs.PRI[k]:
        info, d = series(k)[s]
        w = inputs.DUR[k]
        for allow in (0, 128):
            z = profile(*paired(d, allow), c, w, .4)
            st = read(info, allow)
            image = check(st, c, w, motion=True)[0]
            yield dict(number=k, quarter=s, bkjd=c, days=w, allow=allow, **z, **image)


def q9():
    """Compare both Q9 rises before and after masking the shared desaturation."""
    events = indexed("events")
    for k in (4751561, 5545740):
        r = events[f"{k}-9-n+1"]
        c, w = float(r["bkjd"]), float(r["days"])
        meta, d = series(k)[9]
        i = np.flatnonzero((d["flags"] & 32 != 0) & (abs(d["time"]-c) < w)).item()
        t, p, s = paired(d)
        for remove in (0, 6):
            keep = abs(t-d["time"][i]) > (remove+.5)*meta["cadence_days"]
            z = profile(t[keep], p[keep], s[keep], c, w, 3*w)
            yield dict(event=r["event"], number=k, bkjd=c, days=w, crowding=meta["crowding"],
                       cadence=d["cadence"][i], gap=d["time"][i], flags=d["flags"][i],
                       end_minus_gap=c+.5*w-d["time"][i], mask_each_side=remove, **z)


def spatial():
    # Use the same neighbor lists as the survey PRF checks.
    centroid.neighbors = lambda n: DATA/"targets"/inputs.STARS[n]["source_id"]/"neighbors.csv"
    masks.OUT = OUT
    s, c = inputs.PRI[KIC][0]
    w = inputs.DUR[KIC]
    inputs.PEAK[KIC] = peak = next(float(r["p50"]) for r in load("lens_posterior") if r["parameter"] == "net_ppm")
    spatial, trials = centroid.event(KIC, s, c, w, peak)
    write(OUT/"lens_pixels.csv", spatial)
    write(OUT/"lens_injections.csv", trials)
    write(OUT/"lens_aligned.csv", masks.compare(KIC, s, c) + masks.fitted((KIC, s, c)))
    write(OUT/"lens_dip_pixels.csv", [dips.pixel(KIC, *t) for t in REAR])
    dips.OUT = WORK
    write(WORK/"noise.csv", load("eclipse_noise"))
    write(OUT/"lens_dips.csv", [dips.local(KIC, *t, band, half, allow)
          for t in REAR for band in ("pdc", "sap") for half in (2., 3., 4.) for allow in (0, 128 | 8192)])


if __name__ == "__main__":
    configure()
    paths()
    numbers = list(windows())
    if sys.argv[1:] == ["--pixels"]:
        spatial()
    else:
        write(OUT/"q9.csv", list(q9()))
        write(OUT/"detector.csv", list(channels(numbers)))
        write(OUT/"flagged.csv", list(flagged()))
