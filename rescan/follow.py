"""Targeted alternate reductions and same-channel comparisons using spacecraft cadences."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import numpy as np
from requests import HTTPError

from koifp.light import mad
from koifp.profile import profile
from slb.archive import DATA, RESULTS, get, rows, write
from slb.inventory import contents, paths
from slb.pixels import check, read
from slb.reductions import measures
from slb.screen import gzip_writer
from slb.visits import Visits
from .search import OUT, cached


def alternatives(r):
    k, q = int(r["number"]), int(r["section"])
    visits = Visits(k)
    lc = visits.curves[q]
    window = dict(test=r["event"], bkjd=r["bkjd"], width=r["days"])
    out = []
    for name in ("everest", "k2sff"):
        try:
            group = list(measures(k, q, [window], lc, name))
        except HTTPError as exc:
            base = "https://archive.stsci.edu/hlsps/"
            if exc.response.status_code < 500 or not exc.request.url.startswith(base):
                raise
            path = exc.request.url[len(base):]
            try:
                get("https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/"+path,
                    DATA/"hlsp"/path, timeout=180)
            except HTTPError as fallback:
                if fallback.response.status_code != 404:
                    raise
                group = [dict(number=k, section=q, test=r["event"], method=name, status="not_listed")]
            else:
                group = list(measures(k, q, [window], lc, name))
        out.extend(group)
    for band in ("pdc", "sap"):
        fit = visits.height(q, float(r["bkjd"]), float(r["days"]), band)
        meta = visits.info[q][0]
        row = dict(number=k, section=q, method=band, file=meta["product"], sha256=meta["sha256"],
                   samples=len(lc["time"]), status="measured" if fit else "gap", **window)
        if fit:
            row.update({key: fit[key] for key in ("amplitude_ppm", "error_ppm", "z", "reduced")})
        out.append(row)
    return out


def halo(r):
    """Compare median excess per pixel inside and outside the science aperture."""
    k, q = int(r["number"]), int(r["section"])
    stamp = read(contents(k)[0][q][0])
    z, images = check(stamp, float(r["bkjd"]), float(r["days"]), motion=True)
    out = dict(event=r["event"], number=k, section=q, status=z["status"])
    if images:
        image, inside = images[0], stamp.body
        out.update(inside=inside.sum(), outside=(~inside).sum(), inside_ppm=np.median(image[inside]),
                   outside_ppm=np.median(image[~inside]) if not inside.all() else None,
                   outside_positive=(image[~inside] > 0).sum(), halo_z=z.get("halo_z"))
    return out


def channel(r, other, reader=cached):
    k, q = int(r["number"]), int(r["section"])
    c, w = float(r["bkjd"]), float(r["days"])
    t, _, _, n, _ = reader(k)
    j = np.argmin(abs(t-c))
    target_cadence = n[j]+(c-t[j])/.0204336
    peers = []
    for i in other:
        if i == k or (i < 100000000) != (k < 100000000):
            continue
        t, p, s, n, sections = reader(i)
        m = np.argmin(abs(n-target_cadence))
        if sections[m] != q or abs(n[m]-target_cadence)*.0204336 > .5*w:
            continue
        at = t[m]+(target_cadence-n[m])*.0204336
        v = profile(t, p, s, at, w, max(3*w, .4))
        if v:
            peers.append(dict(number=k, event=r["event"], section=q, other=i, bkjd=at,
                              pdc=v["amp"], sap=v["sap"], z=v["z"], sap_z=v["sap_z"]))
    return peers


if __name__ == "__main__":
    paths()
    targets = list(rows(OUT/"pixels.csv"))
    targets.extend(r for r in rows(OUT/"repeat_images.csv") if int(r["number"]) > 100000000)
    k2 = [r for r in targets if int(r["number"]) > 100000000]
    with ThreadPoolExecutor(3) as pool:
        alt = pool.map(alternatives, k2)
        write(OUT/"alternate.csv", [a for group in alt for a in group])
        write(OUT/"halo.csv", list(pool.map(halo, k2)))
    index = defaultdict(list)
    with gzip.open(RESULTS/"products.csv.gz","rt") as f:
        for x in csv.DictReader(f):
            if x["status"] == "usable":
                index[x["section"], x["channel"]].append(int(x["number"]))
    data, summary = [], []
    for r in targets:
        same = index[r["section"], r["channel"]]
        p = channel(r, same)
        data.extend(p)
        a = dict(event=r["event"], number=r["number"], section=r["section"], channel=r["channel"],
                 measured=len(p))
        if p:
            z = np.array([x["z"] for x in p])
            a.update(median=np.median(z), scatter=mad(z), up=sum(z >= 4), down=sum(z <= -4),
                     highest=p[z.argmax()]["other"], max_z=z.max(), lowest=p[z.argmin()]["other"], min_z=z.min())
        summary.append(a)
    write(OUT/"channel.csv", summary)
    stream, writer = gzip_writer(OUT/"peers.csv.gz", list(data[0]))
    with stream:
        writer.writerows(data)
    print(len(targets), "events", len(data), "peer tests")
