"""Compare fast K2 tracks with JPL and measure drift on four Kepler rechecks."""
import json
from urllib.parse import urlencode
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS

from slb.archive import digest, rows, write
from slb.drift import resolve
from slb.inventory import contents, paths
from slb.movers import BASE, IDENT, exposure, horizon, identify
from slb.pixels import product
from .review import indexed
from .search import OUT, cached

KEPLER = ("2161250-8-n+1", "9703584-12-n+4", "9881137-4-n+1", "8085011-15-n+3")


def asteroids(coord, clock, folder):
    """For slow historical queries partition SBDB by numbering and, if needed, node."""
    state = horizon(folder/"location.txt", COMMAND="-227", CENTER="500@399", EPHEM_TYPE="VECTORS",
                    VEC_TABLE=2, REF_PLANE="FRAME", VEC_CORR="NONE", OUT_UNITS="KM-S", TLIST=f"{clock.jd:.9f}")
    assert abs(float(state[0])-clock.jd) < 1.e-7
    query = {"sb-kind": "a", "xobs": ",".join(f"{float(z):.12e}" for z in state[2:8]),
             "obs-time": clock.utc.isot[:19], "fov-ra-hwidth": .2, "fov-dec-hwidth": .15,
             "fov-ra-center": coord.ra.to_string(unit="hourangle", sep="-", precision=3, pad=True),
             "fov-dec-center": coord.dec.to_string(sep="-", precision=2, pad=True),
             "two-pass": "true", "mag-required": "false", "suppress-first-pass": "true"}

    def split(status, lo=0, hi=360):
        file = folder/f"asteroids_{status}_{lo}_{hi}.json"
        if file.exists():
            return [file]
        args = {**query, "sb-ns": status}
        filters = ([f"om|GE|{lo}"] if lo else [])+([f"om|LT|{hi}"] if hi < 360 else [])
        if filters:
            args["sb-cdata"] = json.dumps({"AND": filters}, separators=(",", ":"))
        mid = (lo+hi)//2
        left = folder/f"asteroids_{status}_{lo}_{mid}.json"
        if not left.exists():
            print(folder.name, status, lo, hi, flush=True)
            response = requests.get(IDENT+urlencode(args), timeout=1200)
            if response.status_code not in (408, 504) or hi-lo <= 45:
                response.raise_for_status()
                payload = response.json()
                assert payload["signature"]["version"] == "1.1"
                file.write_bytes(response.content)
                return [file]
        return split(status, lo, mid)+split(status, mid, hi)

    return [item for status in ("n", "u") for item in split(status)]


def search(coord, clock, folder, kind):
    file = folder/("asteroids.json" if kind == "a" else "comets.json")
    if file.exists() or kind == "c":
        identify(coord, clock, folder, kind)
        parts = [file]
    else:
        parts = asteroids(coord, clock, folder)
    objects = []
    for f in parts:
        result = json.loads(f.read_text())
        assert result["signature"]["version"] == "1.1"
        n = 0 if result.get("warning") == "no matching records" else int(result["n_second_pass"])
        group = result.get("data_second_pass", [])
        assert len(group) == n
        if n:
            assert result["fields_second"][7:9] == ['RA rate ("/h)', 'Dec rate ("/h)']
        objects.extend(group)
    assert len(set(x[0] for x in objects)) == len(objects)
    return parts, objects


def drift(photos):
    for key in KEPLER:
        r = photos[key]
        k, q = int(r["number"]), int(r["section"])
        yield from resolve(contents(k)[0][q][0], dict(cadence=cached(k)[3]),
                           float(r["bkjd"]), float(r["days"]))


def core_motion(tests, obj):
    """Measure the apparent speed of the bright light in the pulse core."""
    points = [r for r in tests if r["inside"] == "True" and float(r["peak"]) > 5 and r["dx"]]
    if len(points) < 3:
        return dict(core_samples=len(points))
    xy = np.array([[float(r["east"]), float(r["north"])] for r in points])
    A = np.array([[1., float(r["hours"])] for r in points])
    origin, speed = np.linalg.lstsq(A, xy, rcond=None)[0]
    error = np.linalg.norm(xy-origin-A[:, 1:]*speed, axis=1)
    out = dict(core_samples=len(points), core_east=origin[0], core_north=origin[1],
               core_east_rate=speed[0], core_north_rate=speed[1], core_rms=np.mean(error**2)**.5,
               target_rms=np.mean(np.sum(xy**2, axis=1))**.5)
    if obj["count"]:
        pos = np.array([obj["east"], obj["north"]], float)
        rate = np.array([obj["east_rate"], obj["north_rate"]], float)
        dist = np.linalg.norm(xy-pos-A[:, 1:]*rate, axis=1)
        out.update(core_delta_rate=np.linalg.norm(speed-rate), core_delta_arcsec=np.linalg.norm(origin-pos),
                   catalog_rms=np.mean(dist**2)**.5, catalog_median=np.median(dist))
    return out


def check(r, track):
    key = r["event"]
    k, s, c = int(r["number"]), int(r["section"]), float(r["bkjd"])
    f = contents(k)[0][s][0]
    clock = exposure(f, c)
    coord = SkyCoord(f["image_ra"], f["image_dec"], unit="deg")
    dest = BASE/"rescan"/key.replace("/", "_")
    rec = dict(event=key, number=k, section=s, bkjd=c, utc=clock.utc.isot, ra=coord.ra.deg, dec=coord.dec.deg)
    if s == 12 and k > 100000000:
        pos = horizon(dest/"mars.txt", COMMAND="499", CENTER="500@-227", EPHEM_TYPE="OBSERVER",
                      QUANTITIES="1,3,9", TLIST=f"{clock.utc.jd:.9f}", ANG_FORMAT="DEG")
        mars = SkyCoord(float(pos[3]), float(pos[4]), unit="deg")
        rec.update(mars_deg=coord.separation(mars).deg, mars_sha=digest(dest/"mars.txt"))
    for kind in (("c", "a") if key in KEPLER or key == "212585652-P1/26" else ("a",)):
        files, objects = search(coord, clock, dest, kind)
        obj = min(objects, key=lambda row: float(row[5]), default=None)
        out = dict(rec, kind=kind, count=len(objects), observer_sha=digest(dest/"location.txt"),
                   parts=" ".join(f.name for f in files), search_sha=" ".join(map(digest, files)))
        if obj:
            out.update(nearest=obj[0], east=obj[3], north=obj[4], arcsec=obj[5], vmag=obj[6],
                       east_rate=obj[7], north_rate=obj[8])
        if track:
            with fits.open(product(f)) as hd:
                mat = WCS(hd[2].header, naxis=2).pixel_scale_matrix*3600
            origin = [float(track[a])-float(track[b]) for a,b in (("x0", "target_x"), ("y0", "target_y"))]
            rate = mat@np.array([float(track["vx"]), float(track["vy"])])
            offset = mat@origin
            out.update(track_east=offset[0], track_north=offset[1], track_east_rate=rate[0], track_north_rate=rate[1])
            if obj:
                out.update(delta_rate=np.linalg.norm(rate-np.array(obj[7:9], float)),
                           delta_arcsec=np.linalg.norm(offset-np.array(obj[3:5], float)))
        yield out


if __name__ == "__main__":
    paths()
    photos = {**indexed("pixels"), **indexed("repeat_images")}
    write(OUT/"drift.csv", list(drift(photos)))
    tracks = {r["event"]: r for r in rows(OUT/"tracks.csv") if r["shift"] == "0" and r["track"] == "True"}
    targets = [*(f"246420312-P1/{i}" for i in range(3)), *KEPLER, "249234732-P1/0", "249234732-P1/1"]
    targets.extend(k for k, r in photos.items() if int(r["number"]) > 100000000 and r["pixel_ok"] == "True")
    targets.extend(k for k in tracks if not k.startswith("246420312-"))
    cores = {}
    for r in rows(OUT/"short_tracks.csv"):
        cores.setdefault(r["event"], []).append(r)
    targets.extend(cores)
    results = []
    for key in dict.fromkeys(targets):
        for r in check(photos[key], tracks.get(key)):
            if key in cores and r["kind"] == "a":
                r.update(core_motion(cores[key], r))
            results.append(r)
            print(key, r["kind"], r.get("nearest"), r.get("arcsec"), r.get("delta_rate"), flush=True)
        write(OUT/"movers.csv", results)
