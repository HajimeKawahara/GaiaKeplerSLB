"""Revisit Kepler aperture moments using the measured PRF and Gaia neighbors."""
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import numpy as np
from astropy.io import fits

from slb import scene
from slb.archive import DATA, get, rows, write, digest
from slb.catalog import CAT
from slb.field import regions, subset
from slb.inventory import contents, paths
from slb.pixels import product, read
from .search import OUT


def fields(stars):
    """Recover missing Gaia cones directly from the DR4 bulk release."""
    missing = []
    for s in stars:
        path = DATA/"targets"/s["source_id"]/"neighbors.csv"
        if not path.exists() or sum(bool(x["phot_g_mean_mag"]) for x in rows(path)) < 2:
            missing.append(s)
    if not missing:
        return
    x = np.rec.fromarrays([[float(r[key]) for r in missing] for key in ("ra", "dec")],
                          names="ra,dec")
    matches = [[] for _ in missing]
    wider = [[] for _ in missing]
    cols = "source_id ra dec pmra pmdec phot_g_mean_mag".split()
    with ThreadPoolExecutor(3) as pool:
        for table, _ in pool.map(lambda spec: subset(*spec), regions(x)):
            ra, dec = (table[key].to_numpy() for key in ("ra", "dec"))
            for i, s in enumerate(x):
                distance = np.hypot((ra-s.ra)*np.cos(np.deg2rad(s.dec)), dec-s.dec)
                matches[i].extend(table.filter(distance < .008).select(cols).to_pylist())
                wider[i].extend(table.filter(distance < .016).select(cols).to_pylist())
    for s, values, extra in zip(missing, matches, wider):
        if sum(bool(x["phot_g_mean_mag"]) for x in values) < 2:
            values = extra  # The two-source comparison needs a real alternative.
        assert int(s["source_id"]) in {r["source_id"] for r in values}
        write(DATA/"targets"/s["source_id"]/"neighbors.csv", values)


def calibration(r):
    f = contents(int(r["number"]))[0][int(r["section"])][0]
    header = fits.getheader(product(f))
    name = f"kplr{header['MODULE']:02d}.{header['OUTPUT']}_2011265_prf.fits"
    path = "kepler/fpc/prf/"+name
    get("https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:Kepler/url/missions/"+path, DATA/path)


def measure(job):
    star, windows = job
    k, sid = int(star["number"]), star["source_id"]
    field = DATA/"targets"/sid/"neighbors.csv"
    sources = list(rows(field))
    assert sid in {r["source_id"] for r in sources}
    meta = contents(k)[0]
    out = []
    for r in windows:
        f = meta[int(r["section"])][0]
        stamp = read(f)
        c, w = float(r["bkjd"]), float(r["days"])
        prf, wcs, path = scene.detector(f, stamp, "linear")
        xy, light = scene.field(sid, wcs, c)
        fit, pos, _, _ = scene.scene(stamp, c, w, prf, xy, light)
        z, _, _ = scene.localize(stamp, c, w, prf, pos, True)
        out.append(dict(event=r["event"], number=k, source_id=sid, field_sha=digest(field),
                        sources=len(sources), prf=path.name, prf_sha=digest(path), **fit, **z))
    return out


def concentration(r):
    """Compare target and single-pixel fits on the same difference image."""
    from slb.pixels import check
    k, q = int(r["number"]), int(r["section"])
    f = contents(k)[0][q][0]
    stamp = read(f)
    prf, _, path = scene.detector(f, stamp, "linear")
    h = prf(np.array([float(r["target_x"]), float(r["target_y"])]))[:, 0]
    assert digest(path) == r["prf_sha"] and stamp.sha256 == r["sha256"]
    c, w = float(r["bkjd"]), float(r["days"])
    _, (y, err, ctrl, _) = check(stamp, c, w, True, trials=401)
    profile = h/err
    a = float(r["fixed_ppm"])
    assert np.isclose(max(0., (y/err)@profile/(profile@profile)), a)
    z = np.vstack([y, ctrl+a*h])/err
    j = z.argmax(axis=1)
    peak = z.max(axis=1)
    fixed = (z@profile)/np.linalg.norm(profile)
    loss = np.maximum(peak, 0)**2 - np.maximum(fixed, 0)**2
    assert np.isclose(np.sum((z[0]-profile*a)**2), float(r["target_loss"]))
    other = (z@profile-peak*profile[j])/np.sqrt(profile@profile-profile[j]**2)
    return dict(event=r["event"], number=k, quarter=q, channel=r["channel"], x=stamp.xy[j[0], 0],
                y=stamp.xy[j[0], 1], target_z=fixed[0], peak_z=peak[0], others_z=other[0],
                delta=loss[0], trials=len(ctrl), as_high=np.sum(loss[1:] >= loss[0]),
                reference95=np.quantile(loss[1:], .95), others05=np.quantile(other[1:], .05))


def pixel_tests():
    paths()
    px = {r["event"]: r for r in rows(OUT/"pixels.csv")}
    with ProcessPoolExecutor(4) as pool:
        jobs = ({**px[r["event"]], **r} for r in rows(OUT/"prf.csv"))
        write(OUT/"concentration.csv", list(pool.map(concentration, jobs)))


if __name__ == "__main__":
    stars = {r["number"]: r for r in rows(CAT/"matches.csv")}
    group = {}
    for r in rows(OUT/"pixels.csv"):
        k = r["number"]
        if k in stars and stars[k]["mission"] == "Kepler" and r["corrected_status"] == "measured":
            if max(float(r[key] or 0) for key in ("profile_z", "corrected_profile_z")) >= 3:
                group.setdefault(k, []).append(r)
    fields([stars[k] for k in group])
    paths()
    channels = {r["channel"]: r for chunk in group.values() for r in chunk}
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(calibration, channels.values()))
    tests = []
    with ProcessPoolExecutor(3) as pool:
        for part in pool.map(measure, [(stars[k], g) for k, g in group.items()]):
            tests.extend(part)
            print(part[0]["number"], len(tests), flush=True)
    write(OUT/"prf.csv", tests)
    pixel_tests()
