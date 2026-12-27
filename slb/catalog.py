"""MAST target census and Gaia orbit catalog access, independent of TESS selection."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import hashlib
import gzip
import io
import re
import time
import numpy as np
import requests
import pyarrow.parquet as pq
from astropy import units as u
from astropy.table import Table
from astropy_healpix import HEALPix
from scipy.spatial import cKDTree

from .archive import CACHE, DATA, DR4, RESULTS, TESS, digest, get, kepler_tars, save, write

OO = TESS / "data/raw/openorbit_20261223"
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
CAT = CACHE / "catalog"
CAT.mkdir(exist_ok=True, parents=True)
MAIN = ("Orbital", "SB1", "AstroSpectroSB1")
GAIA = ("g.ra,g.dec,g.pmra,g.pmdec,g.phot_g_mean_mag,g.ref_epoch,"
        "g.parallax,g.parallax_error,g.logg,g.teff,g.tentative_parallax_bias")
AP = ("x.mass_flame,x.mass_flame_lower,x.mass_flame_upper,"
      "x.radius_flame,x.radius_flame_lower,x.radius_flame_upper")


def k2_products():
    files = sorted((DATA / "k2/lightcurves").glob("*.sha256"))
    assert len(files) == 20
    for f in files:
        with f.open() as stream:
            for line in stream:
                sha, path = line.strip().split()
                if path.endswith("_llc.fits"):
                    n, part = re.fullmatch(r".*/ktwo(\d+)-c(\d+)_llc.fits", path).groups()
                    yield int(n), int(part), "k2/lightcurves/" + path, sha


def roster(mission):
    """Index archive long cadence targets, including requests without LC files."""
    k = mission == "Kepler"
    name = "kepler_ktc_kic_science_v" if k else "k2_ktc_epic_science_v"
    ref = DATA / mission.lower() / "catalogs" / (name + ".csv.gz")
    codes = range(18) if k else [*range(9), 91, 92, 101, 102, 111, 112, *range(12,20)]
    bits = {part: 1 << j for j, part in enumerate(codes)}
    observed = defaultdict(int)
    if k:
        for n, path in kepler_tars().items():
            observed[n] = int(path.split("_Q")[1][:-4][::-1], 2)
    else:
        for n, part, _, _ in k2_products():
            assert not (observed[n] & bits[part])
            observed[n] |= bits[part]
    positions = {}
    requested = defaultdict(int)
    changed = set()
    with gzip.open(ref, "rt") as f:
        reader = csv.reader(f)
        header = next(reader)
        m = header.index("kic_kepmag" if k else "kp")
        j = header.index("sci_data_quarter" if k else "sci_campaign")
        assert header[11:13] == ["sci_ra", "sci_dec"]
        for row in reader:
            if row[2] != "LC":
                continue
            n = int(row[1])
            part = int(row[j])
            if part not in bits:
                raise ValueError((part, row[:3]))
            requested[n] |= bits[part]
            pos = row[11], row[12], row[m]
            if positions.setdefault(n, pos) != pos:
                changed.add(n)
    ids = sorted(set(positions) | set(observed))
    cols = np.array([positions.get(n, ("null",)*3) for n in ids])
    values = np.where(np.isin(cols, ["null", ""]), "nan", cols).astype(float)
    out = np.rec.fromarrays([ids, *values.T, [requested[n] for n in ids],
                             [observed[n] for n in ids], [n in changed for n in ids]],
                            names="number,ra,dec,kp,requested,observed,changed")
    np.save(CAT / (mission + ".npy"), out)
    counts = dict(mission=mission, source=ref.name, sha256=digest(ref), targets=len(ids),
                  no_position=int(np.isnan(out.ra + out.dec).sum()), no_mag=int(np.isnan(out.kp).sum()),
                  changed=len(changed), no_product=int((out.observed == 0).sum()))
    print(counts, flush=True)
    save(CAT / (mission + ".json"), counts)
    write(RESULTS / (mission + "_sections.csv"), [
        dict(section=part, requested=np.count_nonzero(out.requested & b),
             listed=np.count_nonzero(out.observed & b),
             unlisted=np.count_nonzero(out.requested & ~out.observed & b),
             extra=np.count_nonzero(out.observed & ~out.requested & b))
        for part, b in bits.items()])


def targets():
    return np.concatenate([np.load(CAT / (m+".npy")) for m in ("Kepler","K2")]).view(np.recarray)


def unit(ra, dec):
    a, d = np.deg2rad(ra), np.deg2rad(dec)
    return np.stack([np.cos(a)*np.cos(d), np.sin(a)*np.cos(d), np.sin(d)], axis=-1)


def propagate(ra, dec, pmra, pmdec, years=-17.5):
    point = unit(ra, dec)
    east = unit(np.asarray(ra)+90, np.zeros_like(ra))
    vec = point + np.deg2rad(years/3600000) * (np.asarray(pmra)[...,None] * east +
                                              np.asarray(pmdec)[...,None] * np.cross(point, east))
    return vec / np.linalg.norm(vec, axis=-1, keepdims=True)


def nss_files(stars):
    """Select DR4 nested HEALPix partitions with a one-pixel buffer at order 7."""
    ok = np.isfinite(stars.ra + stars.dec)
    h = HEALPix(nside=128,order="nested")
    hp = np.unique(h.lonlat_to_healpix(stars.ra[ok]*u.deg, stars.dec[ok]*u.deg))
    hp = np.unique(np.r_[hp, h.neighbours(hp).ravel()])
    pending = []
    for table in ("NssTwoBodyOrbit", "NssTwoBodyOrbitSupp"):
        base = "Non-single_stars/"+table+"/"
        sums = get(DR4+base+"_MD5SUM.txt", DATA/"gaia"/base/"_MD5SUM.txt")
        for line in sums.read_text().splitlines():
            md, path = line.split()
            key = path.split("region=")[1].split("/")[0]
            level = len(key)-1
            pixel = int(key[0],16)*4**level + int(key[1:],4)
            if np.any(hp // 4**(7-level) == pixel):
                pending.append((base+path[2:], md))
    with ThreadPoolExecutor(4) as pool:
        return list(pool.map(lambda x:get(DR4+x[0], DATA/"gaia"/x[0], x[1]), pending))


def query(ids, extra=False):
    """Join by exact 64-bit source ID. Split saturated or timed-out batches."""
    ids = np.asarray(ids, np.int64)
    adql = "SELECT u.source_id," + GAIA + (","+AP if extra else "") + (
        " FROM tap_upload.sel AS u LEFT OUTER JOIN gaiadr4.gaia_source AS g ON u.source_id=g.source_id")
    if extra=="fallback":
        adql = ("SELECT u.source_id,a.ra,a.dec,a.pmra,a.pmdec,a.parallax,a.parallax_error,"
                "a.ref_epoch,f.phot_g_mean_mag,j.pmra AS jerk_ra,j.pmdec AS jerk_dec"
                " FROM tap_upload.sel AS u LEFT OUTER JOIN gaiadr4.all_source_astrometry AS a"
                " ON u.source_id=a.source_id LEFT OUTER JOIN gaiadr4.all_source_photometry AS f"
                " ON u.source_id=f.source_id LEFT OUTER JOIN gaiadr4.nss_acceleration_astro AS j"
                " ON u.source_id=j.source_id AND j.solution_type='JerkColour'")
    elif extra:
        adql += " LEFT OUTER JOIN gaiadr4.ap_xp AS x ON u.source_id=x.source_id"
    name = hashlib.sha256(adql.encode()+ids.tobytes()).hexdigest()[:24]
    path = DATA/"tap"/(name+".csv")
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        meta = json.loads(path.with_suffix(".json").read_text())
        assert meta["sha256"] == digest(path) and adql == meta["query"]
        return [path]
    buf = io.BytesIO()
    Table({"source_id":ids}).write(buf, format="votable", tabledata_format="tabledata")
    params = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=adql,
                  UPLOAD="sel,param:sel", MAXREC=50000)
    for attempt in range(8):
        try:
            r = requests.post(TAP, data=params, files={"sel":("sel.xml", buf.getvalue(),
                              "application/x-votable+xml")}, timeout=(30,180))
            if r.status_code == 408 and len(ids)>500:
                break
            if r.status_code == 400:
                raise ValueError(r.text[-500:])
            r.raise_for_status()
            data = list(csv.DictReader(io.StringIO(r.content.decode("utf-8-sig"))))
            if len(data)!=len(ids) or {int(row["source_id"]) for row in data} != set(ids):
                raise ValueError("Unexpected TAP rows: "+r.text[-300:])
            epochs = Counter(row["ref_epoch"] for row in data)
            if set(epochs) != {"2017.5"}:
                print("Check epochs", epochs, flush=True)
            path.write_bytes(r.content)
            save(path.with_suffix(".json"), dict(endpoint=TAP, query=adql, count=len(ids),
                 sha256=digest(path), date=r.headers.get("Date")))
            print("TAP",len(ids),name,flush=True)
            return [path]
        except requests.RequestException as e:
            print(name,attempt,e,flush=True)
            time.sleep(min(10*(attempt+1),60))
    if len(ids)<500:
        raise RuntimeError("Unfinished TAP batch "+name)
    k = len(ids)//2
    return query(ids[:k],extra)+query(ids[k:],extra)


def tap(ids, extra, name):
    ids = np.unique(ids)
    if (CAT/(name+".csv")).exists():
        from .archive import rows
        parts = list(rows(CAT/(name+".csv")))
        paths = [DATA/"tap"/r["file"] for r in parts]
        assert all(digest(path)==r["sha256"] for path,r in zip(paths,parts))
        assert sorted(int(q["source_id"]) for path in paths for q in rows(path))==ids.tolist()
        return paths
    chunks = [ids[i:i+3500] for i in range(0,len(ids),3500)]
    with ThreadPoolExecutor(1) as pool:
        paths = [p for group in pool.map(lambda x:query(x,extra), chunks) for p in group]
    write(CAT / (name+".csv"), [dict(file=p.name,sha256=digest(p)) for p in paths])
    return paths


if __name__ == "__main__":
    import sys
    for m in sys.argv[1:]:
        roster(m)
