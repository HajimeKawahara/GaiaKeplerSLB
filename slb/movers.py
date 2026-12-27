"""Test the moving-object interpretation from Table 2 of Griest et al. (2014)."""
import json
from urllib.parse import urlencode
import numpy as np
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from .archive import DATA,RESULTS,digest,get,write
from .pixels import product
from .pulse import load
from .survey import products,retrieve

# Kepler BKJD. Use measured peaks for the two candidates and the original comparison.
EVENTS = {3936698:(9,838.523),1429653:(9,872.247),4751561:(9,879.64766),
          5015667:(8,754.183514),6870049:(9,886.968),3833007:(9,837.604),
          4138614:(9,840.608),4347043:(9,842.049)}
BASE = DATA/"jpl"
HORIZONS = "https://ssd.jpl.nasa.gov/api/horizons.api?"
IDENT = "https://ssd-api.jpl.nasa.gov/sb_ident.api?"


def quarter(job,s):
    n,path = retrieve(job)
    return next((h,d) for h,d in load(path,n) if h["section"]==s)


def exposure(info,c):
    with fits.open(product(info),memmap=False) as hd:
        t,dt = [hd[1].data[k] for k in ("TIME","TIMECORR")]
        use = np.isfinite(t+dt)
        jd = c-np.interp(c,t[use],dt[use])+2454833.
    return Time(jd,format="jd",scale="tdb")


def horizon(dest,**opts):
    settings = dict(OBJ_DATA="NO",CSV_FORMAT="YES",**opts)
    q = dict(format="text",**{k:f"'{v}'" for k,v in settings.items()})
    content = get(HORIZONS+urlencode(q),dest).read_text()
    assert "Kepler (spacecraft)" in content and "$$SOE" in content
    return content.split("$$SOE")[1].split("$$EOE")[0].strip().split(",")


def identify(coord,clock,dest,kind):
    state = horizon(dest/"location.txt",COMMAND="-227",CENTER="500@399",EPHEM_TYPE="VECTORS",
                    VEC_TABLE=2,REF_PLANE="FRAME",VEC_CORR="NONE",OUT_UNITS="KM-S",TLIST=f"{clock.jd:.9f}")
    assert abs(float(state[0])-clock.jd)<1.e-7
    q = {"sb-kind":kind,"xobs":",".join(f"{float(z):.12e}" for z in state[2:8]),
         "obs-time":clock.utc.isot[:19],"fov-ra-hwidth":.2,"fov-dec-hwidth":.15,
         "fov-ra-center":coord.ra.to_string(unit="hourangle",sep="-",precision=3,pad=True),
         "fov-dec-center":coord.dec.to_string(sep="-",precision=2,pad=True),
         "two-pass":"true","mag-required":"false","suppress-first-pass":"true" if kind=="a" else "false"}
    f = dest/("asteroids.json" if kind=="a" else "comets.json")
    result = json.loads(get(IDENT+urlencode(q),f,timeout=1200).read_text())
    count = 0 if result.get("warning")=="no matching records" else int(result["n_second_pass"])
    objects = result.get("data_second_pass",[])
    assert len(objects)==count
    nearest = min(objects,key=lambda a:float(a[5]),default=None)
    return count,nearest


def main():
    jobs = {j[0]:j for j in products(set(EVENTS))}
    ledger = []
    for n,(s,c) in EVENTS.items():
        info,d = quarter(jobs[n],s)
        clock = exposure(info,c)
        coord = SkyCoord(info["image_ra"],info["image_dec"],unit="deg")
        dest = BASE/str(n)
        line = horizon(dest/"q3.txt",COMMAND="DES=2007 Q3;",CENTER="500@-227",
                    EPHEM_TYPE="OBSERVER",QUANTITIES="1,3,9",TLIST=f"{clock.utc.jd:.9f}",ANG_FORMAT="DEG")
        comet = SkyCoord(float(line[3]),float(line[4]),unit="deg")
        row = dict(number=n,section=s,bkjd=c,utc=clock.utc.isot,ra=coord.ra.deg,dec=coord.dec.deg,
                q3_arcsec=coord.separation(comet).arcsec,
                q3_arcsec_h=np.hypot(float(line[5]),float(line[6])),
                lightcurve=info["product"],sha256=info["sha256"],pixel_sha256=digest(product(info)))
        if n in (3936698,1429653,4751561,5015667,6870049):
            count,item = identify(coord,clock,dest,"c")
            row.update(comets=count,closest_comet=item[0] if item else None,
                       comet_arcsec=item[5] if item else None)
        print(n,round(row["q3_arcsec"],2),row.get("closest_comet"),flush=True)
        ledger.append(row)
    for row in ledger:
        n = row["number"]
        if n not in (1429653,4751561,5015667,6870049):
            continue
        count,item = identify(SkyCoord(row["ra"],row["dec"],unit="deg"),
                              Time(row["utc"],scale="utc").tdb,BASE/str(n),"a")
        row.update(asteroids=count,closest_asteroid=item[0] if item else None,
                   asteroid_arcsec=item[5] if item else None)
        print(n,count,item,flush=True)
    write(RESULTS/"small_bodies.csv",ledger)


if __name__=="__main__":
    main()
