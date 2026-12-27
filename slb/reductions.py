"""Check selected K2 pulses on EVEREST 2.0 and K2SFF v1 reductions of the same exposures."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import numpy as np
from astropy.io import fits
from requests import HTTPError
from .archive import CACHE,DATA,RESULTS,digest,get,rows,write
from .visits import Visits,fast,events

STARS = {206166773,214363970,220593203,211634699,236306411,210655978,246280391,204008796}


def product(n,s,name):
    camp = f"c{s:02d}"
    folder = f"{camp}/{str(n)[:4]}00000/{str(n)[4:]}"
    if name=="everest":
        path = f"everest/v2/{folder}/hlsp_everest_k2_llc_{n}-{camp}_kepler_v2.0_lc.fits"
    else:
        path = f"k2sff/{folder}/hlsp_k2sff_k2_lightcurve_{n}-{camp}_kepler_v1_llc.fits"
    return get("https://archive.stsci.edu/hlsps/"+path,DATA/"hlsp"/path,timeout=180)


def measures(n,s,targets,lc,name):
    try:
        f = product(n,s,name)
    except HTTPError as error:
        if error.response.status_code==404:
            for r in targets:
                yield dict(number=n,section=s,test=r["test"],method=name,status="not_listed")
            return
        raise
    sha = digest(f)
    with fits.open(f,memmap=False) as hd:
        assert int(hd[0].header["KEPLERID"])==n
        ev = name=="everest"
        for j in range(1,2 if ev else 22):
            h = hd[j]
            d = h.data
            t = d["TIME" if ev else "T"].astype(float)
            y = d["FCOR" if "FCOR" in h.columns.names else "FLUX"].astype(float)
            cad = d["CADN" if ev else "CADENCENO"]
            mask = np.isin(cad,lc["cadence"])&np.isfinite(t+y)
            if not ev:
                mask &= d["MOVING"]==0
            t,y = t[mask],y[mask]
            if len(t):
                refs = lc["time"][np.searchsorted(lc["cadence"],cad[mask])]
                assert max(abs(t-refs))<.01 and np.all(np.diff(t)>0)
                y = y/np.median(y)-1
            for r in targets:
                c,w = float(r["bkjd"]),float(r["width"])
                row = dict(number=n,test=r["test"],section=s,bkjd=c,width=w,method=name,
                           aperture=j,extension=h.name,file=f.name,sha256=sha,samples=len(t))
                fit = None
                if len(t)>80:
                    dt = .0204336
                    grid = np.arange(t.min()+1,t.max()-1,dt)
                    scatter = max(1.,fast.robust_sigma(fast.scan(t,y,grid,w,dt)))
                    fit = events.measure(t,y,c,w,dt,scatter)
                if fit:
                    row.update({k:fit[k] for k in ("amplitude_ppm","error_ppm","z","reduced")})
                yield dict(row,status="measured" if fit else "gap")


def process(job):
    n,items = job
    curves = Visits(n).curves
    out = [a for s,tests in items.items() for name in ("everest","k2sff")
                for a in measures(n,s,tests,curves[s],name)]
    print(n,len(out),flush=True)
    return out


def diffuse(folder):
    """Compare excess per pixel inside and outside the C12 aperture on two targets."""
    from .inventory import contents
    from .pixels import read,check
    from .movers import BASE,SkyCoord,exposure,horizon
    tests = sorted(float(r["bkjd"]) for r in rows(folder/"pixels.csv") if r["number"]=="246280391")
    out = []
    for n in (246280391,246295807):
        h = contents(n)[0][12][0]
        stamp = read(h)
        coord = SkyCoord(h["image_ra"],h["image_dec"],unit="deg")
        for j,c in enumerate(tests):
            t = exposure(h,c)
            pos = horizon(BASE/str(n)/f"mars{j}.txt",COMMAND="499",CENTER="500@-227",
                    EPHEM_TYPE="OBSERVER",QUANTITIES="1,3,9",TLIST=f"{t.utc.jd:.9f}",ANG_FORMAT="DEG")
            mars = SkyCoord(float(pos[3]),float(pos[4]),unit="deg")
            r,(image,_,_,_) = check(stamp,c,.12,True)
            a = stamp.body
            out.append(dict(number=n,bkjd=c,section=12,channel=h["channel"],width=.12,
                product=stamp.file,sha256=stamp.sha256,inside=a.sum(),outside=(~a).sum(),
                sap_ppm=r["sum_ppm"],halo_ppm=r["halo_ppm"],halo_z=r["halo_z"],
                inside_median_ppm=np.median(image[a]),outside_median_ppm=np.median(image[~a]),
                outside_positive=(image[~a]>0).sum(),mars_deg=coord.separation(mars).deg))
    write(folder/"diffuse.csv",out)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--final",action="store_true")
    folder = RESULTS if p.parse_args().final else CACHE
    todo = defaultdict(lambda:defaultdict(list))
    for r in rows(folder/"pixels.csv"):
        if int(r["number"]) in STARS:
            todo[int(r["number"])][int(r["section"])].append(r)
    with ThreadPoolExecutor(2) as pool:
        write(folder/"reductions.csv",[a for batch in pool.map(process,todo.items()) for a in batch])
    diffuse(folder)
