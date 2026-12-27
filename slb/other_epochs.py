"""Check other public time series for coverage of the Kepler candidates."""
import io
import json
import zipfile
import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from .archive import DATA,RESULTS,rows,write,get,digest
from .astrometry import CAT,epochs
from .lead import TARGETS
from .pixels import mad
from scripts.pixels.tic52869343 import contrast,get_prf


def tic(folder,x,y):
    f = folder/"tic.json"
    if not f.exists():
        req = dict(service="Mast.Catalogs.Tic.Cone",format="json",params=dict(ra=x,dec=y,radius=.01))
        r = requests.post("https://mast.stsci.edu/api/v0/invoke",data=dict(request=json.dumps(req)),timeout=90)
        r.raise_for_status()
        assert r.json().get("status")=="COMPLETE"
        f.write_bytes(r.content)
    def sep(q):
        return np.hypot((q["ra"]-x)*np.cos(np.deg2rad(y)),q["dec"]-y)*3600
    q = min(json.loads(f.read_text())["data"],key=sep)
    assert sep(q)<.5
    return int(q["ID"]),float(q["Tmag"])


def fit(t,y,err,profile,cad,w,scale):
    # Project out a spatial plane and first-order frame shifts. Use an empirical time scatter.
    dy,dx = np.gradient(np.median(y,axis=0))
    x,z = np.indices(dx.shape)
    sigma = np.median(err,axis=0).ravel()
    design = np.stack([np.ones_like(x),x,z,dx,dy]).reshape(5,-1).T/sigma[:,None]
    h = profile.ravel()/sigma
    weight = h-design@np.linalg.lstsq(design,h,rcond=None)[0]
    op = weight/(weight@h)/sigma
    flux = y.reshape(len(y),-1)@op
    samples = []
    for c in np.arange(t[0],t[-1],.04):
        m,_ = contrast(t,c,cad,w,2.,2)
        if m is not None:
            samples.append([c,m.w@flux[m.sl],m.norm*np.linalg.norm(op*sigma)])
    tc,a,e = np.array(samples).T
    noise = max(mad(a),np.median(e))
    i = np.argmax(a)
    return dict(windows=len(a),error_eps=noise,expected_eps=scale,nominal_z=scale/noise,
             max_z=a[i]/noise,max_bkjd=tc[i],min_z=min(a)/noise)


def test(n):
    star = next(r for r in rows(CAT/"matches.csv") if int(r["number"])==n)
    sid = star["source_id"]
    dest,folder = RESULTS/str(n),DATA/"targets"/sid
    lead = next(rows(dest/"joint.csv"))
    c,p,w,peak = map(float,(lead["epoch"],lead["period"],lead["width"],lead["peak_ppm"]))
    x,y = (round(float(star[k]),6) for k in ("ra","dec"))
    table = list(rows(epochs(sid,"EPOCH_PHOTOMETRY")))
    assert {r["source_id"] for r in table}=={sid}
    l = [float(r["g_obs_time"]) for r in table if r["g_obs_time"]]
    t = Time(2455197.5,l,format="jd",scale="tcb").tdb.jd-2454833.
    offset = (t-c+.5*p)%p-.5*p
    j = np.argmin(abs(offset))
    items = [dict(mission="Gaia",samples=len(t),first=min(t),last=max(t),
                  nearest_days=offset[j],in_pulse=sum(abs(offset)<.5*w))]
    tt,mag = tic(folder,x,y)
    base = "https://mast.stsci.edu/tesscut/api/v0.1/"
    params = f"ra={x:.6f}&dec={y:.6f}"
    catalog = json.loads(get(base+"sector?"+params,folder/"tess.json").read_text())
    available = {int(v["sector"]) for v in catalog["results"]}
    # Only nearby sectors, selected for follow-up after the two Kepler fits.
    for s in ((14,54,55) if n==5015667 else (74,75,81,82)):
        assert s in available
        f = get(base+f"astrocut?{params}&x=11&y=11&units=px&sector={s}",folder/f"s{s}.zip",timeout=220)
        with zipfile.ZipFile(f) as z, fits.open(io.BytesIO(z.read(z.namelist()[0]))) as hd:
            d,h = hd[1].data,hd[1].header
            assert h["SECTOR"]==s and h["TIMESYS"]=="TDB" and h["BJDREFI"]==2457000
            xy = WCS(hd[2].header,naxis=2).all_world2pix([[x,y]],0)[0]
            col,row = [h["1CRV4P"],h["2CRV4P"]]+xy
            good = (d["QUALITY"]==0)&np.isfinite(d["TIME"])
            good &= (np.isfinite(d["FLUX"]+d["FLUX_ERR"])&(d["FLUX_ERR"]>0)).all(axis=(1,2))
            t = d["TIME"][good]+2167.
            delta = (t-c+.5*p)%p-.5*p
            q = dict(mission="TESS",sector=s,tic=tt,tmag=mag,samples=len(t),first=t.min(),last=t.max(),
                  nearest_days=delta[abs(delta).argmin()],in_pulse=sum(abs(delta)<.5*w),
                  detector_column=col,detector_row=row,sha256=digest(f))
            if 45<=col<=2092 and 1<=row<=2048:
                prf,refs,_ = get_prf(h["CAMERA"],h["CCD"],s,col,row)
                h0 = prf.locate(*xy,(11,11))
                scale = 10.**(.4*(20.44-mag))*1.e-6*peak
                q.update(status="searched",**fit(t,d["FLUX"][good],d["FLUX_ERR"][good],h0,
                         h["TIMEDEL"],w,scale),prf_hashes=" ".join(a["sha256"] for a in refs))
            else:
                q.update(status="off_silicon")
            print(n,s,q["status"],q.get("nominal_z"),q.get("max_z"),q.get("min_z"),flush=True)
            items.append(q)
    write(dest/"other_visits.csv",items)


if __name__=="__main__":
    for n in TARGETS:
        test(n)
