"""Independent time coverage and a fixed-time TESS check for KIC 7190639."""
import io
import shutil
import zipfile
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from .inputs import IDS,STARS,ROOT,TESS,RAW,OUT,WORK,write,epochs,get,digest,rows
from .measurements import bk
from .model import predict
from slb.other_epochs import tic
from scripts.pixels import inspect_382044802_pixels as tess


def gaia(n):
    with np.load(OUT/f"{n}.npz") as f:q,z=f["q"],f["z"]
    t=bk(np.array([float(v["g_obs_time"]) for v in rows(epochs(STARS[n]["source_id"],"EPOCH_PHOTOMETRY"))
                   if v["g_obs_time"] and v["g_flux"] and float(v["g_flux_error"])>0]))
    for kind in ("front","rear"):
        rear=kind=="rear"
        centers=q[:,1]+(z[:,14] if rear else 0.)
        dt=t-centers[:,None]
        dist=abs(dt-q[:,0,None]*np.round(dt/q[:,0,None]))
        radius=q[:,22] if rear else np.sqrt(.001825625212298535*q[:,9]*z[:,13])
        impact,speed=(z[:,15],z[:,16]) if rear else (z[:,11],z[:,12])
        half=np.sqrt(np.maximum(0,(1+radius/q[:,7])**2-impact**2))/speed
        yield dict(number=n,kind=kind,times=len(t),median_nearest=np.median(dist.min(axis=1)),
                   probability_any=np.mean(np.any(dist<half[:,None],axis=1)),
                   max_single=np.max(np.mean(dist<half[:,None],axis=0)))


def test(t,y,c,q,w=1.):
    step=np.linspace(-.75,.75,401)
    h=predict(q,q[1]+step,1)[0].sum(axis=1)
    h/=h.max()
    def fit(t0):
        sel=abs(t-t0)<2.5
        x=t[sel]-t0
        if min([sum(x<-.5*w),sum(x>.5*w),sum(abs(x)<=.5*w)])<30:return np.nan
        a=np.c_[x**0,x,x*x]
        p=np.interp(x,step,h,left=0.,right=0.)
        r=p-a@np.linalg.lstsq(a,p,rcond=None)[0]
        return r@y[sel]/(r@p)
    trial=np.arange(t.min()+2.,t.max()-2.,.1)
    amp=np.array([fit(u) for u in trial])
    sel=(abs(trial-c)>3.)&np.isfinite(amp)
    value=fit(c)
    sigma=1.4826*np.median(abs(amp[sel]-np.median(amp[sel])))
    return dict(samples=len(t),in_pulse=sum(abs(t-c)<.5*w),amp_ppm=value,scatter_ppm=sigma,
                z=value/sigma,trials=sum(sel),rank=(1+sum(amp[sel]>=value))/(1+sum(sel)))


def photometry():
    n=7190639
    x,y=[round(float(STARS[n][k]),6) for k in ("ra","dec")]
    dest=RAW/str(n)
    base="https://mast.stsci.edu/tesscut/api/v0.1/"
    params=f"ra={x:.6f}&dec={y:.6f}"
    get(base+"sector?"+params,dest/"tess.json")
    target,mag=tic(dest,x,y)
    assert target==158795331
    with np.load(OUT/f"{n}.npz") as f:q=np.median(f["q"],axis=0)
    c=q[1]+6*q[0]
    scale=10**(.4*(20.44-mag))
    file=next((TESS/"data/raw/lightcurves").glob("*s0014*158795331*fits"))
    with fits.open(file) as f:
        d=f[1].data
        for label in ["KSPSAP_FLUX","KSPSAP_FLUX_SML","KSPSAP_FLUX_LAG","SAP_FLUX"]:
            ok=(d["QUALITY"]==0)&np.isfinite(d["TIME"]+d[label])
            t=d["TIME"][ok]+2167.
            flux=d[label][ok].astype(float)
            flux=1.e6*(flux/np.median(flux)-1)
            yield dict(number=n,sector=14,bkjd=c,curve=label,sha256=digest(file),**test(t,flux,c,q))
    for sector in (14,81):
        file=(get(base+f"astrocut?{params}&x=11&y=11&units=px&sector=14",dest/"s14.zip",timeout=220)
              if sector==14 else TESS/"data/raw/tesscut/tic158795331_s0081.zip")
        with zipfile.ZipFile(file) as z,fits.open(io.BytesIO(z.read(z.namelist()[0]))) as hd:
            d,h=hd[1].data,hd[1].header
            assert h["SECTOR"]==sector and h["BJDREFI"]==2457000 and h["TIMESYS"]=="TDB"
            xy=WCS(hd[2].header,naxis=2).all_world2pix([[x,y]],0)[0]
            col,row=[h["1CRV4P"],h["2CRV4P"]]+xy
            rec=dict(number=n,sector=sector,bkjd=q[1]+(6 if sector==14 else 9)*q[0],
                     col=col,row=row,sha256=digest(file))
            if col<45 or col>2092 or row<1 or row>2048:
                yield dict(**rec,curve="off_silicon")
                continue
            good=(d["QUALITY"]==0)&np.isfinite(d["TIME"])
            good&=(np.isfinite(d["FLUX"]+d["FLUX_ERR"])&(d["FLUX_ERR"]>0)).all(axis=(1,2))
            t=d["TIME"][good]+2167.
            images=d["FLUX"][good].astype(float)
            err=np.median(d["FLUX_ERR"][good],axis=0).ravel()
            src=TESS/"data/raw/prf"
            tess.ROOT=ROOT;tess.RAW=RAW
            dst=RAW/"prf"
            name=f'cam{h["CAMERA"]}_ccd{h["CCD"]}'
            shutil.copytree(src/"start_s0004"/name,dst/"start_s0004"/name,dirs_exist_ok=True)
            shutil.copy(src/f"start_s0004_{name}.html",dst)
            prf,refs,_=tess.get_prf(h["CAMERA"],h["CCD"],sector,col,row)
            p=prf.locate(*xy,images.shape[1:]).ravel()/err
            ref=np.median(images,axis=0)
            dy,dx=np.gradient(ref)
            i,j=np.indices(ref.shape)
            a=np.stack([np.ones_like(ref),i,j,dx,dy]).reshape(5,-1).T/err[:,None]
            u=p-a@np.linalg.lstsq(a,p,rcond=None)[0]
            flux=(images-ref).reshape(len(t),-1)@(u/(u@p)/err)*1.e6/scale
            np.savez(WORK/"tess.npz",time=t,ppm=flux,center=c)
            yield dict(**rec,curve="projected_prf",prfs=" ".join(r["sha256"] for r in refs),
                       **test(t,flux,c,q))


if __name__=="__main__":
    write(OUT/"gaia_g.csv",[r for n in IDS for r in gaia(n)])
    write(OUT/"tess.csv",list(photometry()))
