"""Conservative UV consistency test, separate from the orbit likelihood."""
from functools import lru_cache
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from astropy.constants import h,R_sun,pc
from astropy.io.votable import parse_single_table
from .inputs import RAW,IDS,OUT,write,rows
from .measurements import spectra,wd,bands


def screen(n):
    # Read only the GCK portion of the VizieR response.
    lines=(RAW/str(n)/"ancillary.tsv").read_text().splitlines()
    i=next(i for i,x in enumerate(lines) if "NUVsn" in x and x.startswith("_r"))
    names=lines[i].split("\t")
    r=dict(zip(names,lines[i+3].split("\t")))
    assert len(r)==len(names)
    return dict(number=n,match=int(r["KIC"]),offset=float(r["_r"]),mag=float(r["NUVmag"]),
                sigma=float(r["e_NUVmag"]),snr=float(r["NUVsn"]))


@lru_cache(None)
def response(av):
    # CCM89 near-UV, Rv=3.1. A0 is used only as an approximate Av.
    r=parse_single_table(RAW/"NUV.xml").to_table()
    w=r["Wavelength"].quantity.to_value("m")
    tr=np.asarray(r["Transmission"])
    assert np.all(np.diff(w)>0)
    x=1.e-6/w
    assert np.min(x)>3.3 and np.max(x)<8
    u=np.maximum(0.,x-5.9)
    a=1.752-.316*x-.104/((x-4.67)**2+.341)-.04473*u*u-.009779*u**3
    b=-3.09+1.825*x+1.206/((x-4.62)**2+.263)+.2130*u*u+.1207*u**3
    filt=tr*10**(-.4*av*(a+b/3.1))
    count0=np.trapezoid(3631.e-26*tr/(h.value*w),w)
    grid=bands()
    logs=[]
    for g,wave,m in spectra("DA"):
        l=np.union1d(w,wave[(wave>=w[0])&(wave<=w[-1])])
        photon=4*np.pi*1.e-3*np.interp(l,w,filt)/(h.value*l)
        logs.append([np.trapezoid(photon*np.interp(l,wave,m[t]),l)/count0 for t in grid["temp"]])
    return RegularGridInterpolator((grid["logg"],grid["temp"]),np.log(logs))


def magnitude(m,t,pi,av):
    rw,g,*_=wd(m,t,1.,5800.)
    ratio=np.exp(response(av)((g,t)))*(rw*R_sun.value*pi/(1000*pc.value))**2
    return -2.5*np.log10(ratio)


def check(n,q):
    row=screen(n)
    if row["match"]!=n or row["offset"]>2.:
        yield dict(**row,use=False)
        return
    a0=float(next(rows(RAW/str(n)/"ap_xp.csv"))["azero_gspphot"])
    threshold=row["mag"]-2.5*np.log10(1+3./row["snr"])
    m=q[:,9];pi=q[:,11]
    for av in [0.,a0,2*a0]:
        mag=magnitude(m,np.exp(q[:,10]),pi,av)
        lower=np.full(len(q),3000.)
        upper=np.full(len(q),40000.)
        for _ in range(18):
            mid=(upper+lower)*.5
            ok=magnitude(m,mid,pi,av)>threshold
            lower[ok]=mid[ok];upper[~ok]=mid[~ok]
        limits=np.percentile(lower,[16,50,84])
        yield dict(**row,use=True,a0=a0,av=av,bright_limit=threshold,over=np.mean(mag<threshold),
                   t16=limits[0],t50=limits[1],t84=limits[2],
                   wd_mag_8500=np.median(magnitude(m,np.full(len(m),8500.),pi,av)))


if __name__=="__main__":
    values=[]
    for n in IDS:
        with np.load(OUT/f"{n}.npz") as f:
            values+=list(check(n,f["q"]))
    write(OUT/"uv.csv",values)
