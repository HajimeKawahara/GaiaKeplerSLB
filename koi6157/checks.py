"""Other phases at the DR25 supplemental period and independent TESS coverage."""
import numpy as np
from astropy.io import fits
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from slb.archive import TESS, digest, write
from .data import KOI, D, FRONT, CAD, OUT, curves, box, series, vetting
from .photometry import controls, depths


def smooth(q, scale, mask_pulses, v):
    # A second-difference smoothing penalty, with 50% gain at period 'scale'
    # in the gapless case. This is a sensitivity check on the ALT warning.
    x,p,h = v
    t,y = series(q)
    if mask_pulses:
        m = np.all(abs(t[:,None]-FRONT)>1.8, axis=1)
        t,y = t[m], y[m]
    k = curves()[q]["CADENCENO"][np.searchsorted(curves()[q]["TIME"],t)].astype(int)
    k -= k.min()
    size = k.max()+1
    w, a = np.zeros((2,size))
    w[k] = abs((t-x+p/2)%p-p/2)>h/24
    a[k] = y
    diff = diags([1.,-2.,1.],[0,1,2], shape=(size-2,size))
    lhs = diags(w)+(2*np.sin(np.pi*CAD/scale))**-4*(diff.T@diff)
    return t, y-spsolve(lhs.tocsc(), w*a)[k]


def phase():
    x,p,h = vetting()
    n = round(p/.001)
    r = np.fft.fftfreq(n)*p
    ker = box(r,h/24)
    for scale in (1.,2.,3.5,5.,8.,12.):
        for masked in (False, True):
            t,y = np.hstack([smooth(q,scale,masked,(x,p,h)) for q in range(1,18)])
            index = np.rint((t-x)*n/p).astype(int)%n

            def corr(b,template):
                v = np.bincount(index,weights=b,minlength=n)
                return np.fft.irfft(np.fft.rfft(v)*np.fft.rfft(template),n=n)

            a = corr(y,ker)
            b = corr(np.ones_like(t),ker**2)
            ok = b>8*sum(ker**2)/n*p/CAD
            z = np.where(ok,a/np.sqrt(np.maximum(1.,b)),0.)
            z /= np.std(z[ok])
            yield dict(smoothing_d=scale, masked=masked, depth_ppm=-a[0]/b[0],
                       score=-z[0], strongest_positive_phase_d=r[z.argmax()],
                       positive_score=z.max(), strongest_negative_phase_d=r[z.argmin()])


def tess():
    files = sorted((TESS/"data/raw/lightcurves").glob("hlsp_qlp*s????-0000000158795331*.fits"))
    assert len(files)==9
    for file in files:
        with fits.open(file) as f:
            d, hdr = f[1].data, f[0].header
            band = "DET_FLUX" if "DET_FLUX" in d.names else "KSPSAP_FLUX"
            assert hdr["TICID"]==158795331 and f[1].header["BJDREFI"]==2457000
            use = (d["QUALITY"]==0)&np.isfinite(d["TIME"]+d[band])
            t = d["TIME"][use]+2167.
            y = d[band][use].astype(float)
        n = round((np.median(t)-KOI[0])/KOI[1])
        c = KOI[0]+n*KOI[1]
        cad = np.median(np.diff(t))
        row = dict(sector=hdr["SECTOR"], cycle=n, bkjd=c, closest_d=min(abs(t-c)),
                   band=band, file=file.name, sha256=digest(file))
        if row["closest_d"]<D/2:
            y = (y/np.median(y)-1)*1e6
            times = np.r_[c,controls(t,c,.5,cad)]
            a = np.concatenate([depths(t,y,r,D,.5,cad)[0] for r in np.array_split(times,20)])
            row.update(depth_ppm=a[0],noise_ppm=np.nanstd(a[1:],ddof=1))
        yield row


if __name__ == "__main__":
    write(OUT/"phases.csv",list(phase()))
    write(OUT/"tess.csv",list(tess()))
