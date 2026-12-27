"""Localize an excess with Kepler detector response functions and a Gaia field model."""
import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.interpolate import RectBivariateSpline,LinearNDInterpolator
from scipy.optimize import least_squares
from .archive import DATA,RESULTS,mast,rows,write,digest
from .visits import Visits
from .pixels import read,product,check
from .orbits import CAT
from .catalog import TAP


def field_path(sid):
    dest = DATA/"targets"/sid/"neighbors.csv"
    if not dest.exists():
        circle = {"2053253616018994304":"293.138496,40.129800,0.005",
                  "2053227910631778816":"293.2122793,39.824323,0.0055"}[sid]
        query = ("SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr4.gaia_source "
                 f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{circle}))")
        response = requests.post(TAP,data=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query),timeout=90)
        response.raise_for_status()
        assert response.content.startswith(b"source_id,") and sid in response.text
        dest.parent.mkdir(parents=True,exist_ok=True)
        dest.write_bytes(response.content)
    return dest


def detector(info,stamp,mode):
    with fits.open(product(info),memmap=False) as hd:
        h = hd[0].header
        name = f"kplr{h['MODULE']:02d}.{h['OUTPUT']}_2011265_prf.fits"
        c = hd[2].header
        pos = stamp.ax+[c['CRVAL1P'],c['CRVAL2P']]
        wcs = WCS(c,naxis=2)
    path = mast("kepler/fpc/prf/"+name)
    with fits.open(path) as fs:
        assert len(fs)==6 and all(b.verify_checksum()==1 for b in fs[1:])
        centers = np.array([[b.header['CRVAL1P'],b.header['CRVAL2P']] for b in fs[1:]])
        images = np.stack([b.data for b in fs[1:]])
        step = float(fs[1].header['CDELT1P'])
    dist = np.linalg.norm(centers-pos,axis=1)
    if mode=="linear":
        weights = LinearNDInterpolator(centers,np.eye(5))(pos)[0]
    else:
        weights = 1./np.maximum(.01,dist)
    assert np.isfinite(weights).all()
    z = np.average(images,axis=0,weights=weights)
    grid = (np.arange(z.shape[0])-.5*(z.shape[0]-1))*step
    interp = RectBivariateSpline(grid,grid,z/(z.sum()*step**2))
    def prf(xy):
        dx,dy = (stamp.xy[:,None,:]-np.atleast_2d(xy)[None,:,:]).transpose(2,0,1)
        p = interp.ev(dy,dx)
        return np.where(np.maximum(abs(dy),abs(dx))<grid[-1],p.clip(min=0),0)
    return prf,wcs,path


def field(sid,wcs,c):
    years = Time(2454833.+c,format="jd",scale="tdb").jyear-2017.5
    sources = []
    for r in rows(field_path(sid)):
        if not r["phot_g_mean_mag"]:
            continue
        dec = float(r["dec"])
        ra = float(r["ra"])+years*float(r["pmra"] or 0)/(3.6e6*np.cos(np.radians(dec)))
        dec += years*float(r["pmdec"] or 0)/3.6e6
        sources.append((r["source_id"],ra,dec,float(r["phot_g_mean_mag"])))
    sources.sort(key=lambda u:u[0]!=sid)
    assert sources[0][0]==sid
    xy = wcs.all_world2pix([q[1:3] for q in sources],0)
    g = np.array([q[3] for q in sources])
    return xy,10**(-.4*(g-g[0]))


def scene(stamp,c,w,prf,xy,light):
    dt = stamp.time-c
    outside = (abs(dt)<2.5*w)&(abs(dt)>.65*w)
    bg = np.median(stamp.matrix[outside],axis=0)
    image = stamp.raw+bg*1.e-6*stamp.raw[stamp.body].sum()
    total = image[stamp.body].sum()
    xy = xy+np.median(stamp.pos[outside],axis=0)
    sigma = np.hypot(12.,.04*image)
    def residual(x):
        model = prf(xy+x[:2])@x[2:]*total
        return np.r_[(image-model)/sigma,(x[3:]/x[2]-light[1:])/(.4*light[1:]),x[:2]/.15]
    fit = least_squares(residual,np.r_[0.,0.,light],bounds=(np.r_[-.5,-.5,.1,np.zeros(len(xy)-1)],np.inf))
    x = fit.x
    positions = xy+x[:2]
    response = prf(positions)
    target = response[:,0]*x[2]*total
    model = response@x[2:]*total
    r = dict(aperture_fraction=response[stamp.body,0].sum(),estimated_flux=x[2]*total,
             target_fraction=target[stamp.body].sum()/total,registration_x=x[0],registration_y=x[1],
             image_rms=np.sqrt(np.mean((model-image)**2)),fit_loss=fit.fun@fit.fun,
             nearest_px=min(np.linalg.norm(xy[1:]-xy[0],axis=1)))
    return r,positions,image,model


def localize(stamp,c,w,prf,positions,corrected,trials=401):
    row,(excess,sigma,ctrl,_) = check(stamp,c,w,corrected,trials=trials)
    # Compare fixed sources, a floating point source and injections at the target.
    target = positions[0]
    def model(xy,image):
        h = prf(xy)/sigma[:,None]
        denom = (h*h).sum(axis=0)
        scale = np.maximum(0,(image/sigma)@h)/np.maximum(1.e-16,denom)
        return scale,h*scale-image[:,None]/sigma[:,None]
    scale,err = model(positions,excess)
    loss = (err*err).sum(axis=0)
    j = np.argmin(loss[1:])+1
    def offset(x):
        def fit(d):
            return model(target+d,x)[1][:,0]
        return least_squares(fit,[0.,0.],bounds=(-1.5,1.5),ftol=1.e-6).x
    d = offset(excess)
    inj = ctrl+prf(target)[:,0]*scale[0]
    sizes = np.linalg.norm(np.array([offset(x) for x in inj]),axis=1)
    preferred = target+d
    rec = dict(corrected=corrected,n=len(excess),target_loss=loss[0],nearest_loss=loss[j],
               offset_x=d[0],offset_y=d[1],offset=np.linalg.norm(d),
               injection_95=np.quantile(sizes,.95),injections=len(sizes),target_x=target[0],target_y=target[1],
               fixed_ppm=scale[0],sum_ppm=row["sum_ppm"],profile_z=row["profile_z"],
               measured_x=preferred[0],measured_y=preferred[1])
    return rec,excess,prf(target)[:,0]*scale[0]


def analyze(n,s,c,w):
    v = Visits(n)
    info = v.info[s][0]
    sid = next(r["source_id"] for r in rows(CAT/"matches.csv") if int(r["number"])==n)
    stamp = read(info,cadence=v.curves[s]["cadence"])
    out = []
    for mode in ("linear","inverse"):
        prf,wcs,path = detector(info,stamp,mode)
        xy,light = field(sid,wcs,c)
        fit,positions,_,_ = scene(stamp,c,w,prf,xy,light)
        for corr in (False,True):
            result,_,_ = localize(stamp,c,w,prf,positions,corr)
            ratio = result["fixed_ppm"]/(fit["target_fraction"]/fit["aperture_fraction"])
            out.append(dict(number=n,section=s,bkjd=c,width=w,mode=mode,crowdsap=info["crowding"],
                         prf_file=path.name,prf_sha256=digest(path),tpf_sha256=stamp.sha256,
                         template_ppm=ratio,**fit,**result))
    write(RESULTS/str(n)/"scene.csv",out)
    for q in out:
        print(n,q["mode"],q["corrected"],*(round(q[k],3) for k in ("target_fraction","estimated_flux",
              "offset","injection_95","target_loss","nearest_loss","template_ppm")),flush=True)


if __name__=="__main__":
    analyze(5015667,8,754.1835,.673)
    analyze(4751561,9,879.6476,.644)
