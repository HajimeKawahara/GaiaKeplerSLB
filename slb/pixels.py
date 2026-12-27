"""Fixed-time tests on calibrated Kepler and K2 pixel stamps."""
from types import SimpleNamespace
import numpy as np
from astropy.io import fits
from .archive import DATA, PREVIOUS, digest, mast

CAD = .0204336
ROLLING = (1 << 17) | (1 << 18)


def product(info):
    n = str(info["number"]).zfill(9)
    file = info["product"].replace("_llc.fits", "_lpd-targ.fits.gz")
    if info["mission"]=="Kepler":
        path = f"kepler/target_pixel_files/{n[:4]}/{n}/{file}"
    else:
        path = f"k2/target_pixel_files/c{info['section']}/{n[:4]}00000/{n[4:6]}000/{file}"
    old = PREVIOUS / "kepler_light/archive" / path
    return old if old.exists() else mast(path)


def read(info, allow=0, cadence=None):
    path = product(info)
    with fits.open(path,memmap=False) as hd:
        h = hd[1].header
        assert hd[0].header["KEPLERID"]==int(info["number"])
        key = "QUARTER" if info["mission"]=="Kepler" else "CAMPAIGN"
        assert hd[0].header[key]==int(info["section"])
        assert (h["BJDREFI"],h["BJDREFF"],h["TIMESYS"].strip())==(2454833,0.,"TDB")
        d = hd[1].data
        time = d["TIME"].astype(float)
        q = d["QUALITY"].astype(np.int64)
        good = ((q & ~allow)==0) & np.isfinite(time)
        if cadence is not None:
            good &= np.isin(d["CADENCENO"],cadence)
        mask = hd[2].data
        selected = (mask & 1)!=0
        f = d["FLUX"].astype(float)
        e = d["FLUX_ERR"].astype(float)
        finite = np.isfinite(f+e) & (e>0)
        include = selected & (finite[good].mean(axis=0)>.95)
        use = good & finite[:,include].all(axis=1)
        dx,dy = (np.array(d["POS_CORR"+k][use],float) for k in "12")
        ax = np.array([hd[2].header["CRPIX"+k]-1 for k in "12"])
        aperture = (mask[include]&2)>0
        assert np.all(include[(mask&2)>0]) and aperture.any()
        x,y = np.nonzero(include)[::-1]
        values = f[use][:,include]
        ref = np.median(values,axis=0)
        total = ref[aperture].sum()
        profile = np.maximum(ref,0.)
        profile /= profile[aperture].sum()
        return SimpleNamespace(file=path.name,sha256=digest(path),time=time[use],
              cadence=d["CADENCENO"][use].astype(int),flags=q[use],keep=include,
              matrix=(values-ref)*1.e6/total, errors=e[use][:,include]*1.e6/total,
              response=profile,body=aperture,xy=np.column_stack((x,y)),ax=ax,
              pos=np.column_stack((dx,dy)),raw=ref)


def shape(t, c, w):
    v = 1.-(2*(t-c)/w)**2
    return np.where(v>0.,.4+.6*np.sqrt(v.clip(min=0)),0.)


def measure(s,c,w,motion=False,half=None):
    """Fit a signed pulse after projecting out the local quadratic and optional pointing."""
    half = half or max(1.5,2.5*w)
    sl = np.arange(*np.searchsorted(s.time,(c-half,c+half)))
    if motion:
        sl = sl[np.isfinite(s.pos[sl]).all(axis=1)]
    dt = s.time[sl]-c
    h = shape(dt,0,w)
    sides = [np.sum(dt*a>w/2) for a in (-1,1)]
    cover = np.sum(h>0)*CAD/w
    if min(sides)<7 or cover<.67:
        return
    model = np.column_stack((np.ones_like(dt),dt/half,(dt/half)**2))
    if motion:
        pos = s.pos[sl]
        x,y = (pos-pos.mean(axis=0)).T
        model = np.column_stack((model,x,y,x*x,y*y,x*y))
    r = h-model@np.linalg.lstsq(model,h,rcond=1e-8)[0]
    norm = r@r
    if norm<.08*(h@h):
        return
    u = r/norm
    amp = u@s.matrix[sl]
    sigma = np.sqrt((u*u)@(s.errors[sl]**2))
    return SimpleNamespace(amp=amp,err=sigma,norm=norm,cover=cover,
                           left=sides[0],right=sides[1],efficiency=norm/(h@h))


def mad(a):
    return 1.4826*np.median(np.abs(a-np.median(a,axis=0)),axis=0)


def check(s,c,w,motion=False,period=None,trials=161):
    """Use same-part comparison centers and inject the aperture profile at the measured height."""
    row = dict(product=s.file,sha256=s.sha256,aperture=s.body.sum(),stamp=len(s.body))
    t = measure(s,c,w,motion)
    if t is None:
        return dict(row,status="sparse"), None
    controls = []
    for center in np.linspace(s.time[0],s.time[-1],trials):
        dt = center-c
        if period:
            dt -= np.rint(dt/period)*period
        exclusion = max(1.5,2.5*w)+w/2
        if abs(dt)<(min(exclusion,max(w,.3*period)) if period else exclusion):
            continue
        z = measure(s,center,w,motion)
        if z:
            controls.append(z.amp*np.sqrt(z.norm/t.norm))
    row.update(coverage=t.cover,left=t.left,right=t.right,efficiency=t.efficiency,
               comparisons=len(controls))
    if len(controls)<20:
        return dict(row,status="few_controls"), None
    ctrl = np.array(controls)
    bias = np.median(ctrl,axis=0)
    ctrl -= bias
    image = t.amp-bias
    noise = np.maximum(mad(ctrl), t.err)
    body = s.body.astype(float)
    p = s.response*body
    xy = (s.xy-p@s.xy)*body[:,None]
    operators = dict(profile=p/(p@p),sum=body,halo=1.-body,
                     mx=xy[:,0],my=xy[:,1],wide=np.ones(len(p)))
    for key, op in operators.items():
        if not np.any(op):
            continue
        amp = image@op
        err = max(mad(ctrl@op),np.linalg.norm(t.err*op))
        row.update({key+"_ppm":amp,key+"_err":err,key+"_z":amp/err})
    # The first moments are centered on the empirical aperture profile.
    # Adding a flux change there has zero first moment. The centroid denominator changes.
    amp = row["sum_ppm"]
    inj = ctrl+amp*s.response
    radii = np.linalg.norm(inj@xy,axis=1)/np.maximum(1.e-8,abs(inj@body))
    if abs(row["sum_z"])>=2.:
        dx,dy = image@xy/amp
        offset = np.hypot(dx,dy)
        row.update(dx=dx,dy=dy,offset_px=offset,q95_px=np.quantile(radii,.95),
                   offset_tail=(1+np.sum(radii>=offset))/(1+len(radii)))
    row.update(status="measured",profile_x=(p@s.xy)[0],profile_y=(p@s.xy)[1],
               wcs_x=s.ax[0],wcs_y=s.ax[1])
    return row, (image,noise,ctrl,inj)


def motion_slices(s,c,w,bins=5):
    """Measure drift of the positive residual across a stamp, including halo pixels."""
    dt = s.time-c
    valid = (abs(dt)<max(1.5,2.5*w)) & (abs(dt)>.65*w)
    if min(np.sum(valid & (dt*a>0)) for a in (-1,1))<7:
        return []
    fit = np.column_stack((np.ones_like(dt),dt,dt**2))
    diff = s.matrix-fit@np.linalg.lstsq(fit[valid],s.matrix[valid],rcond=None)[0]
    out = []
    for a,b in zip(*[np.linspace(-.5*w,.5*w,bins+1)[j:] for j in (0,1)]):
        m = (dt>=a)&(dt<b)
        if m.sum()<2:
            continue
        f = diff[m].mean(axis=0)
        err = np.linalg.norm(s.errors[m],axis=0)/m.sum()
        z = f/err
        weights = np.maximum(f,0.)
        x,y = weights@s.xy/max(weights.sum(),1.e-12)
        out.append(dict(bkjd=s.time[m].mean(),samples=m.sum(),x=x,y=y,
                        sum_ppm=f.sum(),max_z=z.max(),hot_x=s.xy[z.argmax(),0],
                        hot_y=s.xy[z.argmax(),1]))
    return out
