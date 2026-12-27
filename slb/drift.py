"""Time-resolved excess images, calibrated with off-time stationary point sources."""
import numpy as np
from astropy.coordinates import SkyCoord
from scipy.optimize import least_squares
from .archive import CACHE,RESULTS,write,rows
from .movers import EVENTS,quarter,products
from .pixels import fits,mad,product,read,shape
from .scene import detector

WINDOWS = {5015667:(754.1835,.673),4751561:(879.64766,.648),
           1429653:(872.30,1.02),3936698:(838.49,.20),
           3833007:(837.56,.27),4138614:(840.57,.35),4347043:(842.03,.23)}


def slices(stamp,c,w):
    t = stamp.time-c
    use = abs(t)<max(1.5,2.5*w)
    u,y = t[use],stamp.matrix[use]
    base = np.column_stack([np.ones_like(u),u,u*u])
    side = abs(u)>.65*w
    h = shape(u,0,w)
    if min(np.sum(side & (u*s>0)) for s in (-1,1))<15:
        return
    diff = y-base@np.linalg.lstsq(base[side],y[side],rcond=None)[0]
    parts = []
    for k in range(3):
        ok = (h>0)&(u>=w*(k/3-.5))&(u<w*((k+1)/3-.5))
        if ok.sum()<max(2.,.6*w/(3*.0204336)):
            return
        parts.append(h[ok]@diff[ok]/(h[ok]@h[ok]))
    return np.stack(parts)


def resolve(info,data,c,w):
    stamp = read(info,cadence=data["cadence"])
    prf,wcs,_ = detector(info,stamp,"linear")
    n = info["number"]
    target = stamp.ax+np.nanmedian(stamp.pos[abs(stamp.time-c)<w],axis=0)
    if n in (4751561,5015667):
        scene = next(rows(RESULTS/str(n)/"scene.csv"))
        target = np.array([float(scene[k]) for k in ("target_x","target_y")])
    actual = slices(stamp,c,w)
    off = [slices(stamp,t,w) for t in np.linspace(stamp.time[0],stamp.time[-1],201) if abs(t-c)>4.]
    off = np.array([a for a in off if a is not None])
    assert len(off)>=40 and actual is not None
    bias = np.median(off,axis=0)
    off -= bias
    actual -= bias
    err = mad(off)
    norm = prf(target)[:,0]
    rows_out = []
    points = []
    artificial = []
    for k,image in enumerate(actual):
        sigma = err[k]
        def resid(delta,y):
            model = prf(target+delta)[:,0]/sigma
            scale = max(0.,model@(y/sigma))/max(model@model,1.e-12)
            return model*scale-y/sigma
        def point(y):
            return least_squares(resid,[0.,0.],args=(y,),bounds=(-2.5,2.5),ftol=1.e-5).x
        scale = max(0.,(image/sigma)@(norm/sigma))/np.sum((norm/sigma)**2)
        test = off[:,k]+scale*norm
        p = point(image)
        points.append(p)
        artificial.append(np.stack([point(x) for x in test]))
        flat = np.column_stack([np.ones(len(norm)),stamp.xy])/sigma[:,None]
        plane = image/sigma-flat@np.linalg.lstsq(flat,image/sigma,rcond=None)[0]
        at = resid(np.zeros(2),image)
        rows_out.append(dict(number=n,section=info["section"],bkjd=c,width=w,third=k+1,
           hot_x=stamp.xy[image.argmax(),0],hot_y=stamp.xy[image.argmax(),1],
           dx=p[0],dy=p[1],fixed_ppm=scale,point_loss=at@at,plane_loss=plane@plane,
           zero_loss=np.sum((image/sigma)**2),pixels=len(image)))
    delta = np.linalg.norm(points[-1]-points[0])
    sim = np.linalg.norm(artificial[-1]-artificial[0],axis=1)
    for row in rows_out:
        row.update(displacement_px=delta,stationary_q95=np.quantile(sim,.95),
                   rank=(1+np.sum(sim>=delta))/(1+len(sim)),trials=len(sim))
    np.savez(CACHE/f"images_{n}.npz",xy=stamp.xy,stamp=stamp.keep,excess=actual,
             target=target,prf=norm,error=err,points=target+points)
    return rows_out


def plot(data):
    from .figures import plt,finish,INK,TEAL,MUTED,RED
    fig = plt.figure(figsize=(10.6,8.3))
    fig.text(.04,.945,"Does the extra light move?",fontsize=21,weight="bold")
    fig.text(.04,.902,"Each row shows a Kepler pulse in three time bins. Crosses mark the target location.",fontsize=11,color=MUTED)
    grid = fig.add_gridspec(4,3,left=.25,right=.68,top=.825,bottom=.167,wspace=.035,hspace=.18)
    for i,(n,name) in enumerate([(3936698,"C/2007 Q3 field"),(1429653,"Literature comparison"),
                                (4751561,"Extended search"),(5015667,"Primary search")]):
        q = [r for r in data if r["number"]==n]
        z = np.load(CACHE/f"images_{n}.npz")
        lim = np.max(abs(z["excess"]))
        for j,label in enumerate(("Early","Middle","Late")):
            ax = fig.add_subplot(grid[i,j])
            a = np.full(z["stamp"].shape,np.nan)
            a[z["stamp"]] = z["excess"][j]
            ax.imshow(a,cmap="RdBu_r",vmin=-lim,vmax=lim,origin="lower",interpolation="nearest")
            for lw,col in [(3.4,"white"),(1.35,INK)]:
                ax.plot(*z["target"],"+",ms=9,mew=lw,color=col)
            ax.set_facecolor("#EDF2F5")
            for spine in ax.spines.values():
                spine.set_visible(False)
            ax.set_xticks([])
            ax.set_yticks([])
            if not i:
                ax.set_title(label,loc="center",pad=9)
        y = np.mean(grid[i,1].get_position(fig).intervaly)
        fig.text(.04,y+.025,f"KIC {n}",weight="bold",fontsize=12)
        fig.text(.04,y-.005,name,color=MUTED,fontsize=9)
        fig.text(.04,y-.034,f"Q{q[0]['section']}   ·   {q[0]['width']*24:.1f} hours",color=MUTED)
        fig.text(.71,y+.025,f"Shift     {q[0]['displacement_px']:.3f} px",weight="bold",fontsize=11)
        fig.text(.71,y-.003,f"Stationary 95th percentile     {q[0]['stationary_q95']:.3f} px",color=MUTED)
        point,plane = [sum(r[k] for r in q) for k in ("point_loss","plane_loss")]
        fig.text(.71,y-.033,f"Point / plane loss     {point:.0f} / {plane:.0f}",color=TEAL if point<plane else RED)
    fig.text(.04,.108,"Red and blue show positive and negative residuals. The color scale is fixed within each row.",color=MUTED)
    fig.text(.04,.081,"Shift compares fitted positions in the first and last thirds. Off-time injections estimate scatter for a stationary point.",color=MUTED)
    fig.text(.04,.054,"Lower loss favors a fixed stellar image or a spatial gradient. The test can miss unresolved blends and slow motion.",color=MUTED)
    fig.savefig(RESULTS/"motion.png",bbox_inches="tight",dpi=150)
    finish(fig,RESULTS/"motion.pdf")


def main():
    data,drift,sky,blank = [],[],{},[]
    for job in products(set(EVENTS)):
        n = job[0]
        s,c = EVENTS[n]
        info,lc = quarter(job,s)
        sky[n] = SkyCoord(info["image_ra"],info["image_dec"],unit="deg")
        if n in WINDOWS:
            h = resolve(info,lc,*WINDOWS[n])
            data.extend(h)
            print(n,*(round(h[0][k],3) for k in ("displacement_px","stationary_q95","rank")),
                  *[round(sum(q[k] for q in h)) for k in ("point_loss","plane_loss","zero_loss")],flush=True)
        if s==9:
            with fits.open(product(info),memmap=False) as hd:
                t = hd[1].data["TIME"]-886.968
                within = abs(t)<.15
                flank = (abs(t)>.6)&(abs(t)<1.)
                flags = hd[1].data["QUALITY"]
                amp = hd[1].data["FLUX_BKG"][:,(hd[2].data&2)>0].mean(axis=1)
                blank.append(dict(number=n,channel=info["channel"],samples=sum(within),
                            manual=sum(within&((flags&256)!=0)),valid=sum(abs(lc["time"]-886.968)<.15),
                            background_eps=np.nanmedian(amp[within])-np.nanmedian(amp[flank])))
    for a,b,dt in [(1429653,4751561,879.688-872.332),(4751561,6870049,886.968-879.688),
                   (1429653,6870049,886.968-872.332)]:
        rate = sky[a].separation(sky[b]).arcsec/(dt*24.)
        drift.append(dict(first=a,last=b,elapsed_d=dt,rate_arcsec_h=rate,
                     over_4751561_px=rate*24*WINDOWS[4751561][1]/3.98))
    write(RESULTS/"drift_test.csv",data)
    write(RESULTS/"track.csv",drift)
    write(RESULTS/"background.csv",blank)
    plot(data)
    print(drift)


if __name__=="__main__":
    main()
