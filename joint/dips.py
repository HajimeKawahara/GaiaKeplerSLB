"""Exploratory follow-up of local peaks in the rear-conjunction scan."""
import numpy as np
from scipy.linalg import cho_solve,cho_factor
from .inputs import WORK,OUT,IDS,write,rows,contents
from .centroid import read,detector,scene,field,Fitter,sky_matrix
from .measurements import flux,series
from slb.pixels import CAD

CANDIDATES={5015667:[(13,1232.14,.56)],
            4751561:[(4,422.02,.73),(17,1578.42,.73)],
            7190639:[(6,549.34,.96),(12,1160.9257,.96),(6,550.86,.96),(12,1162.4457,.96)]}


def local(n,s,c,dur,band,half,allow):
    # Refit a quadratic locally with fixed quarter noise terms. For SAP
    # compare apparent depths directly, prior to any aperture correction.
    noise=next(r for r in rows(OUT/"noise.csv") if int(r["number"])==n and int(r["quarter"])==s)
    t,y,e=flux(series(n)[s][1],band,allow)
    use=abs(t-c)<half
    t,y,e=t[use]-c,y[use],e[use]
    y-=np.median(y)
    h=np.clip((dur/2-abs(t))/CAD+.5,0,1)
    count=[np.sum(t<-.5*dur),np.sum(abs(t)<.5*dur),np.sum(t>.5*dur)]
    info=dict(number=n,quarter=s,bkjd=c,duration=dur,band=band,half=half,
              allowed=allow,left=count[0],inside=count[1],right=count[2],coverage=h.sum()*CAD/dur)
    if min(count)<5:return info
    sw,sr,tau=[float(noise[key]) for key in ("white","red","tau")]
    if n==4751561 and band=="sap":
        f=float(noise["scale"])*float(series(n)[s][0]['crowding'])
        sw*=f;sr*=f
    C=np.diag(e**2+sw**2)+sr**2*np.exp(-abs(t[:,None]-t)/tau)
    a=np.c_[t**0,t,t*t,-h]
    b=cho_solve(cho_factor(C),a)
    cov=np.linalg.inv(a.T@b)
    coeff=cov@(b.T@y)
    err=np.sqrt(cov[-1,-1])
    return dict(**info,depth=coeff[-1],sigma=err,z=coeff[-1]/err)


def pixel(n,s,c,w):
    info=contents(n)[0][s][0]
    st=read(info)
    assert st.time.min()<=c<=st.time.max()
    prf,wcs,path=detector(info,st,"linear")
    xy,light,ids=field(n,wcs,c)
    fit,pos,_,_=scene(st,c,w,prf,xy,light)
    scale=st.raw[st.body].sum()*1.e-6
    cube=st.matrix*scale
    noise=np.median(st.errors,axis=0)*scale
    finder=Fitter(st.xy,prf,noise)
    J=sky_matrix(wcs,pos[0])
    profile=finder.proj@prf(pos)
    def estimate(t0,signal):
        use=abs(st.time-t0)<1.5*w
        t=st.time[use]-t0
        h=np.clip((.5*w-abs(t))/CAD+.5,0.,1.)
        p=st.pos[use]
        p=np.where(np.isfinite(p),p,np.nanmedian(p,axis=0))
        a=np.c_[np.ones(len(t)),t,p-p.mean(axis=0)]
        u=h-a@np.linalg.lstsq(a,h,rcond=None)[0]
        u/=u@h
        img=-u@cube[use]+signal
        score=(finder.proj@img)@profile/np.linalg.norm(profile,axis=0).clip(min=1e-12)/np.linalg.norm(u)
        loc,_,_,_,model,edge,ok=finder.fit(img,pos[0])
        return J@(loc-pos[0]),score,img,model,edge,ok
    x=st.time-c
    coverage=[np.sum((abs(x)<1.5*w)&m) for m in (x<-.5*w,abs(x)<=.5*w,x>.5*w)]
    row=dict(number=n,quarter=s,bkjd=c,duration=w,left=coverage[0],inside=coverage[1],
             right=coverage[2],file=st.file,sha256=st.sha256,prf=path.name)
    if min(coverage)<.5*w/CAD:return row
    v,z,img,model,edge,ok=estimate(c,0.)
    # Low S/N and post-selection make these consistency diagnostics only.
    fixed=finder.proj@prf(pos[0]).ravel()
    amp=max(0.,fixed@(finder.proj@img)/(fixed@fixed))
    if amp==0:return dict(**row,z=z[0],depth=0.)
    signal=amp*prf(pos[0]).ravel()
    rng=np.random.default_rng(int(1.e3*c))
    trials=[]
    for t in rng.permutation(st.time):
        if abs(t-c)<3*w:continue
        x=st.time-t
        if min(np.sum((abs(x)<1.5*w)&m) for m in (x<-.5*w,abs(x)<=.5*w,x>.5*w))<.7*w/CAD:continue
        trials.append(estimate(t,signal)[0])
        if len(trials)==67:break
    r=np.linalg.norm(trials,axis=1)
    dist=np.linalg.norm(v)
    j=1+z[1:].argmax()
    np.savez(WORK/f"{n}_{s}_dip_{int(c)}.npz",xy=st.xy,center=pos[0],image=img,
             fit=model,prf=signal,mocks=trials,shift=v,positions=pos,J=J)
    return dict(**row,depth=1.e6*amp/fit["estimated_flux"],z=z[0],best_neighbor=ids[j],
                best_z=z[j],east=v[0],north=v[1],offset=dist,edge=edge,ok=ok,
                trials=len(r),q95=np.percentile(r,95),tail=(1+sum(r>=dist))/(1+len(r)))


if __name__=="__main__":
    items=[];records=[]
    for n in IDS:
        for s,c,w in CANDIDATES[n]:
            r=pixel(n,s,c,w)
            records.append(r)
            localdata=[local(n,s,c,w,b,h,allow) for b in ("pdc","sap") for h in (2.,3.,4.)
                       for allow in (0,128|8192)]
            items+=localdata
            print(n,s,c,"pixel",*[r.get(k) for k in ("z","offset","tail")],
                  "phot",np.round([v.get("z",np.nan) for v in localdata],2),flush=True)
    write(OUT/"dips.csv",items)
    write(OUT/"dip_pixels.csv",records)
