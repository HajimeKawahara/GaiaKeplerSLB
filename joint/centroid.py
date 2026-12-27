"""Kepler implementation of the SLB5 and SLB6 difference-image experiment."""
import numpy as np
from astropy.time import Time
from scipy.optimize import least_squares
from .inputs import IDS,STARS,PRI,DUR,PEAK,OUT,WORK,digest,contents,neighbors,rows,write
from slb.pixels import read,CAD
from slb.scene import detector,scene
from scripts.pixels.inspect_prf_centroids import difference,windows,sky_matrix,template,NMOCK


def masks(t,c,w,stop=1.5):
    dt=(t-c)/w
    take=[abs(dt)<.5, (dt>=-1.5)&(dt<=-.5), (dt>=.5)&(dt<=stop)]
    for m,span in zip(take,(1,1,stop-.5)):
        if m.sum()<max(4,.8*w*span/CAD) or np.max(np.diff(t[m]))>3.2*CAD:
            return None
    return take


class Fitter:
    """Profile the flux and a plane over the actual telemetry mask."""
    def __init__(self,xy,prf,error,plane=True):
        self.prf,self.err=prf,error
        self.plane=np.c_[np.ones(len(xy)),xy-xy.mean(axis=0)]
        if not plane:self.plane=self.plane[:,:0]
        q=np.linalg.qr(self.plane/error[:,None])[0]
        self.proj=(np.eye(len(xy))-q@q.T)/error
        self.bounds=(xy.min(axis=0)-.45,xy.max(axis=0)+.45)
        self.grid=np.mgrid[0:xy[:,0].max()+.1:.5,0:xy[:,1].max()+.1:.5].reshape(2,-1).T
        g=self.proj@prf(self.grid)
        self.g=g/np.maximum(1.e-12,np.linalg.norm(g,axis=0))

    def fit(self,y,start):
        b=self.proj@y
        def solve(pos):
            p=self.prf(pos).ravel()
            h=self.proj@p
            u=1/np.maximum(h@h,1e-24)
            a=max(0.,h@b*u)
            return a,np.sqrt(u),b-a*h,a*p
        seeds=[start,self.grid[np.argmax(b@self.g)]]
        opt=min((least_squares(lambda v:solve(v)[2],np.clip(v,*self.bounds),
                               bounds=self.bounds,ftol=1.e-10) for v in seeds),key=lambda f:f.cost)
        a,da,r,image=solve(opt.x)
        image+=self.plane@np.linalg.lstsq(self.plane/self.err[:,None],(y-image)/self.err,rcond=None)[0]
        edge=np.any(np.minimum(opt.x-self.bounds[0],self.bounds[1]-opt.x)<.10)
        return opt.x,a,da,r@r,image,bool(edge),bool(opt.success)


def field(n,wcs,c):
    years=Time(c+2454833.,format='jd',scale='tdb').jyear-2017.5
    sources=[]
    for r in rows(neighbors(n)):
        if not r["phot_g_mean_mag"]:
            continue
        d=float(r["dec"])
        a=float(r["ra"])+years*float(r["pmra"] or 0)/(3.6e6*np.cos(np.radians(d)))
        d+=years*float(r["pmdec"] or 0)/3.6e6
        sources.append((r["source_id"],a,d,float(r["phot_g_mean_mag"])))
    sources.sort(key=lambda x:x[0]!=STARS[n]["source_id"])
    assert sources[0][0]==STARS[n]["source_id"]
    p=wcs.all_world2pix([r[1:3] for r in sources],0)
    g=np.array([r[3] for r in sources])
    keep=np.linalg.norm(p-p[0],axis=1)<5.7
    return p[keep],10**(-.4*(g[keep]-g[0])),np.array([z[0] for z in sources])[keep]


def event(n,s,c,w,peak):
    info=contents(n)[0][s][0]
    st=read(info)
    prf,wcs,path=detector(info,st,"linear")
    xy,light,ids=field(n,wcs,c)
    fit,pos,_,_=scene(st,c,w,prf,xy,light)
    t=st.time
    scale=st.raw[st.body].sum()*1e-6
    cube=st.raw+st.matrix*scale
    noise=np.median(st.errors,axis=0)*scale
    ref=cube[abs(t-c)>w].mean(axis=0)
    fitter=Fitter(st.xy,prf,noise)
    refxy,amp,_,_,refmodel,boundary,ok=fitter.fit(ref,xy[0])
    assert ok and not boundary
    J=sky_matrix(wcs,refxy)
    displaced=refxy+[.55,-.35]
    recovery=np.linalg.norm(J@(fitter.fit(2*prf(displaced).ravel(),refxy)[0]-displaced))
    assert recovery<.02
    # Q15 ends in a five-day gap. Truncate all right segments to the same span.
    stop=.78 if (n,s)==(7190639,15) else 1.5
    m=masks(t,c,w,stop)
    assert m is not None
    nf=np.sqrt(sum(k/take.sum() for k,take in zip([1.,.25,.25],m)))
    seed=100*n+s
    valid=[v for v in t[::int(.05/CAD)] if abs(v-c)>3*w and masks(t,v,w,stop) is not None]
    assert len(valid)>=NMOCK
    trials=np.random.default_rng(seed).choice(valid,NMOCK,replace=False)
    meta=dict(number=n,quarter=s,center=c,width=w,peak=peak,seed=seed,
              strict=windows(t,c,w,CAD) is not None,complete=stop>1.,right_stop=stop,
              inside=m[0].sum(),left=m[1].sum(),right=m[2].sum(),available=len(valid),
              pixels=len(noise),ref_x=refxy[0],ref_y=refxy[1],ref_flux=amp,
              target_x=pos[0,0],target_y=pos[0,1],target_fraction=fit["target_fraction"],
              nearest=fit["nearest_px"],coord_error_arcsec=recovery,
              tpf=st.file,tpf_sha256=st.sha256,prf=path.name,prf_sha256=digest(path))
    records=[]; checks=[]
    for mode in ("reference","field"):
        center,signal=(refxy,amp) if mode=="reference" else (pos[0],fit["estimated_flux"])
        source=prf(center).ravel()*signal*abs(peak)*1.e-6
        def contrast(t0,inject):
            k=masks(t,t0,w,stop)
            if mode=="reference":
                image=difference(cube,k)
                if inject:
                    image+=source*difference(template(t,t0,w),k)
                return image
            # Project a local linear drift and pointing terms out of the two side windows.
            use=k[0]|k[1]|k[2]
            d=t[use]-t0
            h=template(t[use],t0,w)
            motion=st.pos[use]
            motion=np.where(np.isfinite(motion),motion,np.nanmedian(motion,axis=0))
            x=np.c_[np.ones(len(d)),d,motion-np.median(motion,axis=0)]
            coeff=h-x@np.linalg.lstsq(x,h,rcond=None)[0]
            return (coeff@cube[use])/(coeff@h)+(source if inject else 0.)
        image=contrast(c,False)
        v,a,err,loss,model,b,success=fitter.fit(image,center)
        observed=J@(v-center)
        mocks=[]
        for t0 in trials:
            p,_,_,_,_,e,valid_fit=fitter.fit(contrast(t0,True),center)
            u=J@(p-center)
            mocks.append(u)
            checks.append(dict(number=n,quarter=s,mode=mode,bkjd=t0,east=u[0],north=u[1],
                              boundary=e,success=valid_fit))
        med=np.median(mocks,axis=0)
        radii=np.linalg.norm(mocks-med,axis=1)
        dist=np.linalg.norm(observed-med)
        profile=prf(pos)
        projected=fitter.proj@profile
        y=fitter.proj@image
        improvement=np.maximum(projected.T@y,0.)**2/np.maximum(np.sum(projected**2,axis=0),1.e-20)
        j=1+improvement[1:].argmax()
        rec=dict(**meta,mode=mode,event_x=v[0],event_y=v[1],east=observed[0],north=observed[1],
                 offset_arcsec=np.linalg.norm(observed),mock_east=med[0],mock_north=med[1],
                 radius=dist,q95=np.quantile(radii,.95),tail=(1+sum(radii>=dist))/(NMOCK+1),
                 failed=sum(not r["success"] for r in checks[-NMOCK:]),
                 boundaries=sum(r["boundary"] for r in checks[-NMOCK:]),
                 success=success,boundary=b,fraction_ppm=a/signal*1e6,
                 formal_snr=a/err/nf if mode=="reference" else None,
                 reduced_chi2=loss/nf**2/(len(st.xy)-6) if mode=="reference" else None,
                 best_neighbor=ids[j],neighbor_distance=np.linalg.norm(J@(pos[j]-pos[0])),
                 delta_loss=(improvement[0]-improvement[j])/nf**2 if mode=="reference" else None)
        records.append(rec)
        np.savez(WORK/f"{n}_{s}_{mode}.npz",xy=st.xy,ref=ref,ref_model=refmodel,prf=prf(center),
                 center=center,observed=v,difference=image,fit=model,positions=pos,J=J,
                 neighbors=light,body=st.body,sky=observed,mocks=mocks)
        print(n,s,mode,*[round(float(rec[k]),3) for k in ("offset_arcsec","q95","tail","fraction_ppm","boundaries")],flush=True)
    return records,checks


if __name__=="__main__":
    events=[]; trials=[]
    for n in IDS:
        for s,c in PRI[n]:
            r,h=event(n,s,c,DUR[n],PEAK[n])
            events+=r;trials+=h
    write(OUT/"pixels.csv",events)
    write(OUT/"injections.csv",trials)
