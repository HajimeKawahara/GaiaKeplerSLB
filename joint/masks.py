"""Repeat the spatial calibration on the actual relative cadence pattern."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from .centroid import Fitter,masks,field,template,sky_matrix,scene,detector,read
from .inputs import IDS,PRI,PEAK,DUR,OUT,WORK,contents,write


def aligned(st,c,w,s):
    t=st.time
    select=masks(t,c,w,.78 if s==15 else 1.5)
    a=np.argmin(abs(t-c))
    idx=st.cadence
    assert np.all(np.diff(idx)>0)
    offsets=[idx[m]-idx[a] for m in select]
    samples=[]
    for i in np.flatnonzero((abs(t-c)>3*w)&(t>t[0]+1.5*w)&(t<t[-1]+1.5*w)):
        segments=[]
        for v in offsets:
            want=idx[i]+v
            j=np.searchsorted(idx,want).clip(0,len(t)-1)
            segments.append(j[idx[j]==want])
        if all(len(k)>=.85*len(h) for k,h in zip(segments,offsets)):
            samples.append((c+t[i]-t[a],segments))
    return [np.flatnonzero(x) for x in select],samples


def calibrate(args):
    n,s,c=args
    return compare(n,s,c)


def fitted(args):
    n,s,c=args
    from .model import predict
    # Keep the survey masks fixed while changing the profile, amplitude and
    # phase to those inferred from the common orbit. Use undiluted flux.
    with np.load(OUT/f"{n}.npz") as f:q=f["q"][::8]
    x=np.linspace(-1.6,1.6,1601)
    a=np.median(predict(q,c+x,1,1).sum(axis=2)/q[:,14,None],axis=0)
    return compare(n,s,c,(x,a))


def compare(n,s,c,shape=None):
    w=DUR[n]
    info=contents(n)[0][s][0]
    st=read(info)
    prf,wcs,_=detector(info,st,"linear")
    xy,light,_=field(n,wcs,c)
    fit,pos,_,_=scene(st,c,w,prf,xy,light)
    scale=st.raw[st.body].sum()*1.e-6
    cube=st.raw+st.matrix*scale
    noise=np.median(st.errors,axis=0)*scale
    planar=Fitter(st.xy,prf,noise)
    simple=Fitter(st.xy,prf,noise,False)
    ref=planar.fit(cube[abs(st.time-c)>w].mean(axis=0),xy[0])
    J=sky_matrix(wcs,ref[0])
    real,valid=aligned(st,c,w,s)
    rng=np.random.default_rng(n*31+s)
    trials=[valid[i] for i in rng.choice(len(valid),min(1023,len(valid)),replace=False)]
    records=[]
    for mode in (("reference","field","no_plane") if shape is None else ("field","no_plane")):
        raw=mode=="reference"
        center,amp=ref[:2] if raw else (pos[0],fit["estimated_flux"])
        fitter=simple if mode=="no_plane" else planar
        peak=PEAK[n] if shape is None else shape[1].max()
        signal=prf(center).ravel()*amp*peak*1.e-6
        def position(t0,seg,inject=True):
            rows=np.concatenate(seg)
            d=st.time[rows]-t0
            h=template(st.time[rows],t0,w) if shape is None else np.interp(d,*shape)/peak
            if raw:
                u=np.concatenate([np.full(len(v),k/len(v)) for v,k in zip(seg,(1.,-.5,-.5))])
            else:
                p=st.pos[rows]
                p=np.where(np.isfinite(p),p,np.nanmedian(p,axis=0))
                a=np.c_[d**0,d,p-p.mean(axis=0)]
                u=h-a@np.linalg.lstsq(a,h,rcond=None)[0]
                u/=u@h
            image=u@cube[rows]+(signal*(u@h) if inject else 0.)
            v,a,_,_,_,edge,ok=fitter.fit(image,center)
            return np.r_[J@(v-center),edge,ok]
        obs=position(c,real,False)
        fake=np.array([position(t,seg) for t,seg in trials])
        med=np.median(fake[:,:2],axis=0)
        radii=np.linalg.norm(fake[:,:2]-med,axis=1)
        r=np.linalg.norm(obs[:2]-med)
        # Spread half-overlapping placements over calendar time as a leverage check.
        days=np.array([t for t,_ in trials])
        blocks=np.floor((days-days.min())/(3*w)).astype(int)
        exceed=radii>=r
        count=np.bincount(blocks)
        hit=np.bincount(blocks,weights=exceed)
        omit=(1+sum(exceed)-hit)/(1+len(days)-count)
        row=dict(number=n,quarter=s,mode=mode,available=len(valid),trials=len(days),
                 blocks=len(set(blocks)),east=obs[0],north=obs[1],radius=r,q95=np.percentile(radii,95),
                 tail=(1+sum(exceed))/(1+len(days)),drop_min=omit.min(),drop_max=omit.max(),
                 boundary=int(fake[:,2].sum()),failed=int(len(days)-fake[:,3].sum()),
                 min_kept=min(sum(map(len,k)) for _,k in trials)/sum(map(len,real)))
        assert obs[3] and not obs[2]
        records.append(row)
        if shape is None:
            np.savez(WORK/f"{n}_{s}_{mode}_aligned.npz",times=days,mocks=fake,obs=obs)
        else:
            row.update(peak_ppm=peak,center=c)
        print(n,s,mode,len(days),np.round([r,row['q95'],row['tail']],3),flush=True)
    return records


if __name__=="__main__":
    import sys
    test,name=(fitted,"fitted_masks") if sys.argv[1:]==["fitted"] else (calibrate,"aligned")
    with ProcessPoolExecutor(5) as p:
        write(OUT/(name+".csv"),[r for a in p.map(test,[(n,s,c) for n in IDS for s,c in PRI[n]]) for r in a])
