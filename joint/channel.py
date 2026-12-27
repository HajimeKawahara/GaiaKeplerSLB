"""Fixed-time detector controls at the primary and exploratory eclipse windows."""
import csv
import gzip
import tarfile
from collections import defaultdict
import numpy as np
from slb.pulse import light
from .inputs import IDS,PRI,DUR,RESULTS,WORK,OUT,contents,write
from .dips import CANDIDATES
from .measurements import series
from slb.pixels import CAD


def read(n,s):
    info,path=contents(n)[0][s]
    with tarfile.open(path) as f:
        p=next(x for x in f if x.name.endswith(info["product"]))
        curve,meta=light.extract(f.extractfile(p),dict(mission="Kepler",number=n),0)
        assert meta["section"]==s
        return curve


def moving(y,a):
    x=np.arange(len(y))
    total=np.r_[0,np.nancumsum(y)]
    count=np.r_[0,np.isfinite(y).cumsum()]
    def avg(l,r):
        i=np.clip(x+l,0,len(y));j=np.clip(x+r,0,len(y))
        return (total[j]-total[i])/np.where(count[j]-count[i]>.6*(r-l),count[j]-count[i],np.nan)
    b=a//2
    return avg(-b,a-b)-.5*(avg(-b-a,-b)+avg(a-b,2*a-b))


def run(n,s,controls):
    meta,d=series(n)[s]
    idx=d["cadence"]
    rng=np.arange(idx[0],idx[-1]+1)
    t=np.interp(rng,idx[np.isfinite(d["time"])],d["time"][np.isfinite(d["time"])])
    group=sorted(set(controls)-{n})
    maps=[];bits=[]
    for q in [n]+group:
        v=d if n==q else read(q,s)
        i=v['cadence']-rng[0]
        good=(i>=0)&(i<len(t))
        flags=np.full(len(t),np.nan)
        flags[i[good]]=(v["flags"][good]&(8192|128))>0
        bits.append(flags)
        y=np.full((2,len(t)),np.nan)
        for j,b in enumerate(("pdc","sap")):
            ok=good&np.isfinite(v[b])&((v["flags"]&~(8192|128))==0)
            if ok.sum()<200:continue
            y[j,i[ok]]=(v[b][ok]/np.median(v[b][ok])-1)*1.e6
        maps.append(y)
    values=np.array(maps)
    flagged=np.nanmean(bits[1:],axis=0)
    # Preserve only the detector-level time series for a separate
    # sensitivity fit. The target never contributes to this screen.
    np.savez(WORK/f"{n}_{s}_particles.npz",time=t,rate=flagged,controls=len(group))
    records=[]
    for sec,c,w,sign in [(a,b,DUR[n],1) for a,b in PRI[n]]+[(a,b,x,-1) for a,b,x in CANDIDATES[n]]:
        if sec!=s:continue
        inevent=abs(t-c)<w/2
        baseline=(abs(t-c)>1.7*w)&(abs(t-c)<15.)
        r=dict(number=n,quarter=s,bkjd=c,sign=sign,channel=meta["channel"],controls=len(group),
               cosmic=np.mean(flagged[inevent]),typical=np.median(flagged[baseline]),
               max_cosmic=np.max(flagged[inevent]),max_time=t[inevent][np.argmax(flagged[inevent])])
        i=np.argmin(abs(t-c))
        for j,b in enumerate(("pdc","sap")):
            h=np.array([moving(y,round(w/CAD)) for y in values[:,j]])*sign
            bad=np.sum(np.isfinite(h),axis=1)<200
            h[bad]=0.
            center=np.nanmedian(h,axis=1,keepdims=True)
            sigma=1.4826*np.nanmedian(abs(h-center),axis=1)
            use=(~bad)&(sigma>0)
            z=np.full_like(h,np.nan)
            z[use]=(h-center)[use]/sigma[use,None]
            other=z[1:]
            valid=(np.isfinite(other).sum(axis=0)>.4*len(other))
            mid=np.full(len(t),np.nan)
            mid[valid]=np.nanmedian(other[:,valid],axis=0)
            sel=valid&baseline
            data=dict(stars=sum(np.isfinite(other[:,i])),target=z[0,i],median=mid[i],
                      rank=np.mean(mid[sel]>=mid[i]) if valid[i] and sel.any() else np.nan,
                      over4=np.sum(other[:,i]>=4),under4=np.sum(other[:,i]<=-4))
            r.update({b+"_"+k:v if np.isfinite(v) else None for k,v in data.items()})
            if j==0:
                np.savez(WORK/f"{n}_{int(c)}_channel.npz",time=t,cosmic=flagged,median=mid,
                         flux=values[0,j],other=other)
        print(n,s,c,r["controls"],round(r["cosmic"],3),round(r["typical"],3),r["pdc_stars"],
              r["pdc_median"],r["pdc_rank"],r["pdc_over4"],flush=True)
        records.append(r)
    return records


if __name__=="__main__":
    targets=[(n,(s,q[0]["channel"])) for n in IDS for s,q in contents(n)[0].items()]
    channels={k for n,k in targets}
    comparisons=defaultdict(list)
    with gzip.open(RESULTS/"products.csv.gz","rt") as f:
        for r in csv.DictReader(f):
            if r["status"]!="usable" or int(r["number"])>200000000:continue
            k=(int(r["section"]),int(r["channel"]))
            if k in channels:comparisons[k].append(int(r["number"]))
    write(OUT/"channel.csv",[r for n,k in targets for r in run(n,k[0],comparisons[k])])
