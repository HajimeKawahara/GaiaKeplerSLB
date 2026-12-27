"""Tests of the spectroscopic prediction at a clock fixed without Gaia RVs."""
import numpy as np
from scipy.special import logsumexp
from .inputs import STARS,OUT,rows,epochs,write
from .spectra import CONTROL,reference,prepare,selected,sc,integrated,grid_likelihood,GAMMA
from .combine import quantile,weights


def timing_test(t,ab,v,seed,ns=16383):
    # Randomly reassign the expected shift of each two-day scan group.
    # Grouping is used for both the observed and the randomized statistic.
    b=sc.groups(t)
    visit=np.bincount(b,weights=v)/np.bincount(b)
    rng=np.random.default_rng(seed)
    shifts=np.tile(visit,(ns+1,1))
    shifts[1:]=rng.permuted(shifts[1:],axis=1)
    a=np.zeros(ns+1)
    # The final comparison uses the same full systemic grid as the orbital fit.
    for i in range(0,ns+1,128):
        s=shifts[i:i+128,b]
        l,_=grid_likelihood(s,ab,0.,0.)
        a[i:i+len(s)]=logsumexp(l,axis=-1)
    return np.sum(a>=a[0]),len(a),np.mean(a>=a[0])


def run(n):
    sid=STARS[n]["source_id"] if n in STARS else "2133138010555585024"
    status={int(r["transit_id"]):int(r["rv_invalid_reason"]) for r in rows(epochs(sid,"EPOCH_PARAMETERS_RVS_SINGLE"))}
    tests=[];bins=[]
    for strict in (False,True):
        t,lines,scale=prepare(n,strict)
        reason=np.array([status[idx] for idx in selected(n,strict)[3]])
        hasrv=reason==0
        f,k=reference(n,t)
        full=np.ones(len(t),bool)
        configurations=[("strict" if strict else "all",full,[0,1,2])]
        if not strict:
            configurations+=[("valid",hasrv,[0,1,2]),("no_valid_rv",~hasrv,[0,1,2])]
            configurations+=[(f"line{i+1}",full,[i]) for i in range(3)]
            configurations+=[(f"drop{i+1}",full,[j for j in range(3) if i!=j]) for i in range(3)]
        for label,take,idx in configurations:
            if take.sum()<4:continue
            ab=lines[:,idx].sum(axis=1)[:,take]
            amp=np.r_[-k,0,k,np.arange(-35.,35.01,.25)]
            v=amp[:,None]*f[take]
            a,_=grid_likelihood(v,ab,0.,0.)
            ll=logsumexp(a,axis=1)
            p=weights(ll[3:])
            lo,mid,hi=quantile(amp[3:],p)
            hit=count=rank=""
            if label in ("all","strict"):
                hit,count,rank=timing_test(t[take],ab,k*f[take],371*n+int(strict))
            tests.append(dict(number=n,sample=label,visits=sum(take),valid=sum(hasrv[take]),
                         outlier_bit=sum((reason[take]&512)!=0),missing_bit=sum((reason[take]&2048)!=0),predicted_k=k,
                         k16=lo,k50=mid,k84=hi,log_pred_constant=ll[2]-ll[1],
                         log_pred_reversed=ll[2]-ll[0],beat=hit,permutations=count,rank=rank))
            print(n,label,sum(take),np.round([lo,mid,hi,ll[2]-ll[1]],2),rank,flush=True)
        if strict:continue
        # Coadds sorted by the predicted velocity, with the line amplitude
        # and absolute velocity refit independently in each bin.
        for j,i in enumerate(np.array_split(np.argsort(f),5)):
            a,b=lines[:,:,i].sum(axis=(1,2))
            take=abs(sc.V)<=300
            p=weights(integrated(a[take],b[take]))
            low,med,high=quantile(sc.V[take],p)
            bins.append(dict(number=n,bin=j+1,visits=len(i),valid=sum(hasrv[i]),
                         mean_relative=np.average(k*f[i],weights=lines[1,:,i,sc.MAXV].sum(axis=-1)),
                         v16=low,v50=med,v84=high))
    return tests,bins


def predictive(n,a):
    """Average over the Kepler + AL posterior after removing velocity information."""
    from .spectra import _weights,data
    from .measurements import velocities
    from .model import predict
    from .combine import rv_integral
    from .posterior import resample
    w=weights(a["logw"]-a["rv"])
    ix=resample(w,32768,n+17)
    q=a["q"][ix]
    group=np.bincount(a["group"],weights=w)
    for kind in (["direct","clean"] if n==7190639 else [])+["spectra","strict_spectra"]:
        likelihoods=[]
        direct=kind in ("direct","clean")
        if direct:
            rv=velocities(n)
            if kind=="clean":rv=rv[rv[:,4]==0]
        else:
            t,ab,y,e=data(n,kind=="strict_spectra")
            if n==7190639:
                gt,y,e=velocities(n)[-1,:3]
                t=np.r_[t,gt]
            v=predict(q,t)
        for sign in (1,0,-1):
            if direct:ll=rv_integral(q,rv,sign)
            else:
                z=_weights.rvs(v*sign,ab,GAMMA,y,e,4)
                ll=z[:,0]+z[:,3]
            likelihoods.append(logsumexp(ll))
        pos,flat,rev=likelihoods
        yield dict(number=n,kind=kind,log_pred_constant=pos-flat,log_pred_reversed=pos-rev,
                   input_group_kish=1/(group@group),input_max_group=group.max(),
                   exposures=len(rv) if direct else len(t))


if __name__=="__main__":
    tests=[];bins=[]
    for n in (7190639,CONTROL):
        a,b=run(n)
        tests+=a;bins+=b
    write(OUT/"rv_checks.csv",tests)
    write(OUT/"coadds.csv",bins)
