"""A common Ca II amplitude, systemic velocity and the predicted Keplerian shifts."""
from functools import lru_cache
import numpy as np
from scipy.special import ndtr,logsumexp
from .inputs import IDS, STARS, WORK, RESULTS, OUT, rows, write, epochs
from .measurements import bk,velocities
from .model import predict,Model
import _weights
from slb.astrometry import ep
from scripts.search.selection6 import gaia_rvs as sp,rvs_score as sc

CONTROL=12254688
GAMMA=np.arange(-300.,301.,2.)


@lru_cache(None)
def selected(n,strict=False):
    sid="2133138010555585024" if n==CONTROL else STARS[n]["source_id"]
    a=sp.read(epochs(sid,"EPOCH_SPECTRUM_RVS"),[sid])
    a.sort("obs_time_rv")
    assert len(set(a["transit_id"]))==len(a)
    t=bk(np.asarray(a["obs_time_rv"]))
    y,e=[np.ma.asarray(a[k],dtype=float).filled(np.nan) for k in ("flux","flux_error")]
    use=np.sum(np.isfinite(y+e)&(e>0.),axis=1)>850
    use&=(np.asarray(a["normalisation_method"])==3)&~np.asarray(a["is_contaminated"],bool)&np.isfinite(t)
    if strict:
        use&=(np.asarray(a["deblended_ccds"])==0)&(np.asarray(a["combined_ccds"])>=2)
    return t[use],y[use],e[use],np.array(a["transit_id"])[use]


@lru_cache(None)
def prepare(n,strict=False):
    t,y,e,_=selected(n,strict)
    ab,_,_=sc.prepare(y,e)
    # The pipeline interpolation correlates the spectral bins. Estimate a
    # scalar variance inflation from off-line velocity shifts in each sample.
    off=abs(sc.V)>350.
    z=sc.strength(ab.sum(axis=1))[:,off]
    scale=max(1.,np.mean(z*z))
    return t,ab/scale,scale


def data(n,strict=False,ground=True):
    t,ab,_=prepare(n,strict)
    if n==4751561 and ground:
        tg,obs,err,g,_=velocities(n)[0]
        assert g==1
        return np.r_[t,tg],ab.sum(axis=1),obs,err
    return t,ab.sum(axis=1),0.,0.


def integrated(a,b):
    """Log marginal likelihood for depth uniform on [0,1.2]."""
    s=np.sqrt(b)
    z=a/s
    u=1.2*s-z
    delta=np.where(z<0.,ndtr(z)-ndtr(-u),ndtr(u)-ndtr(-z))
    return z*z/2+np.log(np.maximum(delta,1.e-300)*np.sqrt(2*np.pi)/(1.2*s))


def grid_likelihood(v,ab,y,e,gamma=GAMMA):
    a,b=sc.values(ab,v[...,None,:ab.shape[1]]+gamma[:,None]).sum(axis=-1)
    prior=np.zeros_like(a)
    if e:prior=-.5*((v[...,None,-1]+gamma-y)/e)**2
    return integrated(a,b),prior


def velocity_factor(n,q,strict=False,threads=3,ground=True):
    t,ab,y,e=data(n,strict,ground)
    v=predict(q,t,threads=threads)
    r=_weights.rvs(v,ab,GAMMA,y,e,threads)
    assert np.isfinite(r).all()
    return r


def draw_gamma(n,q,seed):
    if n==7190639:return q[:,20]
    t,ab,y,e=data(n)
    prng=np.random.default_rng(seed)
    samples=[]
    for sub in np.array_split(q,1+len(q)//128):
        a,b=grid_likelihood(predict(sub,t),ab,y,e)
        p=np.exp(a+b-logsumexp(a+b,axis=-1)[:,None])
        samples.append(GAMMA[np.sum(np.cumsum(p,axis=1)<prng.random((len(sub),1)),axis=1)])
    return np.concatenate(samples)


def reference(n,t):
    if n in (7190639,CONTROL):
        r=next(s for s in rows(RESULTS/"astrometry_checks.csv") if s["number"]==str(n))
        p,e,w,tp,k=[float(r["clock"+x]) for x in ("","_e","_w_rad","_tp","_dark_k")]
        return ep.rv([p,1.,e,w,tp,0.],t),k
    m=Model(n)
    x=np.load(WORK/f"{n}_base_0.npz")["chain"]
    q,z,_=m.terms(np.median(x,axis=(0,1)))
    return predict(q,t)[0]/z[0,8],z[0,8]


def check(n,strict,ground):
    t,ab,y,e=data(n,strict,ground)
    times,lines,scale=prepare(n,strict)
    h,k=reference(n,t)
    ks=np.r_[0.,k,-k,np.arange(-50.,50.1,.5)]
    vel=ks[:,None]*h
    a,b=grid_likelihood(vel,ab,y,e)
    ll=logsumexp(a+b,axis=1)-logsumexp(b,axis=1)
    # Compare the direct Python integral and the batched interpolation.
    err=""
    if n in IDS[:2]:
        calc=_weights.rvs(vel,ab,GAMMA,y,e,2)
        expected=np.exp(a+b-logsumexp(a+b,axis=1)[:,None])
        err=np.max(abs(calc[:,0]-ll))
        np.testing.assert_allclose(calc[:,1],expected@GAMMA,rtol=1.e-7,atol=1.e-7)
        assert err<1.e-7
    np.savez(WORK/f"{n}_rvs_{int(strict)}_{int(ground)}.npz",ll=a+b,k=ks,gamma=GAMMA)
    p=np.exp(ll[3:]-logsumexp(ll[3:]))
    lo,mid,hi=np.interp([.16,.50,.84],p.cumsum()-.5*p,ks[3:])
    # Leverage of correlated groups, without LAMOST. Fixed orbit, constant or reversed.
    shift=vel[:3,:len(times),None].transpose(0,2,1)+GAMMA[:,None]
    individual=sc.values(ab,shift)
    groups=sc.groups(times)
    dif=[]
    for j in np.unique(groups):
        sub=individual[:,:,:,groups!=j].sum(axis=-1)
        s=logsumexp(integrated(*sub),axis=-1)
        dif.append(s[1]-s[0])
    g=GAMMA[np.argmax(a[1]+b[1])]
    line_z=[sc.one_score(x,h[:len(times)],k,g) for x in lines.transpose(1,0,2,3)]
    row=dict(number=n,strict=strict,lamost=ground,visits=len(times),scale=scale,groups=len(dif),
             k_expected=k,k16=lo,k50=mid,k84=hi,k_mode=ks[3+np.argmax(ll[3:])],
             gamma_mode=g,log_pred_constant=ll[1]-ll[0],log_pred_reversed=ll[1]-ll[2],
             min_drop_group_no_ground=min(dif),max_drop_group_no_ground=max(dif),
             line1=line_z[0],line2=line_z[1],line3=line_z[2],integral_error=err)
    print(n,strict,ground,len(times),np.round([lo,mid,hi,g,ll[1]-ll[0],ll[1]-ll[2]],2),flush=True)
    return row


if __name__=="__main__":
    write(OUT/"rvs.csv",[check(n,d,g) for n in (*IDS,CONTROL) for d in (False,True)
                         for g in ((False,True) if n==4751561 else (False,))])
