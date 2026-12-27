"""Importance update on each joint draw, preserving the full covariance."""
import argparse
import numpy as np
from scipy.special import logsumexp
from .inputs import IDS,WORK
from .model import Model,predict
from .measurements import velocities
from .eclipse import evaluate,score
from .spectra import velocity_factor,prepare,GAMMA,_weights


def weights(logw):
    return np.exp(logw-logsumexp(logw))


def quantile(x,w,p=(.16,.50,.84)):
    i=np.argsort(x)
    y=w[i].cumsum()
    return np.interp(p,(y-.5*w[i])/y[-1],x[i])


def logmean(x):
    return logsumexp(x)-np.log(len(x))


def rv_integral(q,rv,sign=1):
    """Integrate constant offset and half-normal jitter out of transit RVs."""
    t,y,e=rv[:,:3].T
    y=y-sign*predict(q,t,threads=4)
    x,h=np.polynomial.legendre.leggauss(24)
    jitter=10*(x+1)
    w=1/(jitter[:,None]**2+e**2)
    inv=1/w.sum(axis=1)
    offset=.5*(np.log(w).sum(axis=1)+np.log(inv)-(jitter/2)**2)+np.log(h)
    v=y-y.mean(axis=1,keepdims=True)
    return logsumexp(offset-.5*((v*v)@w.T-(v@w.T)**2*inv),axis=1)


def relative_rv(n,q,strict=False):
    if n!=7190639:
        a=velocity_factor(n,q,strict,threads=4)
        return a[:,0]+a[:,3]
    # Use velocity information from the spectra in place of all Gaia
    # velocities in a separate fit. Keep the independent ground visit.
    t,ab,_=prepare(n,strict)
    tg,obs,err,g,_=velocities(n)[-1]
    assert g==1
    v=predict(q,np.r_[t,tg],threads=4)
    r=_weights.rvs(v,ab.sum(axis=1),GAMMA,obs,err,4)
    assert np.isfinite(r).all()
    return r[:,0]+r[:,3]


def load(n,tag="base"):
    return dict(np.load(WORK/f"{n}_{tag}_joint.npz"))


def combine(n,tag="base",stride=1):
    opts={"base":{},"narrow":dict(half=1.75),"other":dict(alternate=True),
          "flags":dict(allow=128|8192),"no15":dict(omit=(15,))}
    m=Model(n,threads=4,**opts[tag])
    chains=[]
    for j in range(4 if tag=="base" else 2):
        with np.load(WORK/f"{n}_{tag}_{j}.npz") as f:
            chains.append(f['chain'][::stride])
    shape=np.shape(chains)[:3]
    x=np.array(chains).reshape(-1,m.dims)
    q,z,prior=m.terms(x)
    assert np.isfinite(prior).all()
    with np.load(WORK/f"{n}_precision.npz") as f:
        stats=evaluate(q,z,f["table"],f["precision"])
    rear=score(q,stats)
    rv=rv_integral(q,m.rv) if len(m.rv) else relative_rv(n,q)
    proposal=rv if len(m.rv) else np.zeros(len(x))
    extras={}
    if tag=="base":
        extras["strict"]=relative_rv(n,q,True)
        if len(m.rv):
            extras["spectral"]=relative_rv(n,q)
            extras["clean"]=rv_integral(q,m.rv[m.rv[:,-1]==0])
    pre=rv-proposal
    logw=pre+rear
    w=weights(logw)
    print(n,tag,shape,"Kish",round(1/(w@w)),"max",w.max(),"ln LR",logmean(logw)-logmean(pre),
          "reverse",logmean(pre+score(q,stats,-1))-logmean(pre),flush=True)
    print("T,d,b2",*[np.round(quantile(a,w,(.05,.16,.5,.84,.95)),3)
                       for a in (np.exp(q[:,10]),1.e6*q[:,23]/(1+q[:,23]),z[:,15])],flush=True)
    print("rear times",np.round(quantile(q[:,1]+z[:,14],w),2),"sampled",
          np.mean(stats[:,:,2]>0,axis=0),"max score",np.max(rear),flush=True)
    assert np.isfinite(w).all() and np.isclose(w.sum(),1.)
    path=WORK/f"{n}_{tag}_joint.npz"
    temp=path.with_suffix(".tmp.npz")
    np.savez(temp,q=q,z=z,shape=shape,stats=stats,rv=rv,proposal=proposal,logw=logw,w=w,**extras)
    temp.replace(path)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--tag",default="base")
    p.add_argument("--stride",type=int,default=1)
    p.add_argument("--number",nargs="+",type=int,default=IDS)
    a=p.parse_args()
    for n in a.number:combine(n,a.tag,a.stride)
