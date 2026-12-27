"""Resolve narrow, widely separated eclipse likelihood peaks by conditional resampling.

In each group, one state is a draw from the pre-eclipse proposal target.
The others come from a known mixture density conditional on the unaltered
coordinates. Given this unordered set, the probability of each member
being the original draw is proportional to target / mixture. Averaging
over that label keeps the proposal target invariant and reduces variance.
The velocity and eclipse factors are applied after this averaging.
"""
import sys
import numpy as np
from scipy.special import logsumexp
from .inputs import WORK
from .model import Model
from .combine import relative_rv,rv_integral,weights,quantile
from .eclipse import evaluate,score

# These are numerical proposal knots from reconnaissance, never timing priors.
# A pair specifies the two rear conjunctions one period apart.
KNOTS={
 5015667:[(1232.14,None),(1129.49,None),(1252.57,None),(1216.32,None),(1268.,None)],
 4751561:[(1578.42,422.02),(1578.42,None),(None,422.02),(1519.25,None),
          (1519.24,355.06),(1553.30,372.22),(1562.70,390.82),(1509.95,None),
          (1472.73,None),(1562.68,None),(1553.30,None),(None,372.22),(1407.84,None)],
 7190639:[(549.34,None),(550.86,None),(539.86,None),(542.70,None),(556.58,None)]}
BASE={5015667:(-.035,.09),4751561:(.084,.078),7190639:(.140,.015)}


def centre(period,t0,k,t):
    # Invert the geometric delay for the centre of a *proposal* in e cos w.
    y=np.pi*((t-t0)/period-.5)
    x=y/2
    for _ in range(3):
        s=np.sqrt(1-x*x)
        x-=(np.arcsin(x)+x*s-y)/(2*s)
    return x*np.sqrt(1-k*k)


def normal(x,m,s):
    return np.exp(-.5*((x-m)/s)**2)/s


def candidates(n,v,rng,reps):
    change_period=n==4751561
    modes=KNOTS[n]
    broad,sd=BASE[n]
    prob=np.r_[.44,.28,np.full(len(modes)-1,.28/(len(modes)-1))]
    ix=rng.choice(len(prob),size=(len(v),reps),p=prob)
    x=np.repeat(v[:,None,:],reps+1,axis=1)
    p,t0,h,k=[x[:,:,j] for j in range(4)]
    def parameters(j):
        if not j:
            return 1172.,14.,broad,sd
        near,prev=modes[j-1]
        m,s=(near-prev,.23) if near and prev else (1172.,14.)
        return m,s,centre(p,t0,k,near if near else prev+p),.18*np.pi/(2*p)
    if change_period:
        for j in range(len(prob)):
            m,s,_,_=parameters(j)
            p[:,1:][ix==j]=rng.normal(m,s,size=np.count_nonzero(ix==j))
    z=rng.normal(size=ix.shape)
    for j in range(len(prob)):
        _,_,a,b=parameters(j)
        if j: a,b=a[:,1:],b[:,1:]
        h[:,1:]=np.where(ix==j,a+b*z,h[:,1:])
    density=np.zeros_like(p)
    for j,f in enumerate(prob):
        mu,s,a,b=parameters(j)
        density+=f*normal(h,a,b)*(normal(p,mu,s) if change_period else 1.)
    assert np.min(density)>0 and np.all(x[:,0]==v)
    return x.reshape(-1,v.shape[1]),np.log(density)


def refine(n,reps=7):
    m=Model(n,threads=7)
    rng=np.random.default_rng(3281+n)
    chains=np.stack([np.load(WORK/f"{n}_long_{j}.npz")["chain"] for j in range(4)])
    seed=chains.reshape(-1,m.dims)
    with np.load(WORK/f"{n}_precision.npz") as f:tab,mat=f["table"],f["precision"]
    records=[]
    for k,v in enumerate(np.array_split(seed,32)):
        x,ld=candidates(n,v,rng,reps)
        ok=((x>m.lower[:m.dims]) & (x<m.upper[:m.dims])).all(axis=1)&(x[:,2]**2+x[:,3]**2<.57**2)
        x[~ok]=v[0]
        q,z,lp=m.terms(x)
        lp+=z[:,0]+np.logaddexp(z[:,1],z[:,2])+z[:,3]
        lp[~ok]=-np.inf
        cond=lp.reshape(ld.shape)-ld
        # Each group has total weight one, even if no alternative had support.
        base=(cond-logsumexp(cond,axis=1)[:,None]).ravel()
        assert np.all(np.isfinite(base[::reps+1]))
        # Negligible proposal members never need a spectrum integral.
        take=base>-45
        rec=dict(q=q[take],z=z[take],base=base[take],group=(k*len(v)+np.arange(len(base))//(reps+1))[take])
        q,z=rec["q"],rec["z"]
        rec["stats"]=evaluate(q,z,tab,mat,6)
        if n==7190639:
            rec["rv"]=rv_integral(q,m.rv)
            rec["proposal"]=rec["rv"]
        else:
            rec["rv"]=relative_rv(n,q)
            rec["proposal"]=np.zeros(len(q))
        records.append(rec)
        if k%8==0:print(n,k,len(q),flush=True)
    r={k:np.concatenate([v[k] for v in records]) for k in records[0]}
    del records
    q,z=r["q"],r["z"]
    b=np.exp(r["base"])
    np.testing.assert_allclose(np.bincount(r["group"],weights=b),1.,atol=1.e-10)
    pre=r["base"]+r["rv"]-r["proposal"]
    lw=pre+score(q,r["stats"])
    w=weights(lw)
    grouped=np.bincount(r["group"],weights=w)
    print(n,len(w),round(1/(grouped@grouped)),grouped.max(),grouped.reshape(4,-1).sum(axis=1),
          "ln L ratio",logsumexp(lw)-logsumexp(pre),
          "reversed",logsumexp(pre+score(q,r["stats"],-1))-logsumexp(pre),flush=True)
    print(n,quantile(q[:,0],w),quantile(q[:,9],w),quantile(np.exp(q[:,10]),w),
          "identity",[(j,(np.average(q[:,j],weights=b)-np.mean(seed[:,j]))/np.std(seed[:,j]))
                      for j in (0,2,4,9,10)],flush=True)
    path=WORK/f"{n}_refined_joint.npz"
    tmp=path.with_suffix(".tmp.npz")
    np.savez(tmp,**r,shape=chains.shape[:3],reps=reps,logw=lw,w=w)
    tmp.replace(path)


if __name__=="__main__":
    refine(int(sys.argv[1]))
