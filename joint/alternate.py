"""Check the eclipse data reduction and the crowded Q9 aperture."""
import sys
import numpy as np
from scipy.special import logsumexp
from .inputs import IDS,WORK,OUT,write
from .eclipse import build,evaluate,score
from .combine import load,weights,quantile

OPTIONS={"short":dict(spacing=5.),"sap":dict(band="sap"),"flags":dict(allow=8192|128),
         "quiet":dict(quiet=True)}


def prepare(label):
    rows=[]
    for n in IDS:
        tab,mat,r=build(n,**OPTIONS[label])
        print(label,n,len(tab),sum(not a["success"] for a in r),flush=True)
        rows+=r
        np.savez(WORK/f"{n}_{label}_precision.npz",table=tab,precision=mat)
    write(OUT/f"noise_{label}.csv",rows)


def alternatives(n,a):
    q,z=a["q"],a["z"]
    pre=a["base"]+a["rv"]-a["proposal"]
    for label in ("base",*OPTIONS):
        if label=="base":v=a["stats"]
        else:
            with np.load(WORK/f"{n}_{label}_precision.npz") as f:
                v=evaluate(q,z,f["table"],f["precision"])
        lr=score(q,v)
        w=weights(pre+lr)
        g=np.bincount(a["group"],weights=w)
        c=q[:,1]+z[:,14]
        window={5015667:1232.14,4751561:1578.42,7190639:549.34}[n]
        stat=dict(number=n,variant=label,log_eclipse=logsumexp(pre+lr)-logsumexp(pre),
                  log_reverse=logsumexp(pre+score(q,v,-1))-logsumexp(pre),kish=1/(g@g),
                  max_group=g.max(),near=window,within_point3=w[abs(c-window)<.30].sum(),
                  gap=w[v[:,:,1].sum(axis=1)==0].sum())
        for key,x in [("twd",np.exp(q[:,10])),("m2",q[:,9]),("p",q[:,0])]:
            for percentile,u in zip((16,50,84,95),quantile(x,w,[.16,.5,.84,.95])):
                stat[key+str(percentile)]=u
        print(n,label,np.round([stat[k] for k in ("log_eclipse","log_reverse","within_point3","gap","kish","twd50","m250")],4),flush=True)
        if label=="quiet":
            np.savez(WORK/f"{n}_quiet_weights.npz",w=w,stats=v)
        yield stat


def header_fit(j):
    """Direct fit with the Q9 header prior, beyond the sparse pilot reweighting."""
    import emcee
    from .model import Model
    m=Model(4751561,threads=3)
    m.frac=(.5053,.065)
    m.start[[7,14]]=[.99,.57]
    seed=20261227+31*m.n+100+j
    np.random.seed(seed)
    sampler=emcee.EnsembleSampler(80,m.dims,m,vectorize=True,
        moves=[(emcee.moves.DEMove(),.65),(emcee.moves.DESnookerMove(),.1),
               (emcee.moves.StretchMove(a=1.55),.25)])
    start=sampler.run_mcmc(m.walkers(80,seed),8000,store=False)
    sampler.run_mcmc(start,1000,thin_by=60)
    chain=sampler.get_chain()
    assert np.isfinite(sampler.get_log_prob()).all()
    np.savez(WORK/f"4751561_header_{j}.npz",chain=chain,seed=seed)


def header_summary():
    from .model import Model
    from .diagnostics import rhat
    from .combine import relative_rv
    m=Model(4751561,threads=4)
    for name in ("long","header"):
        c=np.stack([np.load(WORK/f"{m.n}_{name}_{j}.npz")["chain"] for j in range(4)])
        q=m.parameters(c.reshape(-1,m.dims))[0]
        z=m.calc(q)
        w=weights(relative_rv(m.n,q))
        for key,x in (("period_d",q[:,0]),("fraction",q[:,14]),("mass_wd_msun",q[:,9]),
                      ("radius_primary_rsun",q[:,7]),("rv_k_kms",z[:,8]),("impact",z[:,11])):
            a=x.reshape(c.shape[:3])
            lo,mid,hi=quantile(x,w)
            yield dict(prior=name,parameter=key,p16=lo,p50=mid,p84=hi,
                       walkers=rhat(a.transpose(0,2,1).reshape(-1,a.shape[1])),
                       ensemble_means=rhat(a.mean(axis=2)))


def quiet_forecast():
    from .posterior import forecast,resample
    for n in IDS:
        with np.load(WORK/f"{n}_quiet_weights.npz") as f:
            i=resample(f["w"],65536,283+n)
        with np.load(WORK/f"{n}_refined_joint.npz") as f:
            windows,changes=forecast(n,f["q"][i],f["z"][i])
        yield windows,changes


if __name__=="__main__":
    if sys.argv[1:2]==["header"]:
        header_fit(int(sys.argv[2]))
    elif sys.argv[1:]==["crowding"]:
        write(OUT/"crowding.csv",list(header_summary()))
    elif sys.argv[1:]==["forecast"]:
        for name,blocks in zip(["windows","rv_forecast"],zip(*quiet_forecast())):
            write(OUT/f"{name}_quiet.csv",[row for block in blocks for row in block])
    elif len(sys.argv)>1:
        for label in sys.argv[1:]:prepare(label)
    else:
        write(OUT/"rear_checks.csv",[r for n in IDS for r in alternatives(n,load(n,"refined"))])
