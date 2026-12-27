"""Mixing of the independent ensembles and precision after the likelihood update."""
import numpy as np
from scipy.special import logsumexp,ndtri
from scipy.stats import rankdata
from .inputs import WORK,OUT,IDS,write
from .model import KEYS
from .combine import load,weights
from .posterior import resample
from .eclipse import score


def rhat(x):
    v=np.concatenate(np.split(x,2,axis=1),axis=0)
    def measure(a):
        b=ndtri((rankdata(a).reshape(a.shape)-.375)/(a.size+.25))
        return np.sqrt(1.-1./b.shape[1]+np.var(b.mean(axis=1),ddof=1)/np.mean(np.var(b,axis=1,ddof=1)))
    return max(measure(v),measure(np.abs(v-np.median(v))))


def mixing(n,tag):
    files=[np.load(WORK/f"{n}_{tag}_{i}.npz") for i in range(4)]
    x=np.stack([f["chain"] for f in files])
    accept=np.stack([f["acceptance"] for f in files])
    for j,name in enumerate(KEYS[:x.shape[-1]]):
        v=x[:,:,:,j]
        a=v.mean(axis=2)
        walkers=v.transpose(0,2,1).reshape(-1,v.shape[1])
        yield dict(number=n,stage=tag,key=name,mean=v.mean(),sd=v.std(),accept=accept.mean(),
                   split_walkers=rhat(walkers),split_ensemble_means=rhat(a),
                   mean_range=np.ptp(a.mean(axis=1))/v.std(),thin=int(files[0]['thin']),
                   burn=int(files[0]['burn']),kept=int(v.size),step_per_walker=int(v.shape[1]*files[0]["thin"]))
    for f in files:f.close()


def precision(n,a):
    w,q,z=a["w"],a["q"],a["z"]
    pre=a["base"]+a["rv"]-a["proposal"]
    g=a["group"]
    shape=a["shape"]
    groups=np.bincount(g,weights=w)
    trial=np.bincount(g,weights=weights(pre))
    ori=np.exp(z[:,1]-np.logaddexp(z[:,1],z[:,2]))
    def split(v):return v.reshape(shape).sum(axis=2)
    for j in range(4):
        i=(g//np.prod(shape[1:]))==j
        u=w[i]/w[i].sum()
        ss=resample(u,65536,n+10+j)
        r=dict(number=n,ensemble=j,posterior_fraction=w[i].sum(),max_fraction=groups.max(),
               group_kish=1/(groups@groups),log_rear=logsumexp(a["logw"][i])-logsumexp(pre[i]),
               reverse=logsumexp(pre[i]+score(q[i],a["stats"][i],-1))-logsumexp(pre[i]),
               p_inc_gt_90=u@ori[i])
        for k,x in [("period",q[i,0]),("m2",q[i,9]),("impact",z[i,11]),("temp",np.exp(q[i,10])),
                    ("K",z[i,8]),("epoch",q[i,1]),("rear",q[i,1]+z[i,14])]:
            r[k]=np.median(x[ss])
        yield r
    # Block errors use the influence function of each self-normalized mean,
    # retaining the correlations between proposals and between walkers.
    for k,x in [("period",q[:,0]),("m2",q[:,9]),("impact",z[:,11]),("temp",np.exp(q[:,10])),
                ("K",z[:,8]),("epoch",q[:,1]),("rear",q[:,1]+z[:,14])]:
        mu=w@x
        sd=np.sqrt(w@((x-mu)**2))
        infl=split(np.bincount(g,weights=w*(x-mu)))
        errors=[np.sqrt(len(v))*np.std(v,ddof=1) for v in
                 (infl.reshape(-1,b).sum(axis=1) for b in (25,50,100,200,500,1000))]
        se=max(errors)
        yield dict(number=n,ensemble="combined",parameter=k,mean=mu,sd=sd,mcse=se,ess=(sd/se)**2)
    influence=split(groups-trial)
    v=influence.reshape(-1,100).sum(axis=1)
    yield dict(number=n,ensemble="combined",parameter="log_mean_rear_ratio",
               mean=logsumexp(a["logw"])-logsumexp(pre),mcse=np.sqrt(len(v))*np.std(v,ddof=1))


if __name__=="__main__":
    records=[];s=[]
    for n in IDS:
        for tag in ("base","long"):
            d=list(mixing(n,tag))
            records+=d
            print(n,tag,"Rhat",max(r["split_walkers"] for r in d),
                  max(r["split_ensemble_means"] for r in d),flush=True)
        a=load(n,"refined")
        d=list(precision(n,a))
        print("ess",min(r["ess"] for r in d if "ess" in r),flush=True)
        s+=d
    write(OUT/"mixing.csv",records)
    write(OUT/"ensembles.csv",s)
