"""Independent ensembles for the astrometry, primary windows and direct RVs."""
import argparse
import hashlib
import time
import emcee
import numpy as np
from .inputs import WORK,ROOT
from .model import Model,KEYS


def sample(n,tag="base",ensembles=4,walkers=80,burn=3200,draws=10000,thin=10,threads=4,first=0):
    args={"base":{}, "long":{}, "other":{"alternate":True}, "narrow":{"half":1.75},
          "no15":{"omit":(15,)}, "flags":{"allow":8192|128}}[tag]
    model=Model(n,threads=threads,**args)
    checksum=hashlib.sha256()
    for p in ("inputs.py","measurements.py","model.py","orbit.cpp","sample.py"):
        checksum.update((ROOT/"joint"/p).read_bytes())
    for data in (model.phot,model.al,model.rv):checksum.update(data.tobytes())
    checksum.update((WORK/"bands.npz").read_bytes())
    signature=checksum.hexdigest()
    moves=[(emcee.moves.DEMove(),.65),(emcee.moves.DESnookerMove(),.1),
           (emcee.moves.StretchMove(a=1.55),.25)]
    for j in range(first,first+ensembles):
        seed=20261227+31*n+j
        name=WORK/f"{n}_{tag}_{j}.npz"
        if name.exists():
            with np.load(name) as f:
                assert f["signature"]==signature and f['chain'].shape==(draws//thin,walkers,model.dims)
            continue
        start=time.monotonic()
        np.random.seed(seed)
        sampler=emcee.EnsembleSampler(walkers,model.dims,model,moves=moves,vectorize=True)
        x=model.walkers(walkers,seed)
        x=sampler.run_mcmc(x,burn,store=False,skip_initial_state_check=True)
        print(n,tag,j,"warm",round(time.monotonic()-start,2),np.percentile(x.log_prob,[0,50,100]),flush=True)
        # Limit working memory even for long runs. The final state of each
        # chunk includes the random generator and ensemble positions.
        chains=[];logp=[];accepted=[]
        block=min(200,draws//thin)*thin
        assert draws%block==0
        for _ in range(draws//block):
            sampler.reset()
            x=sampler.run_mcmc(x,block,skip_initial_state_check=True)
            chains.append(sampler.get_chain(thin=thin).copy())
            logp.append(sampler.get_log_prob(thin=thin).copy())
            accepted.append(sampler.acceptance_fraction)
        y=np.concatenate(chains)
        lp=np.concatenate(logp)
        acc=np.mean(accepted,axis=0)
        assert np.all(np.isfinite(y)) and np.all(np.isfinite(lp))
        tmp=name.with_suffix(".tmp.npz")
        np.savez(tmp,signature=signature,keys=KEYS[:model.dims],chain=y,lp=lp,seed=seed,
                 burn=burn,thin=thin,acceptance=acc,version=emcee.__version__)
        tmp.replace(name)
        k=[0,1,4,9,10]
        print(n,tag,j,"finished",round(time.monotonic()-start,2),"accept",np.percentile(acc,[0,50,100]),
              "logP",np.percentile(lp,[0,50,100]),"median",np.median(y[:,:,k],axis=(0,1)),flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument('n',type=int)
    parser.add_argument('--tag',default='base')
    for key,value in dict(ensembles=4,walkers=80,burn=3200,draws=10000,thin=10,threads=4,first=0).items():
        parser.add_argument('--'+key,type=int,default=value)
    sample(**vars(parser.parse_args()))
