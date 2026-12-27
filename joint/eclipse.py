"""Likelihood ratio for a moving eclipse against fixed observations and a common null."""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
from .inputs import IDS,PRI,OUT,WORK,rows,write
from .measurements import series,flux
from .model import Model,_orbit
import _weights

CYCLES=(-1,0,1,2)


def parts(n,s,spacing=8.,band="pdc",allow=0,quiet=False):
    """Disjoint short intervals outside the pulse windows. No flux-based selection."""
    t,y,e=flux(series(n)[s][1],band,allow)
    keep=np.ones(len(t),bool)
    if quiet:
        with np.load(WORK/f"{n}_{s}_particles.npz") as f:
            assert f["controls"]>=20
            keep&=np.interp(t,f["time"],f["rate"])<.25
    for q,c in PRI[n]:
        if q==s:keep&=abs(t-c)>2.5
    t,y,e=t[keep],y[keep],e[keep]
    if not len(t):return
    for chunk in np.split(np.arange(len(t)),np.flatnonzero(np.diff(t)>.35)+1):
        if not len(chunk):continue
        count=max(1,round(np.ptp(t[chunk])/spacing))
        groups=np.searchsorted(np.linspace(t[chunk[0]],t[chunk[-1]],count+1)[1:-1],t[chunk])
        for j in range(count):
            a=chunk[groups==j]
            if len(a)<50:continue
            x=t[a]-np.mean(t[a])
            yield np.column_stack((t[a],y[a]-np.median(y[a]),e[a],x,np.zeros(len(a)),np.full(len(a),s)))


def fit_noise(blocks,base):
    # Use the identical innovations filter as in the primary model, with zero signal.
    f=np.concatenate([b.copy() for b in blocks])
    i=0
    for j,b in enumerate(blocks):
        f[i:i+len(b),4]=j
        i+=len(b)
    blank=base.copy()
    blank[:,1]=-1.e6
    def loss(v):
        blank[0,15:18]=v
        return -_orbit.calc(blank,f,np.empty((0,9)),np.empty((0,5)),1)[0,0]
    # Large raw gradients can send both amplitudes to their lower bounds
    # in a single step. Start from both short and long correlation lengths.
    sigma=np.median(f[:,2])
    opts=[minimize(lambda x:loss(x)/len(f),np.log([.25*sigma,r*sigma,t]),
                   method="L-BFGS-B",bounds=[(-4,9),(-4,10),(-4.6,1.1)],
                   options={"ftol":1.e-12,"gtol":2.e-7,"eps":2.e-5,"maxiter":130})
          for r,t in [(0.4,.18),(1.5,1.3)]]
    opt=min(opts,key=lambda x:x.fun)
    if not opt.success:
        other=minimize(lambda x:loss(x)/len(f),opt.x,method="Powell",
                       bounds=[(-4,9),(-4,10),(-4.6,1.1)],options={"xtol":1.e-6,"ftol":1.e-10})
        if other.success and other.fun<opt.fun+1.e-7:opt=other
    opt.fun*=len(f)
    assert np.isfinite(opt.fun)
    return np.exp(opt.x),opt.success,opt.fun


def build(n,spacing=8.,band="pdc",allow=0,quiet=False):
    ratio={int(a["quarter"]):float(a["ratio" if band=="pdc" else "target_fraction"])
           for a in rows(OUT/"dilution.csv")}
    m=Model(n)
    q=m.parameters(m.start)[0]
    records=[];table=[];precisions=[]
    for s in sorted(series(n)):
        blocks=list(parts(n,s,spacing,band,allow,quiet))
        if not blocks:continue
        (sw,sr,tau),success,loss=fit_noise(blocks,q)
        factor=ratio[s] if n==4751561 else 1.
        records.append(dict(number=n,quarter=s,blocks=len(blocks),samples=sum(map(len,blocks)),
                            scale=factor,white=sw,red=sr,tau=tau,success=success,nll=loss))
        total=0
        for block in blocks:
            t,y,e,x,_,_=block.T
            A=20000*np.column_stack((np.ones(len(t)),x,x*x))
            C=np.diag(e**2+sw**2)+sr**2*np.exp(-abs(t[:,None]-t)/tau)
            f=cho_factor(C+A@A.T)
            w=cho_solve(f,np.eye(len(t)))
            vals=w@y
            total+=.5*y@vals+np.log(np.diag(f[0])).sum()
            table.append(np.column_stack((t,vals,np.full(len(t),factor),np.arange(len(t)),
                         np.full(len(t),len(table)),np.full(len(t),s))))
            precisions.append(w)
        if abs(total-loss)>.05:
            raise RuntimeError((n,s,total-loss))
    tab=np.concatenate(table)
    assert np.all(np.diff(tab[:,0])>0)
    width=max(map(len,precisions))
    mat=np.zeros((len(tab),width))
    i=0
    for w in precisions:
        mat[i:i+len(w),:len(w)]=w
        i+=len(w)
    return tab,mat,records


def evaluate(q,z,table,mat,threads=4):
    """Return exact linear amplitude statistics, integrated time and sampled count."""
    out=[]
    for k in CYCLES:
        c=q[:,1]+z[:,14]+k*q[:,0]
        vec=np.column_stack((c,z[:,15],z[:,16],q[:,22]/q[:,7]))
        out.append(_weights.occult(vec,table,mat,threads))
    aux=np.array(out).transpose(1,0,2)
    assert np.all(np.isfinite(aux)) and np.min(aux[:,:,1])>=-1.e-12
    return aux


def score(q,stats,sign=1):
    a,b=stats[:,:,:2].sum(axis=1).T
    d=1.e6*q[:,23]/(1+q[:,23])
    return sign*a*d-.5*d*d*b


def at(tab,mat,w=1.):
    # Fixed duration diagnostic only, with both signs retained.
    grid=np.arange(tab[0,0],tab[-1,0],.02)
    vec=np.column_stack([grid,np.zeros_like(grid),np.full_like(grid,2/w),np.full_like(grid,.01)])
    a,b,t,count=_weights.occult(vec,tab,mat,4).T
    good=(t>.8*w)&(b>0)
    z=np.divide(a,np.sqrt(b),out=np.zeros_like(b),where=good)
    return grid,z,good


if __name__=="__main__":
    allrows=[]
    for n in IDS:
        tab,mat,records=build(n)
        print(n,len(tab),len(records),'warnings',sum(not r['success'] for r in records),flush=True)
        np.savez(WORK/f"{n}_precision.npz",table=tab,precision=mat)
        grid,z,ok=at(tab,mat,.60 if n!=7190639 else 1.)
        print('test scores',np.std(z[ok]),grid[z.argmax()],z.max(),grid[z.argmin()],z.min(),flush=True)
        allrows+=records
    write(OUT/"noise.csv",allrows)
