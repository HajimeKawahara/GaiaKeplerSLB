"""Per-event amplitude and timing checks, including correlated noise under the null."""
import numpy as np
from scipy.linalg import cho_solve,cho_factor
from scipy.optimize import minimize
from .inputs import IDS,OUT,write
from .model import Model,predict,_orbit
from .combine import quantile,weights,load
from .posterior import date


def representative(q,z):
    # A single physically coherent state near the posterior centre.
    v=np.c_[q[:,[0,1,2,3,4,5,6,7,9,10,11,12,13,14,15,16,17,18,19]],z[:,[8,12,15]]]
    m=np.median(v,axis=0)
    scale=np.diff(np.percentile(v,[16,84],axis=0),axis=0)
    return np.argmin(np.sum(((v-m)/scale)**2,axis=1))


def baseline(f,x,pulse):
    t,y,e,z=f[:,:4].T
    a=np.c_[z**0,z,z*z]*20000.
    C=np.diag(e*e+np.exp(2*x[15]))+np.exp(2*x[16]-abs(t[:,None]-t)/np.exp(x[17]))
    A=a*(1+pulse*1.e-6)[:,None]
    coeff=A.T@cho_solve(cho_factor(C+A@A.T),y-pulse)
    return a@coeff,cho_factor(C+a@a.T)


def fit_event(n,f,x,k):
    t,y,e=f[:,:3].T
    c=x[1]+x[0]*k
    direct=predict(x,t,1)[0].sum(axis=1)
    trend,cf=baseline(f,x,direct)
    h=np.linspace(-1.2,1.2,4001)
    curve=predict(x,x[1]+h,1)[0].sum(axis=1)
    peak=np.max(curve)
    # Conditional timing likelihood with a flat nuisance amplitude.
    shift=np.arange(-.18,.1801,.0005)
    a=np.interp(t[:,None]-c-shift,h,curve,left=0,right=0)/peak
    Q=cho_solve(cf,a)
    norm=np.sum(a*Q,axis=0)
    depth=(y@Q)/norm
    ll=.5*(norm*depth**2-np.log(norm))
    atzero=np.argmin(abs(shift))
    dt=quantile(shift,weights(ll))
    sigma=norm[atzero]**-.5
    def optimize(lens):
        v=x[None,:].copy()
        if not lens:v[0,14]=0.
        def loss(g):
            v[0,15:18]=g
            return -_orbit.calc(v,f,np.empty((0,9)),np.empty((0,5)),1)[0,0]
        fits=[minimize(loss,point,bounds=((-5.,8.5),(-5.,9.),(-4.6,.693)),method="L-BFGS-B",
                       options={"maxls":60,"eps":1.e-5,"ftol":1.e-11}) for point in
              (x[15:18],np.log([50.,250.,.05]),np.log([200.,1000.,.5]))]
        return min(fits,key=lambda r:r.fun)
    pulse,null=optimize(True),optimize(False)
    amp=depth[atzero]
    return dict(number=n,quarter=int(f[0,-1]),cycle=k,exposures=len(t),clock=c,model_ppm=peak,
              fit_ppm=amp,err_ppm=sigma,z=amp/sigma,t16=c+dt[0],t50=c+dt[1],t84=c+dt[2],
              minus2_dlogL_null=2*(null.fun-pulse.fun),success=pulse.success and null.success,
              red_signal=np.exp(pulse.x[1]),red_null=np.exp(null.x[1]))


def observations(n):
    m=Model(n)
    with np.load(OUT/f"{n}.npz") as a:
        q,z=a["q"],a["z"]
        u=representative(q,z)
    return [fit_event(n,m.phot[m.phot[:,4]==k],q[u],k) for k in np.unique(m.phot[:,4]).astype(int)]


def timing():
    for tag in ("base","no15","other","narrow","flags"):
        a=load(7190639,tag)
        q=a["q"]
        t=q[:,1]+11*q[:,0]
        l,m,h=np.percentile(t,[2.5,50,97.5])
        yield dict(case=tag,p025=l,p50=m,p975=h,start_tdb=date(l),median_tdb=date(m),end_tdb=date(h))


if __name__=="__main__":
    vals=[u for n in IDS for u in observations(n)]
    write(OUT/"primary.csv",vals)
    write(OUT/"timing_7190639.csv",list(timing()))
    for r in vals:
        print(r["number"],r["quarter"],np.round([r[k] for k in
                        ("fit_ppm","err_ppm","z","t50","clock","minus2_dlogL_null")],4))
