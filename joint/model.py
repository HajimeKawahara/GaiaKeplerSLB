"""First factor of the joint likelihood and shared predictors for the other factors."""
import sys
import numpy as np
from .inputs import WORK,PRI,STARS
from .measurements import wd,fronts,astrometry,velocities
sys.path.insert(0,str(WORK))
import _orbit

KEYS="period epoch h k impact node m1 r1 t1 m2 logT2 parallax q1 q2 fraction log_white log_red log_tau log_ccd log_fov gamma log_rvj".split()
EXTRA="log_phot log_al_plus log_al_minus log_rv chi_rv e omega cosi K axis lag b speed separation delay b2 speed2 separation2".split()
# Initial values use the survey and serve only to choose an orbital mode.
SEED={5015667:(1029.8,-.0425,-.0986,.46,3.421,.553,.608),
      4751561:(1171.7,.085,.054,.21,1.26,.637,.693),
      7190639:(611.54,.139,-.085,.46,.89,.547,.65)}


def predict(q,t,kind=0,threads=3):
    y=_orbit.predict(np.atleast_2d(q),np.atleast_1d(t),kind,threads)
    return y[:,:,0] if kind==0 else y


class Model:
    def __init__(self,n,alternate=False,omit=(),half=2.5,allow=0,threads=3):
        self.n=n;self.threads=threads
        self.phot=fronts(n,alternate,omit,half,allow)
        self.al=astrometry(n)
        # The two single-pulse systems use the spectrum-level factor with
        # the independent ground RV after sampling the common parameters.
        self.rv=velocities(n) if n==7190639 else np.empty((0,5))
        p,h,k,b,node,m2,px=SEED[n]
        m,r,temp=[float(STARS[n][x]) for x in ("mass_flame","radius_flame","teff")]
        t=PRI[n][0][1]
        self.dilute=(n==4751561 and not alternate)
        frac=.7314 if self.dilute else .985
        self.start=np.array([p,t,h,k,b,node,m,r,temp,m2,np.log(5500.),px,.36,.48,frac,
                             np.log(60.),np.log(170.),np.log(.18),np.log(.05),np.log(.06),38.,np.log(.75)])
        self.width=np.array([.012 if n==7190639 else 3.,.004,.006,.008,.055,.025,
                             .025,.022,90.,.014,.32,.008,.046,.07,.012,.6,.5,.5,.7,.5,1.,.65])
        self.lower=np.array([p*.82,t-.25,-.57,-.57,0.,node-1.6,.4,.45,3600.,.400001,
                             np.log(3000.),.2,.001,.001,.38,-5.,-5.,np.log(.01),-12.,-12.,-200.,-10.])
        self.upper=np.array([p*1.18,t+.25,.57,.57,1.,node+1.6,3.,4.,8800.,1.299999,
                             np.log(40000.),1.4,.999,.999,1.,8.5,9.,np.log(2.),0.,0.,200.,3.])
        self.dims=22 if n==7190639 else 20
        self.stellar=np.array([m,r,temp])
        self.sigma=np.array([m*.15,r*.15,200.])
        self.frac=(.7314,.065) if self.dilute else (1.,.03)

    def parameters(self,x):
        v=np.atleast_2d(x)
        if v.shape[1]==20:
            v=np.c_[v,np.zeros((len(v),2))]
        rw,g,fk,fg,age=wd(v[:,9],np.exp(v[:,10]),v[:,7],v[:,8])
        return np.c_[v,rw,fk,fg],g,age

    def calc(self,q):
        return _orbit.calc(q,self.phot,self.al,self.rv,self.threads)

    def terms(self,x):
        q,g,age=self.parameters(x)
        z=self.calc(q)
        # Uniform period and pulse time in the local search region, a uniform
        # disk in (e cos w,e sin w), isotropic inclination. Include db -> dcos i.
        lp=np.log(q[:,7]*(1+q[:,3])/(z[:,9]*(1-z[:,5]**2)))
        lp-=.5*np.sum(((q[:,6:9]-self.stellar)/self.sigma)**2,axis=1)
        lp-=.5*((q[:,14]-self.frac[0])/self.frac[1])**2
        for j,scale in ((15,1000.),(16,2000.),(18,.1),(19,.1),(21,2.)):
            if j<self.dims:
                lp+=q[:,j]-.5*(np.exp(q[:,j])/scale)**2
        lp[(g<6.5)|(g>9.5)]=-np.inf
        return q,z,lp

    def __call__(self,samples):
        v=np.atleast_2d(samples)
        use=((v>self.lower[:self.dims])&(v<self.upper[:self.dims])).all(axis=1)
        use&=v[:,2]**2+v[:,3]**2<.57**2
        result=np.full(len(v),-np.inf)
        if use.any():
            q,z,lp=self.terms(v[use])
            result[use]=lp+z[:,0]+np.logaddexp(z[:,1],z[:,2])-np.log(2.)+z[:,3]
        return result

    def walkers(self,size,seed):
        rng=np.random.default_rng(seed)
        v=self.start+self.width*rng.normal(size=(size*4,len(KEYS)))
        v=v[:,:self.dims]
        y=self(v)
        assert np.isfinite(y).sum()>=size
        return v[np.isfinite(y)][:size]


if __name__=="__main__":
    import time
    for n in SEED:
        m=Model(n,threads=4)
        v=m.walkers(128,42)
        q,z,lp=m.terms(m.start[:m.dims])
        print(n,dict(zip(EXTRA,np.round(z[0],5).tolist())))
        print("ppm",predict(q,q[0,1],1)[0,0],q[0,22:])
        t=time.time()
        for i in range(50):m(v)
        print("us per density",1.e6*(time.time()-t)/(50*len(v)))
