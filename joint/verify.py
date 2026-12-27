"""Independent JAX orbit, jaxoplanet, direct cooling tracks and dense Gaussian checks."""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from .inputs import IDS,OUT,WORK,write
from .model import Model,predict
from joint_slb import jax_model as core,wd
from slc6.model import radius_solar
from slb5_epochs.model import surface_flux
from slb.pixels import CAD
from scripts.search.selection6.lead_binary import Binary


def loggauss(v,C):
    f=cho_factor(C)
    return -.5*(v@cho_solve(f,v)+2*np.log(np.diag(f[0])).sum())


def dense_phot(f,x,signal):
    total=0.
    for j in np.unique(f[:,4]):
        sel=f[:,4]==j
        t,y,e,z=f[sel,:4].T
        p=signal[sel]
        a=(1+p*1.e-6)[:,None]*np.column_stack((t**0,z,z*z))*20000.
        C=np.diag(e**2+np.exp(2*x[15]))+np.exp(2*x[16]-abs(t[:,None]-t)/np.exp(x[17]))
        total+=loggauss(y-p,C+a@a.T)
    return total


def sky(m,x,z,sign=1):
    t,y,e,s,c,dt,col,pf,j=m.al.T
    east,north=predict(x,t,2)[0].T
    if sign<0:
        a,b=np.sin(x[5]),np.cos(x[5])
        along=east*a+north*b
        east,north=2*a*along-east,2*b*along-north
    v=y-pf*x[11]-s*east-c*north
    A=np.column_stack((100*s,100*c,100*s*dt,100*c*dt,col,.02*pf))
    C=np.diag(e**2+np.exp(2*x[18]))+np.exp(2*x[19])*(j[:,None]==j)
    return v,A,C


def check(m,x,z):
    # The survey uses [east,north,away] and the paper uses [north,east,away].
    # Reverse the branch label on cos(i) and swap east/north for the comparison.
    w=z[6];ecc=z[5]
    eb=Binary(x[0],x[2],x[3],z[7],x[6],z[8],x[5],x[7])
    lam=eb.dt*eb.n+w+z[10]*eb.n
    p=dict(period=x[0],lambda0=lam,node=x[5],cosi=-z[7],h=x[2],k=x[3],m1=x[6],m2=x[9],gamma=0.)
    d=dict(a_au=z[9],B=x[9]/(x[9]+x[6]))
    epochs=np.linspace(100,6500,75)
    t=epochs-x[1]+core.EPOCH
    r1,r2=core.apparent_positions(t,p,d)
    jaxpos=np.array((r1+x[24]*r2)/(1+x[24])*x[11])[:,[1,0]]
    ast_delta=np.max(abs(jaxpos-predict(x,epochs,2)[0]))
    rv_delta=np.max(abs(np.asarray(core.radial_velocity(t,p))-predict(x,epochs)[0]))
    phot=predict(x,m.phot[:,0],1)[0].sum(axis=1)
    a=m.phot[:,0]
    # Independent higher order integration through contact, without the linear drift approximation.
    ix=np.flatnonzero(abs(a-x[1]-m.phot[:,4]*x[0])<1.1)
    t=np.pad(a[ix],(0,400-len(ix)),constant_values=x[1])
    off,wt=np.polynomial.legendre.leggauss(25)
    r1,r2=core.apparent_positions(t[:,None]-x[1]+core.EPOCH+CAD*off*.5,p,d)
    rel=np.asarray(r1-r2)
    rho=np.linalg.norm(rel[:,:,:2],axis=2)/(core.RSUN_AU*x[7])
    ein=np.sqrt(core._LENS_COEFF*x[9]*rel[:,:,2])/x[7]
    u1=2*np.sqrt(x[12])*x[13];u2=np.sqrt(x[12])*(1-2*x[13])
    def flux(k):return np.asarray(core.blocked_flux(rho,k,u1,u2,order=40))
    ref=(2*flux(ein)-flux(np.full_like(ein,x[22]/x[7])))@(wt*.5)*x[14]*1e6/(1+x[23])
    fine=np.zeros_like(a)
    fine[ix]=ref[:len(ix)]
    ll=dense_phot(m.phot,x,phot)
    both=[]
    for sign in (1,-1):
        residual,design,noise=sky(m,x,z,sign)
        both.append(loggauss(residual,noise+design@design.T))
    rw=float(radius_solar(x[9],np.exp(x[10])))
    g=np.log10(27420*x[9]/x[22]**2)
    alt_g=(x[22]/x[7])**2*float(surface_flux(np.exp(x[10]),g,"G","DA"))/wd.surface_photon_flux(x[8],"G")
    r=dict(number=m.n,period=x[0],mass=x[9],peak=np.max(phot),
           orbit_mas=ast_delta,rv_kms=rv_delta,lag_sec=abs(eb.nearest()-z[10])*86400.,
           radius_rel=abs(rw/x[22]-1),g_rel=abs(alt_g/x[24]-1),
           phot_ppm=np.max(abs(phot-fine)),delta_log_phot=abs(ll-dense_phot(m.phot,x,fine)),
           ou_abs=abs(ll-z[0]),al_abs=np.max(abs(np.array(both)-z[1:3])))
    if len(m.rv):
        t,y,e=m.rv[:,:3].T
        r['rv_abs']=abs(loggauss(y-x[20]-predict(x,t)[0],np.diag(e**2+np.exp(2*x[21])))-z[3])
    return r


if __name__=="__main__":
    reports=[]
    for n in IDS:
        m=Model(n)
        x=np.load(WORK/f"{n}_base_0.npz")['chain']
        p,z,lp=m.terms(x[::125,0])
        tests=[check(m,q,h) for q,h in zip(p,z)]
        reports+=tests
        print(n,{k:float(max(q[k] for q in tests))for k in tests[0]},flush=True)
    write(OUT/"numerics.csv",reports)
