"""Independent occultation integrals and two-image lens sensitivity."""
import numpy as np
from scipy.special import ellipk,ellipe,logsumexp
from scipy.optimize import brentq
from .inputs import OUT,WORK,IDS,write
from .model import Model,predict
from .eclipse import CYCLES,evaluate
from .verify import dense_phot
from slb.pixels import CAD
from scripts.search.selection6.lead_binary import Binary,nodes,LENS,finite


def extended(z,re,p,u,v,order=12):
    # Generalize the earlier survey's annular two-image integral to a
    # quadratic intensity profile. The occultor acts in the image plane.
    z,re=z.ravel(),re.ravel()
    ratio=p/re
    edge=abs(ratio-1./ratio)
    lo=np.maximum(0.,(z-1.)/re)
    hi=(z+1.)/re
    bins=np.broadcast_to([.125,.5,2.,8.,32.,128.],(len(z),6))
    div=np.sort(np.clip(np.c_[lo,abs(z-1)/re,edge,bins,hi],lo[:,None],hi[:,None]),axis=1)
    i,j=np.nonzero(np.diff(div,axis=1)>0.)
    h=div[i,j+1]-div[i,j]
    q,w=nodes(order)
    x=(div[i,j,None]+h[:,None]*np.sin(q*np.pi/2)**2).ravel()
    k=np.repeat(i,order)
    f=np.sqrt(x*x+4.)
    extra=2./(f*(x*x+2.+x*f))
    weight=np.where(x>=edge[k],extra,np.where(ratio[k]>=1.,-x,2.*extra))
    a=re[k]*x
    b=1-(z[k]-a)**2
    d=4*z[k]*a
    full=d<=b
    theta=np.full(len(k),np.pi)
    mu=np.empty_like(theta)
    mu[full]=2*np.sqrt(b[full])*ellipe(d[full]/b[full])
    m=(b[~full]/d[~full]).clip(0.,1.-1.e-16)
    theta[~full]=2*np.arcsin(np.sqrt(m))
    mu[~full]=2*np.sqrt(d[~full])*(ellipe(m)-(1.-m)*ellipk(m))
    mu2=theta*(b-.5*d)+.5*d*np.sin(theta)
    intensity=(1-u-v)*theta+(u+2*v)*mu-v*mu2
    integral=(weight*intensity).reshape(len(i),order)@(w*np.pi/2.*np.sin(np.pi*q))
    return 2.*re**2*np.bincount(i,weights=h*integral,minlength=len(z))/(np.pi*(1.-u/3.-v/6.))


def actual(m,x,z,order=12):
    t=m.phot[:,0]-x[1]-m.phot[:,4]*x[0]
    ok=abs(t)<1.
    e=Binary(x[0],x[2],x[3],z[7],x[6],z[8],x[5],x[7])
    a,b=nodes(order)
    rho,los=e.distances(t[ok,None]+CAD*(a-.5)+e.nearest())
    re=np.sqrt(LENS*x[9]*los)/x[7]
    sq=np.sqrt(x[12])
    y=extended(rho,re,x[22]/x[7],2*sq*x[13],sq*(1-2*x[13]),order)
    flux=np.zeros_like(t)
    flux[ok]=y.reshape(-1,len(b))@b*1.e6*x[14]/(1+x[23])
    return flux


def verify_rear(n,q,z):
    with np.load(WORK/f"{n}_precision.npz") as f:tab,mat=f["table"],f["precision"]
    s=evaluate(q,z,tab,mat)
    off,wt=nodes(96)
    for j,(x,y) in enumerate(zip(q,z)):
        eb=Binary(x[0],x[2],x[3],y[7],x[6],y[8],x[5],x[7])
        def derivative(t):
            a,b,c,d=eb.relative(eb.nearest()+t)
            return a*c+y[7]**2*b*d
        delta=brentq(derivative,y[14]-1.,y[14]+1.)
        p=x[22]/x[7]
        for i,k in enumerate(CYCLES):
            center=x[1]+delta+k*x[0]
            t=tab[:,0]
            ix=np.flatnonzero(abs(t-center)<1.25)
            if not len(ix):continue
            d,los=eb.distances(t[ix,None]-center+delta+eb.nearest()+CAD*(off-.5))
            assert np.max(los)<0.
            u=(1+d*d-p*p)/(2*d)
            v=(d-u)/p
            area=(np.arccos(u.clip(-1,1))+p*p*np.arccos(v.clip(-1,1))-d*np.sqrt((1-u*u).clip(min=0)))
            h=(area/(np.pi*p*p))@wt
            h*=tab[ix,2]
            a=-h@tab[ix,1]
            # Build the restricted dense matrix independently, including
            # any block transitions inside the eclipse.
            r=tab[ix]
            w=mat[ix][:,r[:,3].astype(int)]*(r[:,4,None]==r[:,4])
            b=h@w@h
            depth=1e6*x[23]/(1+x[23])
            aa,bb=s[j,i,:2]
            yield dict(number=n,center=center,delay_error_s=abs(delta-y[14])*86400.,
                       samples=s[j,i,3],linear_error=abs(aa-a),quadratic_error=abs(bb-b),
                       log_error=abs(depth*(a-aa-.5*depth*(b-bb))))


def run(n,count=2048):
    m=Model(n)
    with np.load(OUT/f"{n}.npz") as f:
        i=np.random.default_rng(n).choice(len(f["q"]),count,replace=False)
        q=f["q"][i];z=f["z"][i]
    test=np.linspace(.01,2.,80);re=np.full(80,.05)
    np.testing.assert_allclose(extended(test,re,.012,.6,0.),finite(test,re,.012,.6,12),atol=2.e-12)
    out=[]
    for j,(x,y) in enumerate(zip(q,z)):
        y1=predict(x,m.phot[:,0],1)[0].sum(axis=1)
        y2=actual(m,x,y)
        error=np.max(abs(actual(m,x,y,24)-y2)) if j<5 else None
        out.append(dict(number=n,draw=j,period=x[0],mass=x[9],impact=y[11],
                        max_delta_ppm=np.max(abs(y2-y1)),integral_error_ppm=error,
                        log_ratio=dense_phot(m.phot,x,y2)-dense_phot(m.phot,x,y1)))
    a=np.array([r['log_ratio'] for r in out])
    w=np.exp(a-logsumexp(a))
    print(n,"two-image kernel",np.percentile(a,[0,16,50,84,100]),1/(w@w),
          "mean mass change",w@q[:,9]-q[:,9].mean(),flush=True)
    return out,list(verify_rear(n,q[:48],z[:48]))


if __name__=="__main__":
    vals=[run(n) for n in IDS]
    write(OUT/"two_image.csv",[r for a,b in vals for r in a])
    write(OUT/"rear_numerics.csv",[r for a,b in vals for r in b])
