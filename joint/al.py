"""Local, dark-companion orbit fits using the AL CCDs alone."""
import numpy as np
from scipy.optimize import minimize,brentq
from .inputs import IDS,WORK,OUT,write
from .model import Model,_orbit
from .spectra import sc


def optimize(n,al,start,fixed,minimum=0.):
    # Free on-sky amplitude through m2, holding m1 fixed. The fitted
    # parallax and the plate, proper-motion and colour terms are internal.
    p0,t0,h,k,b,node,m1,r1,t1,m2,_,parallax=start[:12]
    x0=np.array([p0,t0,h,k,0.,node,m2,parallax,.01,.004])
    scale=np.array([12.,40.,.08,.08,.05,.08,.08,.03,.02,.01])
    bounds=np.array([[p0*.88,p0*1.12],[t0-.25*p0,t0+.25*p0],[-.5,.5],[-.5,.5],
                     [-.4,.4],[node-1.25,node+1.25],[.05,2.5],[.2,1.4],[0.,1.],[0.,1.]])
    free=np.ones(len(scale),bool)
    if fixed in ("edge","timed","clock"):free[4]=False
    if fixed in ("timed","clock"):free[1]=False
    if fixed in ("clock","period"):free[0]=False
    if fixed=="linear":
        x0[6]=0.;free[:7]=False
    v=start[None,:].copy()
    v[0,24]=0.
    def loss(u):
        x=x0.copy()
        x[free]+=u*scale[free]
        p,t,h,k,ci,node,mass,px,w,f=x
        axis=(.00029591220819207774*(m1+mass)*(p/(2*np.pi))**2)**(1/3)
        impact=ci*axis*(1.-h*h-k*k)/(r1*.004650467260962157*(1+k))
        v[0,[0,1,2,3,4,5,9,11,18,19]]=[p,t,h,k,impact,node,mass,px,
             .5*np.log(w+1e-12),.5*np.log(f+minimum**2+1.e-12)]
        return -_orbit.calc(v,np.empty((0,6)),al,np.empty((0,5)),1)[0,1]
    lim=((bounds-x0[:,None])/scale[:,None])[free]
    opt=minimize(loss,np.zeros(free.sum()),bounds=lim,method='L-BFGS-B',
                 options={"gtol":1.e-5,"ftol":1.e-12,"maxiter":500,"maxls":50})
    if not opt.success:
        opt=minimize(loss,opt.x,bounds=lim,method="L-BFGS-B",jac="3-point",
                     options={"gtol":5.e-5,"ftol":1.e-11,"maxls":50})
    loss(opt.x)
    x=x0.copy();x[free]+=opt.x*scale[free]
    return x,opt.fun,opt.success


def run(n):
    m=Model(n)
    with np.load(WORK/f"{n}_base_0.npz") as f:
        q=np.median(f["chain"],axis=(0,1))
    start=m.parameters(q)[0][0]
    m.al=m.al[np.argsort(m.al[:,0])]
    group=sc.groups(m.al[:,0])
    fixed="clock" if n==7190639 else "timed"
    records=[]
    for omit in range(-2,group.max()+1):
        data=m.al[group!=omit]
        floor=.1 if omit==-2 else 0.
        loose=optimize(n,data,start,"free",floor)
        both=optimize(n,data,start,fixed,floor)
        more={key:optimize(n,data,start,key,floor) for key in ("edge","linear","timed")} if omit<0 else {}
        x0,base,_=loose
        for key,(x,value,ok) in {"free":loose,**more,fixed:both}.items():
            p,t,h,k,ci,node,mass,px,w,f=x
            records.append(dict(number=n,fit=key,floor=floor,omitted=max(omit,-1),
                       ccd=len(data),visits=len(set(data[:,-1])),success=ok,nll=value,
                       cost=2*(value-base),period=p,front=t,h=h,k=k,inc=np.degrees(np.arccos(-ci)),
                       node_deg=np.degrees(node),dark_mass=mass,parallax=px,white=np.sqrt(w),
                       fov=np.sqrt(f+floor**2)))
    main=[r for r in records if r["omitted"]==-1 and r["floor"]==0]
    print(n,[(r['fit'],np.round([r['cost'],r['period'],r['front'],r['inc'],r['fov']],4)) for r in main],
          "warnings",sum(not r['success'] for r in records),flush=True)
    print(n,"drop group",np.percentile([r['cost'] for r in records if r['fit']==fixed and r['omitted']>=0],[0,50,100]))
    return records


def profile(n):
    """Profile period alone. Allow pulse phase and inclination to vary freely."""
    m=Model(n)
    with np.load(WORK/f"{n}_base_0.npz") as f:
        start=m.parameters(np.median(f["chain"],axis=(0,1)))[0][0]
    al=m.al[np.argsort(m.al[:,0])]
    for floor in (0.,.1):
        best,base,ok=optimize(n,al,start,"free",floor)
        assert ok
        def cost(p):
            seed=start.copy()
            seed[0]=p
            _,loss,ok=optimize(n,al,seed,"period",floor)
            assert ok
            return 2*(loss-base)
        p=best[0]
        assert abs(cost(p))<.001
        r=dict(number=n,floor=floor,period=p,test_period=start[0],cost_at_test=cost(start[0]))
        for sign,key in [(-1,"lo"),(1,"hi")]:
            x=p+sign*2
            for level,tag in [(1.,"1"),(3.84146,"95")]:
                while cost(x)<level:
                    x=p+(x-p)*1.7
                    assert abs(x-p)<.2*p
                r[key+tag]=brentq(lambda v:cost(v)-level,*sorted((p,x)),xtol=.0001)
        print(r,flush=True)
        yield r


if __name__=="__main__":
    write(OUT/"al.csv",[r for n in IDS for r in run(n)])
    write(OUT/"al_period.csv",[r for n in IDS for r in profile(n)])
