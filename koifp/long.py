"""Check long astrometric trends on stars with one photometric rise."""
import numpy as np
from scipy.optimize import least_squares

from slb.archive import rows, write
from slb.astrometry import transit_means, ep
from slb.orbits import mass_root
from .gaia import source, velocity
from .inputs import OUT


def scan(k, sid, c):
    t, y, e, X, _ = transit_means(sid)
    P = np.unique(np.r_[np.geomspace(6,10000,1400), 1/np.arange(.0001,.08001,.00002)])
    A = X/e[:,None]
    Q = np.linalg.qr(A)[0]
    y = y/e
    y -= Q@(Q.T@y)
    # Center the free-phase fit on the Gaia mission without using the pulse.
    r = dict(kic=k, bkjd=c, visits=len(t), span=np.ptp(t), base_chi=y@y)
    for key, ref in (("free", np.mean(t)), ("locked", c)):
        th = (t[None,:]-ref)*2*np.pi/P[:,None]
        waves = [np.sin(th),np.cos(th)] if key=="free" else [np.sin(th)]
        B = np.concatenate([A[None,:,:2]*u[:,:,None] for u in waves],axis=2)
        B -= Q@(Q.T@B)
        b = B.transpose(0,2,1)
        coef = np.linalg.solve(b@B,(b@y)[:,:,None])[:,:,0]
        gain = (coef*(b@y)).sum(axis=1)
        i = np.argmax(gain)
        r[key+"_period"] = P[i]
        r[key+"_fraction"] = gain[i]/(y@y)
        r[key+"_axis"] = np.linalg.svd(coef[i].reshape(-1,2),compute_uv=False)[0]
    return r


def joint(sid,c,floor,rv_floor):
    """Profile the position, proper motion and systemic velocity at each orbit."""
    t,y,e,X,_ = transit_means(sid)
    tr,rv,er = velocity(sid)
    bias = float(source(sid)["tentative_parallax_bias"])
    e, er = np.hypot(e,floor), np.hypot(er,rv_floor)
    Q = np.linalg.qr(X[:,:4]/e[:,None])[0]
    # x = period, eccentricity coordinates, east and north axis, corrected parallax.
    # For the free orbit also allow the foreground epoch and inclination to vary.
    def evaluate(x, report=False):
        P,u,v,a,b,px = x[:6]
        t0,ci = x[6:] if len(x)>6 else (c,0.)
        p, ecc, w, tp, _ = ep.decode([P,t0,u,v,ci])
        axis = np.hypot(a,b)
        orbit = ep.dynamics.apparent(t,X,p,ecc,w,tp,ci)[:,5:] @ [a,b]
        al = (orbit+X[:,4]*(px+bias)-y)/e
        al -= Q@(Q.T@al)
        K = 2*np.pi*ep.AU_DAY*axis/(px*P)*np.sqrt((1-ci**2)/(1-ecc**2))
        vr = ep.rv((p,K,ecc,w,tp,0.),tr)-rv
        gamma = -np.average(vr,weights=er**-2)
        vr = (vr+gamma)/er
        if not report:
            return np.r_[al,vr]
        return dict(kic=9008125, mode="free" if len(x)>6 else "locked", floor=floor, rv_floor=rv_floor,
                    n_al=len(t), n_rv=len(tr), period=p, bkjd=c+(t0-c+.5*p)%p-.5*p, ecc=ecc,
                    inc=np.degrees(np.arccos(ci)), px=px, axis=axis, K=K, gamma=gamma,
                    m2_at_1msun=mass_root((axis/px)**3/(p/365.25)**2,1.),
                    chi_al=al@al, chi_rv=vr@vr, chi=al@al+vr@vr, dof=len(t)+len(tr)-5-len(x))
    lo = [500.,-6.,-6.,-8.,-8.,.1,-20000.,-.9999]
    hi = [15000.,6.,6.,8.,8.,2.,20000.,.9999]
    def fit(x):
        return least_squares(evaluate,x,bounds=(lo[:len(x)],hi[:len(x)]),x_scale="jac",max_nfev=400)
    locked, free = [], []
    for period in (1200.,2050.,2800.,3700.,5000.,8000.,12000.):
        for phase in (0.,.25,.50,.75):
            t0 = c + phase*period
            B = ep.dynamics.apparent(t,X,period,0.,0.,t0-.25*period,0.)
            a,b = np.linalg.lstsq(B/e[:,None],y/e,rcond=None)[0][-2:]
            seed = [period,.05,.02,np.clip(a,-4,4),np.clip(b,-4,4),1.]
            if phase==0:
                locked.append(fit(seed))
            free.append(fit([*seed,t0,.05]))
    a = min(locked,key=lambda f:f.cost)
    free.append(fit([*a.x,c,0.]))
    b = min(free,key=lambda f:f.cost)
    assert all(f.success for f in (a,b))
    return [evaluate(f.x, True) for f in (a,b)]


if __name__=="__main__":
    ids = {int(r["kic"]):r["source_id"] for r in rows(OUT/"counterparts.csv")}
    targets = [(int(r["kic"]),float(r["bkjd"])) for r in rows(OUT/"isolated.csv")
               if r["pixel_ok"]=="True" and r["sample"]!="orbit" and r["kic"]!="10989274"]
    write(OUT/"long.csv", [scan(k,ids[k],c) for k,c in targets])
    c = next(t for k,t in targets if k==9008125)
    write(OUT/"long_fit.csv",[r for f,v in [(0.,0.),(.03,1.)] for r in joint(ids[9008125],c,f,v)])
