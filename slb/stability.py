"""Local astrometric sensitivity tests, withholding groups of neighboring field crossings."""
from copy import copy
import numpy as np
from scipy.optimize import least_squares
from .archive import RESULTS,rows,write
from .astrometry import ep,orbit,projected
from .lead import TARGETS


def check(model,fits,center,label,clock=None,bias=0.):
    free = model.optimize(False,fits["free"].x)
    edge = model.optimize(True,fits["central"].x)
    q = projected(model,free,center)
    p,t,x,y = edge.x
    side = projected(model,edge,center)["node"]
    near = ep.event(edge.x,bool(side))
    k = round((near-center)/p)
    def z(u):
        return np.r_[u[0],center+k*u[0],u[1:]]
    m = (-1)**side
    fixed = least_squares(lambda u:model.evaluate(z(u)),[p,m*x,m*y],x_scale="jac",
                    bounds=([model.p-model.span,-8.,-8.],[model.p+model.span,8.,8.]))
    assert fixed.success and edge.success and free.success
    ci = free.x[4]
    inc_err = np.degrees(np.sqrt(ep.covariance(free)[4,4]/(1.-ci*ci)))
    row = dict(case=label,n=len(model.t),inc_err=inc_err,**q,
             delta_edge=2*(edge.cost-free.cost),delta_timed=2*(fixed.cost-free.cost),
             timed_period=fixed.x[0],timed_err=np.sqrt(ep.covariance(fixed)[0,0]))
    if clock:
        both = least_squares(lambda v:model.evaluate(z([clock,*v])),fixed.x[1:],bounds=(-8.,8.))
        assert both.success
        orbit = z([clock,*both.x])
        f = model.evaluate(orbit,True)
        _,e,w,tp,_ = ep.decode(orbit)
        amp = 2*np.pi*ep.AU_DAY/clock*f["axis"]/(f["parallax"]-bias)/np.sqrt(1.-e*e)
        row.update(clock=clock,delta_clock=2*(both.cost-free.cost),clock_e=e,
                   clock_w_rad=w,clock_tp=tp,clock_dark_k=amp)
    return row


def comparisons(folder):
    """Check a selected set of single epochs and fitted repeat clocks with an OpenOrbit seed."""
    tests = ("4570186-2-1","4990664-6-1","7110815-9-1","7190639-pair","7258871-15-1",
             "8114921-pair","8558791-11-1","7335749-pair","9944029-12-1","5545740-9-3",
             "12254688-pair")
    table = {a["test"]:a for file in ("screen","broader","secondary_screen")
             for a in rows(folder/(file+".csv"))}
    out = []
    for key in tests:
        r = table[key]
        n = int(r["number"])
        model,nccd,bias = orbit(n)
        fits,meta = model.solve()
        assert meta["ordered"]
        c = float(r.get("bkjd") or r["epoch"])
        p = float(r["period"]) if key.endswith("-pair") else None
        item = check(model,fits,c,key,p,bias)
        out.append(dict(number=n,bkjd=c,nccd=nccd,**item))
        print(key,*(round(float(item.get(k,0)),3) for k in ("inc","delta_timed","delta_clock")))
    write(folder/"astrometry_checks.csv",out)


def run(n):
    model,_,_ = orbit(n)
    fits,_ = model.solve()
    center = float(next(rows(RESULTS/str(n)/"joint.csv"))["epoch"])
    out = [check(model,fits,center,"full")]
    groups = np.r_[0,np.cumsum(np.diff(np.sort(model.t))>1.)][np.argsort(np.argsort(model.t))]
    for j in range(max(groups)+1):
        partial = copy(model)
        for k in ("t","al","err","base","rhs"):
            setattr(partial,k,getattr(model,k)[groups!=j])
        out.append(check(partial,fits,center,"omit_"+str(j)))
    for floor in [.05,.10]:
        noisy = copy(model)
        noisy.err = np.hypot(model.err,floor)
        noisy.rhs = noisy.al/noisy.err
        out.append(check(noisy,fits,center,"floor_"+str(floor)))
    write(RESULTS/str(n)/"jackknife.csv",out)
    print(n,len(out)-3)
    for k in ("inc","foreground","delta_timed","timed_period"):
        vals = [q[k] for q in out[1:-2]]
        print(k,np.round([out[0][k],min(vals),max(vals),out[-1][k]],3))


if __name__=="__main__":
    for n in TARGETS:
        run(n)
    comparisons(RESULTS)
