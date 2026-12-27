"""Check selected repeat clocks against more rolls and variability learned outside the pulses."""
import argparse
import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from astropy.timeseries import LombScargle
from .archive import CACHE,RESULTS,save,write
from .follow import plans
from .orbits import path
from .pairs import process
from .pixels import mad
from .pulse import clean
from .timing import jobs
from .visits import Visits

TRIALS = 1023
# Include checks on ambiguous repeats and the strongest singles even if the pair fails screening.
AUDIT = {3342467,3835482,12254688,7190639,3746105,214363970,4570186,4751561,5015667,11400842}


def periodicity(star,p,c,w):
    t,y = [np.concatenate([g[k] for g in star.curves.values()]) for k in ("time","pdc")]
    m = (abs((t-c+.5*p)%p-.5*p)>w)&(abs(y)<6*mad(y))
    if m.sum()<300 or np.ptp(t[m])<5.:
        return {}
    grid = np.arange(.2,20.,1./(7.*np.ptp(t[m])))
    def modes(f):
        phi = 2*np.pi*np.outer(t,f)
        return np.column_stack([np.sin(phi),np.cos(phi)])
    fit,freq = np.zeros_like(y),[]
    for _ in range(5):
        ls = LombScargle(t[m],(y-fit)[m])
        power = ls.power(grid,method="fast",assume_regular_frequency=True)
        j = power.argmax()
        delta = grid[1]-grid[0]
        fine = np.linspace(grid[j]-delta,grid[j]+delta,11)
        freq.append(fine[ls.power(fine,method="cython").argmax()])
        a = modes(freq)
        fit = a@np.linalg.lstsq(a[m],y[m],rcond=None)[0]
    before,_ = star.track("before",p,c,w)
    star.memo.clear()
    start = 0
    for d in star.curves.values():
        stop = start+len(d["pdc"])
        d["pdc"] -= fit[start:stop]
        start = stop
    after,_ = star.track("after",p,c,w)
    result = dict(train=m.sum(),freq_d=" ".join(f"{x:.7f}" for x in freq),
           scatter_before=mad(y[m])*1.e6,scatter_after=mad((y-fit)[m])*1.e6)
    for stage,rec in (("before",before),("after",after)):
        result.update({stage+"_"+k:rec.get(k) for k in ("measured","ppm","error","z","drop1")})
    return result


def measure(job):
    n,sol = job
    f = CACHE/"pairs_extra"/str(TRIALS)/f"{n}.json"
    if not f.exists():
        process((n,sol,TRIALS))
    record = json.loads(f.read_text())
    positive = [r for r in record["tests"] if r["sign"]==1 and r["measured"]>=2]
    if not positive:
        return
    r = max(positive,key=lambda v:v["score"])
    summary = dict(number=n,trials=TRIALS,**{k:r[k] for k in ("solution","epoch","period","width",
                   "score","z","measured","drop1","ge","tail","ppm","error","period_sigma")})
    summary["negative_score"] = max(record["dips"][:1])
    cycles = [q["cycle"] for q in r["visits"] if q["status"]=="measured"]
    best = []
    for h in sol:
        if abs(float(h["period"])-r["period"])>3.0001*float(h["period_error"]):
            continue
        d = dict(np.load(path(h["solution"])))
        use = d["usable"]
        if use.any():
            p = d["period"][use]
            offset = d["t0"][use]-r["epoch"]
            offset -= p*np.rint(offset/p)
            residual = np.maximum(*[np.abs(offset-k*(r["period"]-p)) for k in (min(cycles),max(cycles))])
            best.append((residual.min(),h["solution"],int(sum(residual<=r["width"]/2))))
    if best:
        summary["best_days"],summary["best_solution"],summary["common"] = min(best)
    dest = CACHE/"variations"/f"{n}.json"
    if not dest.exists():
        save(dest,clean(periodicity(Visits(n),r["period"],r["epoch"],r["width"])))
    summary.update(json.loads(dest.read_text()))
    return summary


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--final",action="store_true")
    p.add_argument("--workers",type=int,default=3)
    folder = RESULTS if (args:=p.parse_args()).final else CACHE
    sol = jobs()
    ids = sorted(AUDIT|{int(r["number"]) for r in plans(folder) if r["route"]=="pair"})
    print(len(ids),"selected",flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        tests = list(pool.map(measure,[(n,sol[n]) for n in ids]))
    write(folder/"repeat_checks.csv",[r for r in tests if r])
    print(sum(bool(t) for t in tests),"measurable pair maxima")
