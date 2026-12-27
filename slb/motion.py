"""Alternate SAP check for K2. Compare cadences at similar detector positions."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from scipy.spatial import cKDTree
from .archive import CACHE,RESULTS,rows,save,write
from .inventory import contents,paths
from .pixels import shape
from .pulse import checkpoint,clean,events,fast,load

BASE = CACHE/"motion"


def output(n):
    return BASE/str(n)[:5]/(str(n)+".json")


def neighbors(d):
    """Predict the slowly changing response using other visits to this part of the detector."""
    good = np.isfinite(d["dx"]+d["dy"])
    if good.sum()<80:
        return
    t = d["time"][good]
    x = np.column_stack([d["dx"][good]/.04,d["dy"][good]/.04,t/5])
    dist,ix = cKDTree(x).query(x,k=min(len(t),72))
    # No in-pulse sample can train its own response for any of the six pulse widths.
    valid = abs(t[ix]-t[:,None])>1.21
    k = np.argsort(~valid,axis=1,kind="stable")[:,:24]
    ix = np.take_along_axis(ix,k,axis=1)
    valid = np.take_along_axis(valid,k,axis=1)
    delta = x[ix]-x[:,None]
    rho = np.hypot(delta[...,0],delta[...,1])
    use = valid & (rho<=5.) & (abs(delta[...,2])<=4.)
    live = use.sum(axis=1)>=10
    if live.sum()<80:
        return
    indices = np.flatnonzero(good)
    basis = np.concatenate((np.ones((*ix.shape,1)),delta),axis=2)[live]
    weight = (use/(.25+rho**2+delta[...,2]**2))[live]
    return indices[live],indices[ix[live]],basis,weight


def detrend(flux,reg):
    keep,ix,x,w = reg
    y = flux/np.median(flux)-1.
    u = y[ix]
    # Local linear fit with a weak ridge on slopes. Bound the influence of other transients.
    for j in range(2):
        a = x.transpose(0,2,1)*w[:,None,:]
        b = np.linalg.solve(a@x+np.diag([0.,.002,.002,.002]),a@u[:,:,None])
        if j==0:
            residual = u-(x@b)[:,:,0]
            scale = np.maximum(1.e-8,1.4826*np.median(abs(residual),axis=1))
            w = w/np.maximum(1.,abs(residual)/(3.*scale[:,None]))
    return y[keep]-b[:,0,0]


def measure(t,y,cad,items):
    scales = {}
    for r in items:
        w,c = float(r["duration_days"]),float(r["bkjd"])
        if w not in scales:
            z = fast.scan(t,y,np.arange(t[0]+1,t[-1]-1,cad),w,cad)
            scales[w] = max(1.,fast.robust_sigma(z))
        fit = events.measure(t,y,c,w,cad,scales[w])
        yield {k:fit[k] for k in ("amplitude_ppm","error_ppm","z","contrast") if k in fit}


def process(n):
    _,peaks = contents(n)
    tests = []
    for source in paths()[n]:
        section = int(source.stem.split("-c")[1].split("_")[0])
        use = [r for r in peaks if r["section"]==section]
        if not use:
            continue
        info,d = next(load(source,n))
        reg = neighbors(d)
        if reg is None:
            continue
        t = d["time"][reg[0]]
        y = detrend(d["sap"],reg)
        for r,m in zip(use,measure(t,y,info["cadence_days"],use)):
            tests.append(dict(event=r["event"],retained=len(t),**m))
    save(output(n),clean(tests))


def inject(task):
    """Remeasure at the true times to compare the two SAP checks on common injections."""
    n,records = task
    tests = []
    for source in paths()[n]:
        info,d = next(load(source,n))
        g = defaultdict(list)
        for r in records:
            if info["section"]==r["section"]:
                g[r["width"],r["ppm"]].append(r)
        if not g:
            continue
        cad = info["cadence_days"]
        reg = neighbors(d)
        if reg is None:
            continue
        t = d["time"]
        for (w,amp),cases in g.items():
            p,c = cases[0]["period"],cases[0]["bkjd"]
            phase = (t-c+p/2)%p-p/2
            signal = np.mean([shape(phase+cad*j/11,0.,w) for j in range(-5,6)],axis=0)
            y = d["sap"]*(1.+amp*1.e-6*signal)
            items = [dict(r,duration_days=w) for r in cases]
            a = measure(t,y/np.median(y)-1.,cad,items)
            b = measure(t[reg[0]],detrend(y,reg),cad,items)
            for r,x,z in zip(cases,a,b):
                if r["eligible"]:
                    tests.append(dict(width=w,ppm=amp,trigger=r["found"],sap=x.get("z",0)>=2,
                                      available="z" in z,corrected=z.get("z",0)>=2))
    return tests


def shifted(job):
    """Apply the K2 single-event SAP union at each trial phase."""
    from . import timing
    n,sol = job
    original = timing.load(n)["background"]
    if not any(float(r["useful"] or 0)>0 for r in sol):
        return original
    scores = {a["event"]:a.get("z",0) for a in json.loads(output(n).read_text())}
    if not scores:
        return original
    viable = [e for e in contents(n)[1] if not e["support"] and e["stable"]
              and e.get("contrast",-1)>0 and e["sign"]*scores.get(e["event"],0)>=2.]
    if not viable:
        return original
    _,extra = timing.link(n,[dict(e,support=True) for e in viable],sol)
    return {k:np.maximum(v,extra[int(k)]) for k,v in original.items()}


def phases(pool):
    from . import timing
    sol = timing.jobs()
    stars = [r for r in rows(RESULTS/"coverage.csv") if r["match"]=="unique" and
             r["mission"]=="K2" and r["status"]=="searched"]
    todo = [(int(r["number"]),sol[int(r["number"])]) for r in stars]
    counts = defaultdict(int)
    for r,x in zip(stars,pool.map(shifted,todo,chunksize=20)):
        for sign,bank in x.items():
            for j,num in enumerate(bank):
                counts[r["role"],sign,j] += int(num>0)
    write(RESULTS/"motion_phases.csv",[dict(role=role,sign=s,shift=j/timing.PHASES,any_hit=k)
        for (role,s,j),k in sorted(counts.items())])


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inject",action="store_true")
    parser.add_argument("--phases",action="store_true")
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    ps = paths()
    with ProcessPoolExecutor(args.workers) as pool:
        if args.phases:
            return phases(pool)
        if args.inject:
            data = defaultdict(list)
            for h in rows(RESULTS/"injection_stars.csv"):
                n = int(h["number"])
                if n>200000000 and h["observed"]=="1":
                    data[n]=json.loads((CACHE/"injections"/f"{n}.json").read_text())
            grouped = defaultdict(list)
            for tests in pool.map(inject,data.items()):
                for r in tests:
                    grouped[r["ppm"],r["width"]].append(r)
            summary = []
            for (a,w),items in sorted(grouped.items()):
                summary.append(dict(ppm=a,width=w,eligible=len(items),
                    available=sum(q["available"] for q in items),
                    triggers=sum(q["trigger"] for q in items),
                    sap=sum(q["trigger"] and q["sap"] for q in items),
                    corrected=sum(q["trigger"] and q["corrected"] for q in items),
                    either=sum(q["trigger"] and (q["sap"] or q["corrected"]) for q in items)))
            write(RESULTS/"motion_injections.csv",summary)
        else:
            todo = [n for n,files in ps.items() if n>200000000 and not output(n).exists()
                    and all(checkpoint(p).exists() for p in files)]
            print(len(todo),"K2 targets",flush=True)
            for i,_ in enumerate(pool.map(process,todo,chunksize=6),1):
                if i%1000==0:
                    print(i,len(todo),flush=True)


if __name__=="__main__":
    run()
