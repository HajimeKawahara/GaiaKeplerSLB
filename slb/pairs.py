"""Photometry-selected repeat search near a Gaia period, independent of orbital phase."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import time
import numpy as np
from .archive import CACHE,CONTROLS,RESULTS,save,write
import json
from .inventory import contents,paths
from .pulse import checkpoint,clean
from .stack import TEST,clock_ranks,lc,ls,rates
from .timing import jobs
from scripts.search.selection6 import pair_kernel as pk

BASE = CACHE/"pairs"
TRIALS = 31


def output(n):
    return BASE/str(n)[:3]/(str(n)+".json")


def reference():
    items = []
    for n in CONTROLS+(7190639,7373255):
        if output(n).is_file():
            for t in json.loads(output(n).read_text())["tests"]:
                items.append(dict(number=n,**{k:v for k,v in t.items() if k!="visits"}))
    write(RESULTS/"pilot/photometric_periods.csv",items)


def summarize(h,grids,sign,result):
    score,c,p,_,_,gap,count,pairs = result
    offsets = (p-float(h["period"]))/float(h["period_error"])
    assert abs(offsets)<=3.00001
    visits = []
    z = []
    for k,(g,i) in sorted(pk.visits(grids,c,p).items()):
        t = c+k*p
        q = dict(sector=g.sector,cycle=k,bkjd=t,anchor=(k==0 or k==gap),**lc.exact(g,t))
        z.append(sign*g.scores[i,0])
        visits.append(q)
    assert len(visits)==count and abs(pk.score(z,offsets)-score)<1.e-6
    v = ls.heights(visits,sign)
    if v["measured"]>1:
        ordered = sorted((q for q in visits if q["status"]=="measured"),key=lambda q:-sign*q["z"])
        d = ls.heights(ordered[1:],sign)
        v.update(drop_ppm=d["ppm"],drop_error=d["error"])
    return dict(solution=h["solution"],sign=sign,score=score,epoch=c,period=p,period_sigma=offsets,
                width=grids[0].width,separation=int(gap),pairs=int(pairs),visits=visits,**v)


def process(job):
    n,sol,trials = job
    start = time.monotonic()
    files,_ = contents(n)
    spans = [(h["first"],h["last"]) for h,p in files.values() if h["status"]=="usable"]
    length = max(y for x,y in spans)-min(x for x,y in spans) if spans else 0.
    limits = {}
    for r in sol:
        p,dp = float(r["period"]),float(r["period_error"] or 0.)
        lo,hi = max(p*.5,p-3*dp),min(p*1.5,p+3*dp)
        if dp>0 and p>.1 and lo<=length+.8:
            limits[r["solution"]] = (p,dp,hi)
    curves = rates(n) if limits else {}
    rng = np.random.default_rng([518251,int(sol[0]["source_id"]),0])
    shifts = {s:np.r_[0.,rng.random(trials)] for s in sorted(curves)}
    best,totals = {},{1:0,-1:0}
    peak = {s:np.full(trials+1,pk.FLOOR) for s in (1,-1)}
    upper = max([hi for p,dp,hi in limits.values()],default=0.)
    for w in pk.WIDTHS:
        if w>=.12*upper or not curves:
            continue
        grids = [lc.map_times(t,s,w,pk.MU,upper) for s,t in sorted(curves.items())]
        grids = [g for g in grids if g is not None]
        if not grids:
            continue
        for g in grids:
            g.step = float((g.start+g.step)-g.start)
        for sign in (1,-1):
            seeds,_ = pk.peaks(grids,sign)
            if len(seeds)<2:
                continue
            for r in sol:
                key = r["solution"]
                if key not in limits:
                    continue
                p,sigma,hi = limits[key]
                if w>=.12*hi:
                    continue
                a = pk.search(CACHE/"pair_scan.so",grids,(p,sigma),sign,shifts,seeds)
                peak[sign] = np.maximum(peak[sign],a[:,0])
                totals[sign]+=int(a[0,7])
                if a[0,7] and a[0,0]>best.get((key,sign),{}).get("score",pk.FLOOR):
                    best[key,sign] = summarize(r,grids,sign,a[0])
    for (key,sign),v in best.items():
        z = peak[sign].copy()
        v["winner"] = v["score"]==z[0]
        z[0] = v["score"]
        v.update(clock_ranks.tail(z))
    out = clean(dict(number=n,span=length,solutions=list(limits),sections=sorted(curves),
               hypotheses=totals,tests=list(best.values()),trials=trials,
               rises=peak[1].tolist(),dips=peak[-1].tolist()))
    dest = output(n) if trials==TRIALS else CACHE/"pairs_extra"/str(trials)/f"{n}.json"
    save(dest,out)
    if n in TEST:
        print(n,round(time.monotonic()-start,1),[(q["solution"],round(q["period"],5),q["width"],
              round(q["score"],1),round(q.get("z",0.),1),q["measured"])
              for q in out["tests"] if q["sign"]==1],flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--test",action="store_true")
    parser.add_argument("--limit",type=int)
    parser.add_argument("--numbers",type=int,nargs="+")
    parser.add_argument("--trials",type=int,default=TRIALS)
    args = parser.parse_args()
    if not (CACHE/"pair_scan.so").exists():
        pk.build(CACHE)
    sol = jobs()
    todo = []
    for n,ps in paths().items():
        if args.numbers and n not in args.numbers:
            continue
        if (output(n).exists() and args.trials==TRIALS) or (args.test and n not in TEST):
            continue
        if all(checkpoint(p).exists() for p in ps):
            todo.append((n,sol[n],args.trials))
    todo.sort(key=lambda t:(t[0] not in TEST,t[0]))
    start = time.monotonic()
    print(len(todo),"stars ready",flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for j,_ in enumerate(pool.map(process,todo[:args.limit]),1):
            if j%100==0:
                print(j,len(todo),round(time.monotonic()-start,1),flush=True)


if __name__=="__main__":
    main()
