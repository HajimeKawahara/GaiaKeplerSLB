"""Paired, pre-mask injections into observed SAP and PDCSAP on a reproducible subset."""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor,ThreadPoolExecutor
import argparse
import json
import numpy as np
from .archive import CACHE,RESULTS,rows,save,write
from .inventory import contents,paths
from .pixels import shape
from .pulse import clean,detect,fast,light,sections
from .survey import products,retrieve,process

SEED = 20261227
HEIGHTS = (250,500,1000,2000,4000)
SAMPLE = 120
OUT = CACHE/"injections"


def panel():
    target = list(rows(RESULTS/"targets.csv"))
    result = []
    for j,mission in enumerate(("Kepler","K2")):
        rng = np.random.default_rng([SEED,j])
        stars = sorted(int(r["number"]) for r in target if r["mission"]==mission
                       and r["match"]=="unique" and r["role"]=="new_sample" and int(r["listed"]))
        for i,num in enumerate(rng.choice(stars,size=SAMPLE,replace=False)):
            p = (387.263,845.821) if not j else (32.267,394.177)
            result.append((int(num),p[i%2]))
    return result


def fetch(chosen):
    # Pick up missing panel files well ahead of the sequential survey passes.
    missing = {n for n,_ in chosen if any(not path.exists() for path in paths()[n])}
    task = [v for v in products(missing)]
    print("panel files",len(task),flush=True)
    with ThreadPoolExecutor(2) as pool:
        for n,path in pool.map(retrieve,task):
            process((n,path))


def visible(t,flux,c,w,cad):
    return bool(len(t)>0 and t[0]+1<=c<t[-1]-1 and
                fast.fit_pulse(t,flux,c,w,bin_days=cad))


def match(peaks,c):
    q = [p for p in peaks if p["sign"]==1 and abs(p["bkjd"]-c)<=p["duration_days"]/2]
    return max(q,key=lambda p:p["z"]) if q else None


def test(task):
    n,p = task
    path = OUT/(str(n)+".json")
    if path.exists():
        return json.loads(path.read_text())
    info,original = contents(n)
    mission = "Kepler" if n<200000000 else "K2"
    rng = np.random.default_rng([SEED,n])
    valid = sorted(s for s,(r,path) in info.items() if r["status"]=="usable")
    if not valid:
        return []
    anchor = info[rng.choice(valid)][0]
    epoch = rng.uniform(anchor["first"],anchor["last"])
    trials = []
    for source in paths()[n]:
        for name,sha,file in sections(source,n):
            part = 0 if mission=="Kepler" else int(name.split("-c")[1].split("_")[0])
            d,h = light.extract(file,dict(mission=mission,number=n),part)
            s = h["section"]
            if s not in valid:
                continue
            d["time"] += 2167.
            assert sha==info[s][0]["sha256"]
            cad = h["cadence_days"]
            ok = light.which(d)
            t = d["time"][ok]
            centers = epoch+p*np.arange(np.ceil((t[0]-epoch)/p),np.floor((t[-1]-epoch)/p)+1)
            if not len(centers):
                continue
            y = d["pdc"][ok]/np.median(d["pdc"][ok])-1.
            baseline = [r for r in original if r["section"]==s]
            for w in fast.DURATIONS:
                # Average 11 equally spaced subexposures. The detector remains at native cadence.
                phase = (d["time"]-epoch+p/2)%p-p/2
                template = np.mean([shape(phase+cad*j/11,0.,w) for j in range(-5,6)],axis=0)
                opportunities = [visible(t,y,c,w,cad) for c in centers]
                for a in HEIGHTS:
                    factor = 1.+1.e-6*a*template
                    inj = dict(d,sap=d["sap"]*factor,pdc=d["pdc"]*factor)
                    keep = light.which(inj)
                    assert np.array_equal(ok,keep)
                    _,peaks = detect({k:v[keep] for k,v in inj.items()},cad)
                    for c,eligible in zip(centers,opportunities):
                        found = match(peaks,c)
                        old = match(baseline,c)
                        trials.append(dict(number=n,mission=mission,section=s,bkjd=c,period=p,
                             width=w,ppm=a,eligible=int(eligible),original=int(bool(old)),
                             found=int(bool(found)),support=int(bool(found and found["support"])),
                             z=found["z"] if found else None,
                             amplitude=found["amplitude_ppm"] if found else None))
    save(path,clean(trials))
    return trials


def group(trials):
    stars = defaultdict(list)
    for r in trials:
        stars[r["mission"],r["ppm"],r["width"],r["number"]].append(r)
    roll = defaultdict(Counter)
    for (mission,a,w,n),group in stars.items():
        valid = [r for r in group if r["eligible"]]
        counts = Counter({k:sum(r[k] for r in valid) for k in ("original","found","support")})
        counts.update(systems=1,windows=len(group),eligible=len(valid),detected=int(counts["found"]>0),
                      repeats=int(counts["found"]>=2),
                      clean_found=sum(r["found"] and not r["original"] for r in valid))
        for cyc in (str(len(valid)),"all"):
            roll[mission,a,w,cyc].update(counts)
    return [dict(mission=m,ppm=a,width=w,cycles=k,**counts) for (m,a,w,k),counts in sorted(roll.items())]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch",action="store_true")
    parser.add_argument("--workers",type=int,default=4)
    args = parser.parse_args()
    chosen = panel()
    paths()
    if args.fetch:
        fetch(chosen)
    trials = []
    with ProcessPoolExecutor(args.workers) as pool:
        for i,q in enumerate(pool.map(test,chosen),1):
            trials.extend(q)
            if i%10==0:
                print(i,len(trials),flush=True)
    write(OUT/"trials.csv",trials)
    write(RESULTS/"injection_stars.csv",[dict(number=n,period=p,seed=SEED,
           observed=int((OUT/(str(n)+".json")).exists())) for n,p in chosen])
    summary = group(trials)
    write(RESULTS/"injections.csv",summary)
    for m in ("Kepler","K2"):
        for a in HEIGHTS:
            x = [z for z in summary if z["mission"]==m and z["ppm"]==a and z["cycles"]=="all"]
            print(m,a,[sum(r[k] for r in x) for k in ("eligible","original","found","support")])


if __name__=="__main__":
    main()
