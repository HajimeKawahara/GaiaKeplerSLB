"""Secondary Gaia-only search, with no required single-event detection."""
from concurrent.futures import ProcessPoolExecutor
import argparse
import json
import time
import numpy as np
from .archive import CACHE,CONTROLS,RESULTS,save
from .inventory import contents,paths
from .orbits import path
from .pulse import clean,load,checkpoint
from .timing import jobs
from scripts.search.selection6 import (draw_kernel as dk,rank_kernel as rk,lens_curve as lc,
    dense_search as dense, lens_search as ls, lens_kernel as lk, clock_ranks)

BASE = CACHE/"stacks"
TEST = CONTROLS+(7190639,7373255,3746105,214363970)
TRIALS = 31


def compiled():
    for key,mod in [("draw",dk),("rank",rk)]:
        if not (CACHE/(key+"_peaks.so")).exists():
            mod.build(CACHE)


def output(n):
    return BASE/str(n)[:3]/(str(n)+".json")


def rates(n):
    info,events = contents(n)
    curves = {}
    for src in paths()[n]:
        for h,x in load(src,n):
            if h["status"]!="usable":
                continue
            y = (x["pdc"]/np.median(x["pdc"])-1)*1.e6
            try:
                curves[h["section"]] = lc.make(np.column_stack([x["time"],y]),h["cadence_days"])[0]
            except (ValueError,np.linalg.LinAlgError):
                continue
    return curves


def view(key,z,bank,op,i,sign,method,scores):
    slot = op.idx[i]
    draw = bank.draw[slot]
    p,c,w = bank.period[slot],bank.center[slot],bank.width[slot]
    visits = []
    for ix,g in enumerate(op.grids):
        e = op.entries[(op.entries[:,0]==i)&(op.entries[:,3]==ix)]
        if not len(e):
            continue
        when = c+e[:,1]*p
        assert np.all(abs(when-g.center[e[:,2]])<=.501*g.step)
        # Refit exact times, chords and impact parameters. Use the grid's noise calibration.
        result = lc.parts(g.curve,when,w,bank.mu[slot])
        for k,(a,err,cover,valid) in enumerate(result):
            r = dict(sector=g.sector,cycle=e[k,1],bkjd=when[k],coverage=cover,status="gap")
            if valid:
                y = a-g.bias*err
                r.update(status="measured",ppm=y,error=err*g.scatter,z=y/(err*g.scatter))
            visits.append(r)
    assert len(visits)==len({q["cycle"] for q in visits})>0
    v = ls.heights(visits,sign)
    if v["measured"]>=2:
        ordered = sorted((q for q in visits if q["status"]=="measured"),key=lambda q:-sign*q["z"])
        q = ls.heights(ordered[1:],sign)
        v.update(drop_ppm=q["ppm"],drop_error=q["error"])
    rec = dict(solution=key,method=method,sign=sign,draw=draw,branch=z["branch"][draw],
               model=lk.MODELS[bank.model[slot]],period=p,epoch=c,width=w,expected=bank.amp[slot],
               m2=z["m2"][draw],impact=z["impact"][draw],score=scores[0],grid_width=op.width,
               selected=len(visits),**clock_ranks.tail(scores),**v)
    return dict(rec,visits=visits)


def evaluate(r,curves,trials):
    key = r["solution"]
    with np.load(path(key)) as archive:
        z = {k:(x.astype(float) if x.dtype.kind=="f" else x) for k,x in archive.items()}
    bank = dk.bank(z)
    # The stack extends below the single-event width grid to 1.5 exposures.
    take = (bank.shape>=1.5*.0204336)&(bank.shape<=2.)
    for k,v in vars(bank).items():
        if isinstance(v,np.ndarray):
            setattr(bank,k,v[take])
    out = dict(solution=key,models=bank.all,width_ok=len(bank.period),covered=0,repeated=0,
               visits=0,tests=[])
    if not len(bank.period) or not curves:
        return out
    rng = np.random.default_rng([dense.SEED,int(r["source_id"])])
    moves = {s:np.r_[0.,rng.random(trials)] for s in sorted(curves)}
    opts = list(dk.prepare(bank,curves))
    scores,count = dk.select(CACHE/"draw_peaks.so",opts,bank,moves)
    out.update(covered=np.sum(count>0),repeated=np.sum(count>=2),visits=count.sum())
    tests = {}
    if scores is not None:
        tests["all"] = scores[:,:,0]
        if out["repeated"]:
            tests["repeat"] = scores[:,:,1]
            tests["free"] = dense.signed(CACHE/"rank_peaks.so",bank,opts,moves)
    for method,zs in tests.items():
        for j,sign in enumerate((1,-1)):
            i,a = map(int,zs[0,j,1:])
            assert i>=0 and a>=0
            record = view(key,z,bank,opts[a],i,sign,method,zs[:,j,0])
            out["tests"].append(record)
    return out


def process(job):
    n,solutions = job
    dest = output(n)
    start = time.monotonic()
    curves = rates(n)
    outcomes = [evaluate(r,curves,TRIALS) for r in solutions]
    data = clean(dict(number=n,sections=sorted(curves),trials=TRIALS,outcomes=outcomes))
    save(dest,data)
    if n in TEST:
        print(n,round(time.monotonic()-start,1),
              [(t["solution"],t["method"],round(t.get("z",0),1),round(t.get("drop1",0),1),
                t["measured"]) for q in data["outcomes"] for t in q["tests"] if t["sign"]==1],
              flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--test",action="store_true")
    parser.add_argument("--limit",type=int)
    args = parser.parse_args()
    compiled()
    sol = jobs()
    todo = []
    for n,ps in paths().items():
        if output(n).exists() or (args.test and n not in TEST):
            continue
        active = [r for r in sol[n] if float(r["useful"] or 0.)>0.]
        if active and all(checkpoint(p).exists() for p in ps):
            todo.append((n,active))
    todo.sort(key=lambda t:(t[0] not in TEST,t[0]))
    start = time.monotonic()
    print(len(todo),"stacks available",flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for j,_ in enumerate(pool.map(process,todo[:args.limit]),1):
            if j%50==0:
                print(j,len(todo),round(time.monotonic()-start,1),flush=True)


if __name__=="__main__":
    main()
