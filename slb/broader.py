"""Post-selection audit for isolated pulses that a finite catalog draw bank can miss."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from . import motion,timing
from .archive import CACHE,RESULTS,rows,write
from .inventory import contents
from .orbits import path
from .screen import context


def test(job):
    star,solutions = job
    n = int(star["number"])
    if not timing.packed(n).exists():
        return []
    hs = [h for h in solutions if float(h["period"])>=35 and h["status"]=="ok" and
          (h["edge_assumed"]=="True" or abs(float(h["inc"])-90.)<=3.*float(h["inc_error"] or 0)+.3)]
    if not hs:
        return []
    files,events = contents(n)
    if not events:
        return []
    m = motion.output(n)
    scores = {q["event"]:q.get("z",0) for q in json.loads(m.read_text())} if m.exists() else {}
    up = [e for e in events if e["sign"]>0 and e["stable"] and e.get("contrast",-1)>0 and (
             e["support"] or scores.get(e["event"],0)>=2. or e["z"]>=10.)]
    if not up:
        return []
    # The strongest single events get a wider timing check regardless of target variability.
    candidates = [e for e in sorted(up,key=lambda q:-q["z"])[:4] if e["z"]>=7.
             and (e["z"]>=12. or len(up)<=8) and .0<e["amplitude_ppm"]<4.e4]
    if not candidates:
        return []
    best = {}
    for h in hs:
        key = h["solution"]
        d = dict(np.load(path(key)))
        p = d["period"]
        # Test plausibility near conjunction without requiring a transiting inclination
        # and a matching center to occur in the same sparse draw. Keep the original flags.
        wd = (d["m2"]>=.25)&(d["m2"]<=1.4)
        heavy = (d["m2"]>=1.2)&(d["m2"]<100.)
        amp = np.where(heavy,d["amplitude_point"],d["amplitude_wd"])*1.e6
        for e in candidates:
            c,w,y = e["bkjd"],e["duration_days"],e["amplitude_ppm"]
            ratio = w/d["duration_central"]
            dt = np.abs((c-d["t0"]+.5*p)%p-.5*p)
            near = (dt<np.maximum(.02*p,1.5*w))&(wd|heavy)&d["detached"]
            ok = near&(ratio>=.18)&(ratio<=3.)&(y>=.05*amp)&(y<=3.*amp)
            if ok.sum()<4:
                continue
            # Rank by time and scale. The event is used to choose the draw.
            eligible = np.flatnonzero(ok)
            score = (np.abs(np.log(y/amp[ok]))+np.abs(np.log(ratio[ok]))+
                     dt[ok]/np.maximum(.005*p[ok],w)+np.minimum(.005*d["impact"][ok],2.))
            j = eligible[score.argmin()]
            event = e["event"]
            if event in best and best[event]["distance"]<=score.min():
                continue
            best[event] = dict(context(star),test=event,route="broader",solution=key,
                 kind=h["kind"],method="relaxed",period=p[j],epoch=d["t0"][j],
                 width=d["duration_central"][j],draw=j,node=d["branch"][j],expected=amp[j],
                 z=e["z"],ppm=y,error=e["error_ppm"],bkjd=c,section=e["section"],duration=w,
                 red=e["reduced"],sap_z=e["sap_z"],motion_z=scores.get(event),
                 channel=files[e["section"]][0]["channel"],eligible=ok.sum(),
                 near_days=dt[j],distance=score.min(),impact=d["impact"][j],up=len(up))
    return list(best.values())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers",type=int,default=4)
    p.add_argument("--final",action="store_true")
    args = p.parse_args()
    folder = RESULTS if args.final else CACHE
    take = {r["test"] for r in rows(folder/"screen.csv")}
    sol = timing.jobs()
    queue = [(s,sol[int(s["number"])]) for s in rows(RESULTS/"targets.csv")]
    with ProcessPoolExecutor(args.workers) as pool:
        out = [q for items in pool.map(test,queue,chunksize=32) for q in items if q["test"] not in take]
    out.sort(key=lambda r:-r["z"])
    write(folder/"broader.csv",out)
    print(len(out),"additional pulses on",len(set(r["number"] for r in out)),"targets")


if __name__=="__main__":
    main()
