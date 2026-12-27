"""Compare transient morphologies over one common set of native cadences."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from .archive import CACHE,RESULTS,save,write
from .follow import location,plans
from .pixels import CAD,mad,shape
from .pulse import clean
from .visits import Visits


def compare(t,y,c,w):
    ok = abs(t-c)<max(1.5,2.5*w)
    t = t[ok]-c
    y = y[ok]*1.e6
    if sum(abs(t)<w/2)<3 or min(sum(t*s>w/2) for s in (-1,1))<7:
        return {}
    base = np.column_stack([t**j for j in range(3)])
    orth = np.linalg.qr(base)[0]
    data = y-orth@(orth.T@y)
    noise = max(1.e-5,mad(np.diff(y))*.7071)
    loss = np.linalg.norm(data)**2
    def fit(models):
        p = models-(models@orth)@orth.T
        raw = p@data
        norm = np.sqrt(np.sum(p**2,axis=1))
        gain = np.divide(raw,norm,out=np.zeros_like(raw),where=norm>.5)
        j = gain.argmax()
        return j,gain[j],raw[j]/max(.25,norm[j]**2)
    centers = np.arange(-.45*w,.45*w+CAD/4,.5*CAD)
    widths = w*np.geomspace(.4,1.8,19)
    center,width = [q.ravel() for q in np.meshgrid(centers,widths)]
    ideal = sum(shape(t[None,:]+shift,center[:,None],width[:,None])
                for shift in (-CAD/3,0,CAD/3))/3.
    support = np.sum(ideal>0,axis=1)
    valid = (support>=4)&(support*CAD/width>=.7)
    if not valid.any():
        return {}
    j,pulse,a = fit(ideal[valid])
    tc,d = center[valid][j],width[valid][j]
    x = t[None,:]-t[abs(t)<.87*w,None]
    fs,ss = [],[]
    for tau in (.06,.15,.4,.8,1.6,4.,1.e6):
        tail = np.exp(-np.maximum(x,0)/(w*tau))
        ss.append(tail*(x>=0))
        if tau<=1.6:
            fs.append(tail*np.exp(np.minimum(x,0)/max(.008,.035*w)))
    step = np.vstack(ss)
    # Steps and exponential recoveries can have either sign.
    j,g_step,_ = fit(np.vstack([step,-step]))
    _,g_flare,_ = fit(np.vstack(fs))
    _,g_smooth,_ = fit(np.exp(-.5*((t[None,:]-center[:,None])/(.42*width[:,None]))**2))
    name,gain = max([("rise_step" if j<len(step) else "drop_step",g_step),
                     ("flare",g_flare),("smooth",g_smooth)],key=lambda q:q[1])
    def delta(z):
        return (max(0.,pulse)**2-max(0.,z)**2)/noise**2
    gap = max(min(abs(t-tc-i*.5*d)) for i in (-1,1))*24
    return dict(center=c+tc,duration=d,refined_ppm=a,white_noise=noise,
               nearest_edge_h=gap,shape_rms=np.sqrt(max(0.,loss-pulse*pulse)/len(t)),
               impulse_gain=pulse/noise,step_margin=delta(g_step),flare_margin=delta(g_flare),
               smooth_margin=delta(g_smooth),alternative=name,margin=delta(gain),
               relative_gain=(pulse-gain)/max(1.e-5,abs(pulse)))


def process(job):
    n,items = job
    star = Visits(n)
    for r in items:
        key = r["test"]
        if r.get("bkjd"):
            windows = [dict(section=int(r["section"]),bkjd=float(r["bkjd"]),width=float(r["duration"]))]
        else:
            windows = [v["row"] for v in json.loads(location(key,"pixels").read_text())]
        out = []
        for target in windows:
            s,c,w = [target[k] for k in ("section","bkjd","width")]
            d = star.curves[s]
            row = dict(test=key,number=n,section=s,bkjd=c,width=w)
            for k in ("pdc","sap"):
                data = compare(d["time"],d[k],c,w)
                row.update({("" if k=="pdc" else "sap_")+a:b for a,b in data.items()})
            out.append(row)
        save(location(key,"forms"),clean(out))


def run(args):
    folder = RESULTS if args.final else CACHE
    selected = list(plans(folder))
    jobs = defaultdict(list)
    for r in selected:
        if not r.get("bkjd") and not location(r["test"],"pixels").exists():
            assert not args.final
            continue
        if not location(r["test"],"forms").is_file():
            jobs[int(r["number"])].append(r)
    print(len(jobs),"targets",flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for i,_ in enumerate(pool.map(process,jobs.items()),1):
            if i%100==0:
                print(i,flush=True)
    table = []
    for r in selected:
        f = location(r["test"],"forms")
        if f.exists():
            table.extend(json.loads(f.read_text()))
    write(folder/"shapes.csv",table)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--final",action="store_true")
    p.add_argument("--workers",type=int,default=4)
    run(p.parse_args())
