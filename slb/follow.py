"""Measure every predicted cycle and validate the strongest windows on pixel data."""
import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from astropy.io import fits
from .archive import CACHE,RESULTS,rows,save,write
from .motion import neighbors,detrend,measure
from .pixels import CAD,check,read,motion_slices,product,shape,mad
from .pulse import clean
from .visits import Visits
from .screen import model_tests

BASE = CACHE/"follow"


def plans(folder):
    sol = {r["solution"]:r for r in rows(RESULTS/"orbits.csv")}
    for r in rows(folder/"screen.csv"):
        yield r
    for r in rows(folder/"secondary_screen.csv"):
        model = sol[r["solution"]]
        if float(r["z"])<5.5 or float(r["tail"])>.0625:
            continue
        if (r["expected"] and .05<float(r["ppm"])/float(r["expected"])<3.
                and float(r["width"])<2.5*float(model["central_d"] or 0)):
            yield r
    if (folder/"broader.csv").is_file():
        yield from rows(folder/"broader.csv")


def location(key,stage):
    return BASE/stage/key[:3]/(key+".json")


def clocks(r):
    yield "input",float(r["period"]),float(r["epoch"]),float(r["width"])
    if r.get("bkjd"):
        c,w = float(r["bkjd"]),float(r["duration"])
        if r.get("pair_period"):
            yield "alias",float(r["pair_period"]),c,w
        yield "anchored",float(r["period"]),c,w


def track(job):
    n,items = job
    v = Visits(n)
    pos = [e for e in v.peaks if e["sign"]>0 and e["support"]]
    neg = [e for e in v.peaks if e["sign"]<0 and e["support"]]
    info = dict(peaks=len(v.peaks),supported_up=len(pos),supported_down=len(neg),
           max_up=max([0]+[a["z"] for a in pos]),max_down=max([0]+[-a["z"] for a in neg]))
    negative = [t for t in model_tests(n) if t["sign"]<0 and t["measured"]]
    if negative:
        q = max(negative,key=lambda t:t["z"])
        info.update(dip_z=q["z"],dip_method=q["method"],dip_period=q["period"],
                    dip_width=q["width"],dip_epoch=q["epoch"],dip_ppm=q["ppm"])
    for r in items:
        key = r["test"]
        dest = location(key,"times")
        data = []
        for name,p,c,w in clocks(r):
            rec,visits = v.track(key,p,c,w,expected=float(r["expected"] or 0))
            rec.update(info,name=name)
            if r.get("bkjd"):
                # Test repeatability using cycles away from the triggering event.
                others = [z for z in visits if z["status"]=="measured" and abs(z["bkjd"]-float(r["bkjd"]))>.5*p]
                rec["other"] = len(others)
                for band in ("","sap_"):
                    if others:
                        error = np.array([z["sap_err" if band else "error"] for z in others])
                        val = np.array([z[band+"ppm"] for z in others])
                        mu = np.average(val,weights=error**-2)
                        sig = np.sum(error**-2)**-.5
                        rec.update({band+"other_ppm":mu,band+"other_error":sig,
                                    band+"other_z":mu/sig,
                                    band+"repeat_gap":(float(r["ppm"])-mu)/np.hypot(sig,float(r["error"]))})
            data.append(dict(summary=rec,visits=[dict(z,name=name) for z in visits]))
        save(dest,clean(dict(test=key,clocks=data)))


def positions(d,c,w):
    reg = neighbors(d)
    if reg is None:
        return {}
    t = d["time"][reg[0]]
    out = {}
    for key in ("sap","pdc"):
        y = detrend(1+d[key],reg)
        u = next(measure(t,y,CAD,[dict(duration_days=w,bkjd=c)]))
        if u:
            out.update({"roll_"+key+"_z":u["z"],"roll_"+key+"_ppm":u["amplitude_ppm"]})
    return out


def diagnostics(d,c,w):
    dt = d["time"]-c
    ok = abs(dt)<=max(1.5,2.5*w)
    t = dt[ok]
    h = shape(t,0,w)
    side = abs(t)>.6*w
    if min(sum(side&(t*a>0)) for a in (-1,1))<7 or sum(h>0)<3:
        return {}
    base = np.column_stack([t**j for j in range(3)])
    out = {}
    for key in ("pdc","sap","background","cx","cy","dx","dy"):
        y = d[key][ok]
        finite = np.isfinite(y)
        ix = finite&side
        if ix.sum()<15 or sum(finite&(h>0))<3:
            continue
        f = y-base@np.linalg.lstsq(base[ix],y[ix],rcond=None)[0]
        scale = mad(f[ix])
        if scale<=0:
            continue
        center = finite&(h>0)
        amp = f[center]@h[center]/(h@h)
        out[key+"_contrast"] = amp/scale
        if key=="pdc":
            def score(test):
                # All shape comparisons use the same residual and flanks.
                den = np.linalg.norm(test)*scale
                return f@test/den if den else 0.
            out.update(out_noise=scale*1.e6,linear_z=score(h),flank_ppm=amp*1.e6,
                       after_peak=sum((f[center]>0)&(t[center]>0))/center.sum(),
                       asymmetry=score(h*np.sign(t)),largest_fraction=max(f[center])/max(1.e-12,np.sum(abs(f[center]))))
            templates = []
            for peak in t[center]:
                for duration in (.15,.4,.8):
                    q = (t-peak)/w
                    templates.append(np.exp(-np.maximum(-q/.04,q/duration)))
            out["flare_z"] = max(map(score,templates))
    return out


def stamps(job):
    n,items = job
    v = Visits(n)
    loaded = {}
    for r in items:
        key = r["test"]
        dest = location(key,"pixels")
        if r.get("bkjd"):
            windows = [(int(r["section"]),float(r["bkjd"]),float(r["duration"]))]
        else:
            tests = [t for t in model_tests(n) if t["sign"]==1 and t["method"]==r["method"]
                     and t["solution"]==r["solution"] and abs(t["epoch"]-float(r["epoch"]))<1.e-6]
            assert len(tests)==1
            visits = sorted((z for z in tests[0]["visits"] if z["status"]=="measured"),key=lambda z:-z["z"])
            windows = [(z["sector"],z["bkjd"],float(r["width"])) for z in visits[:3]]
        output = []
        for s,c,w in windows:
            info,d = v.info[s][0],v.curves[s]
            if s not in loaded:
                pixel = read(info,cadence=d["cadence"])
                with fits.open(product(info),memmap=False) as hd:
                    t = hd[1].data["TIME"].astype(float)
                    flags = hd[1].data["QUALITY"].astype(np.int64)
                loaded[s] = pixel,t,flags
            stamp,t,flags = loaded[s]
            mask = abs(t-c)<.5*w
            record = dict(number=n,test=key,section=s,bkjd=c,width=w,channel=info["channel"],
                    crowding=info["crowding"],flux_fraction=info["flux_fraction"],
                    flagged=sum(mask&(flags!=0)),thruster=sum(mask&((flags&1572864)!=0)),
                    rolling=sum(mask&((flags&393216)!=0)),**diagnostics(d,c,w))
            if info["mission"]=="K2":
                record.update(positions(d,c,w))
            for corrected in (False,True):
                h,_ = check(stamp,c,w,corrected,period=float(r["period"]))
                record.update({("corrected_" if corrected else "")+a:b for a,b in h.items()
                              if not corrected or a not in ("product","sha256","aperture","stamp")})
            slices = motion_slices(stamp,c,w)
            good = [q for q in slices if q["max_z"]>=3.]
            if len(good)>1:
                record.update(drift=np.hypot(good[-1]["x"]-good[0]["x"],good[-1]["y"]-good[0]["y"]),
                      hot_pixels=len(set((q["hot_x"],q["hot_y"]) for q in good)))
            output.append(dict(row=record,slices=slices))
        save(dest,clean(output))


def combine(folder,items):
    clocks,measurements,pixels,drift = [],[],[],[]
    for r in items:
        key = r["test"]
        data = json.loads(location(key,"times").read_text())
        for q in data["clocks"]:
            clocks.append(q["summary"])
            measurements.extend(q["visits"])
        for q in json.loads(location(key,"pixels").read_text()):
            a = q["row"]
            pixels.append(a)
            drift.extend(dict(test=key,section=a["section"],center=a["bkjd"],**t) for t in q["slices"])
    for name,table in [("clocks",clocks),("visits",measurements),("pixels",pixels),("drift",drift)]:
        print(name,len(table))
        write(folder/(name+".csv"),table)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",choices=["times","pixels","combine"])
    p.add_argument("--workers",type=int,default=2)
    p.add_argument("--final",action="store_true")
    p.add_argument("--limit",type=int)
    args = p.parse_args()
    folder = RESULTS if args.final else CACHE
    selected = list(plans(folder))
    assert len(set(r["test"] for r in selected))==len(selected)
    if args.stage=="combine":
        return combine(folder,selected)
    jobs = defaultdict(list)
    for r in selected:
        if args.final or not location(r["test"],args.stage).is_file():
            jobs[int(r["number"])].append(r)
    print(len(selected),"tests,",len(jobs),"remaining stars",flush=True)
    fn = track if args.stage=="times" else stamps
    failed = 0
    with ProcessPoolExecutor(args.workers) as pool:
        futures = [(n,pool.submit(fn,(n,tests))) for n,tests in list(jobs.items())[:args.limit]]
        for i,(n,job) in enumerate(futures,1):
            try:
                job.result()
            except Exception as error:
                import traceback
                print("Failed",n,error,flush=True)
                traceback.print_exc()
                failed += 1
            if i%25==0 or i==len(futures):
                print(i,len(futures),failed,flush=True)
    if failed:
        raise SystemExit(1)


if __name__=="__main__":
    main()
