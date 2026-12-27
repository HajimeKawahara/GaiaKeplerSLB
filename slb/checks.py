"""Simultaneous peaks, external eclipse clocks and alternative Gaia solutions."""
import argparse
from collections import defaultdict
import json
import numpy as np
from scipy.spatial import cKDTree
from .archive import CACHE,RESULTS,rows,write
from .catalog import CAT,unit
from .follow import plans,location
from .inventory import contents
from .pulse import load,events,fast
from .timing import jobs,packed


def fields():
    signals,listed = defaultdict(list),defaultdict(list)
    for s in rows(RESULTS/"targets.csv"):
        n = int(s["number"])
        if not packed(n).is_file():
            continue
        files,events = contents(n)
        for q,_ in files.values():
            if q["status"]=="usable":
                listed[s["mission"],q["section"],q["channel"]].append((q["first"],q["last"],n))
        for e in events:
            part = e["section"]
            signals[s["mission"],part,files[part][0]["channel"]].append(
                (e["bkjd"],n,e["z"],e["duration_days"]))
    return {k:np.array(sorted(v)) for k,v in signals.items()},listed


def eclipses():
    clocks,channels = [],defaultdict(set)
    for j,r in enumerate(rows(CAT/"ephemerides.csv")):
        n = int(r["number"])
        mission = "Kepler" if n<200000000 else "K2"
        clocks.append(r)
        for s,ch in json.loads(r["channels"]).items():
            if s and ch:
                channels[mission,int(s),int(ch)].add(j)
    ra,dec = np.array([[r["ra"],r["dec"]] for r in clocks],float).T
    return clocks,channels,cKDTree(unit(ra,dec))


def checks(r,s,c,w,signals,listed,clocks,channels,tree,sol):
    n = int(r["number"])
    info = contents(n)[0][s][0]
    key = r["mission"],s,info["channel"]
    center = unit(info["image_ra"],info["image_dec"])
    xy = tree.query_ball_point(center,np.deg2rad(12/3600))
    own,near,align,hosts = [],[],[],[]
    p = float(r["period"])
    for j in set(xy)|channels[key]:
        h = clocks[j]
        cycle,t = float(h["period"]),float(h["epoch"])
        dt = (c-t+.5*cycle)%cycle-.5*cycle
        match = abs(cycle-p)<.015*p
        ref = h["number"]+"-"+h["name"]
        if int(h["number"])==n:
            own.append(h["name"])
            hosts.append((abs(np.log(cycle/p)),abs(dt),h["name"],cycle,t,dt))
        if j in xy or int(h["number"])==n:
            near.append(ref)
        if abs(dt)<.5*w and j in channels[key]:
            align.append((abs(dt),ref,cycle,match))
    align.sort()
    samp = signals.get(key,np.empty((0,4)))
    window = max(.06,.25*w)
    left,right = np.searchsorted(samp[:,0],[c-window,c+window])
    sub = samp[left:right]
    other = sub[sub[:,1]!=n]
    bysign = [len(np.unique(other[other[:,2]*sign>0,1])) for sign in (1,-1)]
    # The denominator measures the span of the usable section and can include internal gaps.
    total = sum(a<=c<=b for a,b,n0 in listed[key])
    # Catalog inclination is only a conflict flag for an SB1 tested conditionally.
    alternatives = [q for q in sol[n] if q["inc"] and float(q["inc_error"] or 0)>0 and
                 abs(float(q["period"])-p)<max(.03*p,3.*float(q["period_error"] or 0))]
    sides = [(abs(float(q["inc"])-90.)/float(q["inc_error"]),q["solution"]) for q in alternatives]
    m = dict(test=r["test"],number=n,section=s,bkjd=c,channel=key[-1],width=w,
         other_rise=bysign[0],other_dip=bysign[1],other_any=len(np.unique(other[:,1])),
         across=total,own=" ".join(sorted(own)),near=" ".join(sorted(near)),
         clock_hits=len(align),similar_period=" ".join(a[1] for a in align if a[3]),
         mars_window=bool(key[:2]==("K2",12) and 2937<=c<2962))
    if sides:
        m.update(closest_edge_sigma=min(sides)[0],edge_solution=min(sides)[1])
    if hosts:
        _,_,name,cycle,t,dt = min(hosts)
        m.update(host_clock=name,host_period=cycle,host_epoch=t,host_dt_days=dt)
    if len(other):
        t,x,z,d = other[np.argmax(abs(other[:,2]))]
        m.update(other_number=int(x),other_z=z,other_dt=t-c)
    if align:
        m.update(closest_name=align[0][1],closest_dt=align[0][0],closest_period=align[0][2])
    return m


def common_mode(signals,listed):
    """Remeasure all available targets on the same output at each fitted lead clock."""
    from .lead import TARGETS
    for n,(s,_,_) in TARGETS.items():
        folder = RESULTS/str(n)
        lead = next(rows(folder/"joint.csv"))
        c,w = float(lead["epoch"]),float(lead["width"])
        channel = contents(n)[0][s][0]["channel"]
        key = ("Kepler",s,channel)
        out = []
        for a,b,num in listed[key]:
            if not a<=c<=b:
                continue
            entry,path = contents(num)[0][s]
            h,lc = next(load(path,num,entry["product"]))
            row = dict(number=num,channel=channel,bkjd=c,width=w)
            step,t = h["cadence_days"],lc["time"]
            for label in ("pdc","sap"):
                y = lc[label]/np.median(lc[label])-1.
                grid = np.arange(t.min()+1.,t.max()-1.,step)
                noise = max(1.,fast.robust_sigma(fast.scan(t,y,grid,w,step)))
                fit = events.measure(t,y,c,w,step,noise)
                if fit:
                    row.update({label+"_ppm":fit["amplitude_ppm"],label+"_z":fit["z"]})
            out.append(row)
        write(folder/"channel.csv",out)
        # Use all outputs and the same duration for each comparison in this quarter.
        x = np.concatenate([v for k,v in signals.items() if k[:2]==key[:2]])
        left,right = np.median(np.array(listed[key])[:,:2],axis=0)
        grid = np.arange(left+2.,right-2.,.2)
        counts = []
        for sign in (1,-1):
            t = np.sort(x[x[:,2]*sign>0,0])
            def total(q):
                return t.searchsorted(q+w/2)-t.searchsorted(q-w/2)
            comparison = total(grid)
            counts.append(dict(section=s,bkjd=c,width=w,sign=sign,including_target=total(c),
                         grid=len(grid),median=np.median(comparison),p95=np.quantile(comparison,.95),
                         rank=np.mean(comparison>=total(c))))
        write(folder/"simultaneous.csv",counts)


def run(folder):
    sol = jobs()
    args = *fields(),*eclipses(),sol
    out = []
    for r in plans(folder):
        if r.get("bkjd"):
            out.append(checks(r,int(r["section"]),float(r["bkjd"]),float(r["duration"]),*args))
        else:
            f = location(r["test"],"pixels")
            if not f.exists() and folder==CACHE:
                continue
            for chunk in json.loads(f.read_text()):
                d = chunk["row"]
                out.append(checks(r,d["section"],d["bkjd"],d["width"],*args))
    write(folder/"flags.csv",out)
    if folder==RESULTS:
        common_mode(*args[:2])
    print(len(out),"windows")
    for r in out:
        if r["test"] in ("4751561-9-1","5015667-8-1"):
            print(r)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--final",action="store_true")
    run(RESULTS if p.parse_args().final else CACHE)
