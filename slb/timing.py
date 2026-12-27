"""Link blind events to Gaia draws and run the same tests with shifted orbital phases."""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
import argparse
import gzip
import json
import numpy as np
from .archive import CACHE, CONTROLS, RESULTS, rows, write
from .catalog import CAT
from .inventory import contents,paths
from .orbits import path
from .pulse import checkpoint,clean

PHASES = 16
BASE = CACHE/"timing"


def packed(n):
    return BASE/str(n)[:3]/(str(n)+".json.gz")


def load(n):
    with gzip.open(packed(n),"rt") as f:
        return json.load(f)


def alternatives(events,h):
    """Find photometry-selected cycle aliases without conditioning on a predicted epoch."""
    p,s = float(h["period"]),float(h["period_error"] or 0.)
    t,w,a,z,ok = np.array([[r["bkjd"],r["duration_days"],abs(r["amplitude_ppm"]),
                            abs(r["z"]),r["support"]] for r in events]).T
    result = []
    for i,r in enumerate(events):
        gap = abs(t[i]-t)
        lo = np.maximum(1,np.ceil(gap/(p+3*s)))
        hi = np.floor(gap/(p-3*s)) if p>3*s else np.full(len(t),np.inf)
        j = np.flatnonzero((gap>0)&(hi>=lo))
        good = j[(ok[j]==1)&(ok[i]==1)]
        rec = dict(aliases=len(j),supported_pairs=len(good))
        if len(j):
            k = good if len(good) else j
            # Prefer similar duration and height, then larger local scores.
            score = np.minimum(z[k],12)*np.exp(-abs(np.log(w[k]/w[i]))-abs(np.log(a[k]/a[i])))
            q = k[score.argmax()]
            cycles = int(np.clip(np.rint(gap[q]/p),lo[q],hi[q]))
            rec.update(partner=events[q]["event"],cycles=cycles,first_alias=int(lo[q]),
                       last_alias=int(hi[q]) if np.isfinite(hi[q]) else "unbounded",
                       pair_period=gap[q]/cycles)
        result.append(rec)
    return result


def crossings(draw,cycle,size):
    """How many distinct orbital cycles are represented by each draw?"""
    if not len(draw):
        return np.zeros(size,int)
    c = cycle.astype(np.int64)-int(cycle.min())
    span = int(c.max())+1
    return np.bincount(np.unique(draw*span+c)//span,minlength=size)


def align(c,w,t0,period):
    """Sparse indices, cycle number and forecast residual for all D/2 matches."""
    values = []
    for a in range(0,len(c),128):
        dt = (c[a:a+128,None]-t0)
        k = np.rint(dt/period)
        dt -= k*period
        i,j = np.nonzero(abs(dt)<=.5*w[a:a+128,None])
        values.append((i+a,j,k[i,j],dt[i,j]))
    return [np.concatenate(r) for r in zip(*values)]


def compatible(i,j,w,a,values):
    """Deliberately loose review flag. Permit 10-fold dilution or a 3-fold excess."""
    d,wd,pt = values
    width = (w[i]>=.4*d[j])&(w[i]<=2.5*d[j])
    return width & (((.1*wd[j]<=a[i])&(a[i]<=3*wd[j])) |
                    ((.1*pt[j]<=a[i])&(a[i]<=3*pt[j])))


def by_node(events,h,b,d,background):
    branch = d["branch"]==b
    p,t0,u,dt,wd,pt = [d[k][branch] for k in (
            "period","t0","usable","duration","amplitude_wd","amplitude_point")]
    geom = d["detached"][branch] & (d["impact"][branch]<1)
    c,w,a,ok = np.array([[r["bkjd"],r["duration_days"],abs(r["amplitude_ppm"]),
                          r["support"]] for r in events]).T
    ok = ok.astype(bool)
    values = (dt,np.where(d["usable_wd"][branch],1.e6*wd,0.),
                 np.where(d["usable_nsbh"][branch],1.e6*pt,0.))
    i,j,k,resid = align(c,w,t0,p)
    raw = crossings(j,k,len(p))
    fit = compatible(i,j,w,a,values)
    gate = ok[i]&fit
    repeat = crossings(j[gate],k[gate],len(p))
    def count(mask):
        return np.bincount(i[mask],minlength=len(c))
    nt = np.bincount(i,minlength=len(c))
    ng,nu,nf = map(count,[geom[j],u[j],fit])
    nj,nju,nr = map(count,[raw[j]>=2,(raw[j]>=2)&u[j],(repeat[j]>=2)&gate])
    # Keep the index for a deterministic follow-up, including when no compact model fits.
    order = np.lexsort((j,abs(resid),-raw[j].clip(max=10),-np.minimum(repeat[j],10),
                        -u[j].astype(int),-fit.astype(int),i))
    selected = np.full(len(c),-1,int)
    if len(i):
        first = np.r_[True,np.diff(i[order])!=0]
        selected[i[order[first]]] = order[first]
        assert np.all(repeat[j[selected[nr>0]]]>=2)
    profile = []
    sd = np.flatnonzero(branch)
    for m,r in enumerate(events):
        q = selected[m]
        rec = dict(event=r["event"],solution=h["solution"],node=int(b),draws=len(p),hits=int(nt[m]),
                   geometry=int(ng[m]),lens=int(nu[m]),scale=int(nf[m]),joint=int(nj[m]),
                   joint_lens=int(nju[m]),joint_supported=int(nr[m]),fraction=nt[m]/len(p))
        if q>=0:
            rec.update(draw=int(sd[j[q]]),cycle=int(k[q]),offset_hours=resid[q]*24)
        profile.append(rec)
    background[0] = max(background[0],repeat.max())
    if np.any(u) and ok.any():
        use = np.flatnonzero(u)
        for n in range(1,PHASES):
            y,z,cycles,_ = align(c[ok],w[ok],t0[u]+p[u]*(n/PHASES),p[u])
            keep = compatible(y,use[z],w[ok],a[ok],values)
            count_shift = crossings(z[keep],cycles[keep],len(use))
            background[n] = max(background[n],count_shift.max())
    return profile


def link(n,events,solutions):
    pairs = []
    tests = {s:np.zeros(PHASES,int) for s in (1,-1)}
    for h in solutions:
        if h["status"]!="ok":
            continue
        with np.load(path(h["solution"])) as store:
            d = dict(store)
        for sign in (1,-1):
            chosen = [r for r in events if r["sign"]==sign]
            if not chosen:
                continue
            companions = alternatives(chosen,h)
            for b in range(int(h["nodes"])):
                profile = by_node(chosen,h,b,d,tests[sign])
                pairs.extend(dict(r,**a) for r,a in zip(profile,companions))
    return pairs,tests


def process(job):
    n,sol = job
    dest = packed(n)
    _,events = contents(n)
    if events:
        links,null = link(n,events,sol)
    else:
        links,null = [],{s:np.zeros(PHASES,int) for s in (1,-1)}
    data = dict(number=n,links=links,background={str(k):v.tolist() for k,v in null.items()})
    dest.parent.mkdir(parents=True,exist_ok=True)
    tmp = dest.with_suffix(".tmp")
    with gzip.open(tmp,"wt",compresslevel=3) as f:
        json.dump(clean(data),f,allow_nan=False,separators=(",",":"))
    tmp.replace(dest)


def controls(solutions):
    peaks = {r["event"]:r for n in CONTROLS if n in solutions for r in contents(n)[1]}
    info,summary = [],[]
    for n in CONTROLS:
        if n not in solutions:
            summary.append(dict(number=n,catalog="absent"))
            continue
        e = [peaks[r["event"]] for r in rows(RESULTS/"pilot/windows.csv")
             if r["sign"]=="1" and int(r["number"])==n and r["event"]]
        links,_ = link(n,e,solutions[n])
        info.extend(links)
        for h in solutions[n]:
            d = dict(np.load(path(h["solution"])))
            for b in range(int(h["nodes"])):
                use = d["branch"]==b
                dt = d["t0"][use,None]-[r["bkjd"] for r in e]
                p = d["period"][use,None]
                dt -= p*np.rint(dt/p)
                count = (abs(dt)<=np.array([r["duration_days"] for r in e])/2).sum(1)
                summary.append(dict(number=n,catalog=h["kind"],solution=h["solution"],node=b,
                   draws=len(p),triggers=len(e),some=(count>0).sum(),multiple=(count>=2).sum(),
                   all=(count==len(e)).sum(),lens_multiple=((count>=2)&d["usable"][use]).sum(),
                   lens_all=((count==len(e))&d["usable"][use]).sum()))
    write(RESULTS/"pilot/links.csv",info)
    write(RESULTS/"pilot/timing.csv",summary)


def jobs():
    out = defaultdict(list)
    for q in rows(RESULTS/"orbits.csv"):
        out[int(q["number"])].append(q)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=5)
    parser.add_argument("--limit",type=int)
    args = parser.parse_args()
    sol = jobs()
    controls(sol)
    available = [n for n,ps in paths().items() if all(checkpoint(p).exists() for p in ps)]
    todo = [(n,sol[n]) for n in available if not packed(n).exists()][:args.limit]
    print("ready",len(available),"remaining",len(todo),flush=True)
    with ProcessPoolExecutor(args.workers) as pool:
        for j,_ in enumerate(pool.map(process,todo,chunksize=4),1):
            if j%1000==0:
                print(j,len(todo),flush=True)


if __name__=="__main__":
    main()
