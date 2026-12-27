"""Gaia predictions, independent of the photometry. One shared draw across all visits."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import json
from functools import lru_cache
import numpy as np
import pyarrow.parquet as pq
from .archive import CACHE, CONTROLS, RESULTS, rows, save, write
from .catalog import CAT
from .pulse import clean
from scripts.search.selection6 import orbits as oo
from scripts.search.selection3_orbits import (
    RSUN_AU, TCB_RATE, conjunction, covariance, gaussian_primary, mass_root, number)

DRAWS = 4096
BASE = CACHE/"orbits"


@lru_cache(None)
def table(group):
    if group=="oo":
        return np.load(CAT/"openorbit.npy",mmap_mode="r")
    return pq.ParquetFile(CAT/(group+".parquet")).read()


def record(q):
    group,i = q["table"],int(q["row"])
    t = table(group)
    r = t[i] if group=="oo" else t.slice(i,1).to_pylist()[0]
    assert int(r["source_id"])==int(q["source_id"])
    return r


def nss(r,star):
    """Match the NSS fit order and fixed-parameter bits. SB1 predictions condition on i=90 deg."""
    kind = r["solution_type"]
    spec = kind=="SB1"
    ast = kind=="Orbital"
    names = ["period","eccentricity","arg_periastron","t_periastron"]
    names += ["parallax","semi_major_axis"] if ast else ["semi_amplitude_primary"]
    if not spec:
        names.append("inclination")
    vector = r["correlations"]
    if vector is None:
        raise ValueError("missing_correlations")
    string = ",".join("nan" if x is None else str(x) for x in vector)
    mu,L,info = covariance(dict(r,correlations=string),"",names)
    rng = np.random.default_rng([int(r["source_id"]),20261227])
    x = (mu+rng.standard_normal((DRAWS,len(names)))@L.T).T
    p,e,omega,tp = x[:4]
    inc = np.full(DRAWS,90.) if spec else x[-1]
    m = gaussian_primary(star,"mass_flame",rng,DRAWS)
    radius = gaussian_primary(star,"radius_flame",rng,DRAWS)
    physical = (p>0)&(e>=0)&(e<1)&(m>0)&(radius>0)&(inc>0)&(inc<180)
    if ast:
        parallax = x[4]-number(star,"tentative_parallax_bias",0.)
        physical &= (parallax>0)&(x[5]>0)
        with np.errstate(divide="ignore"):
            f = (x[5]/parallax)**3/(p/365.25)**2
    else:
        physical &= x[4]>0
        f = 1.036149e-7*x[4]**3*p*np.maximum(0.,1-e*e)**1.5/np.sin(np.deg2rad(inc))**3
    if physical.sum()<32:
        raise ValueError("too_few_draws")
    p,e,omega,tp,inc,m,radius,f = [a[physical] for a in (p,e,omega,tp,inc,m,radius,f)]
    m2 = mass_root(f,m)
    axis = ((m+m2)*(p/365.25)**2)**(1/3)
    q = np.cbrt(m/m2)
    detached = radius*RSUN_AU<.9*axis*(1-e)*.49*q*q/(.6*q*q+np.log1p(q))
    ratio = np.clip(m2/1.44,1.e-4,.99999)
    occult = (.0112/radius)**2*(ratio**(-2/3)-ratio**(2/3))
    ref = 2451545.+(float(star["ref_epoch"])-2000.)*365.25
    assert ref==oo.REF
    both = []
    for b in range(2 if ast else 1):
        t,impact,d,central,_,los = conjunction(p,e,inc,omega,tp,axis,radius,ref,b)
        point = .0036505*m2*los/radius**2
        wd = point-occult
        chord = detached & (impact<1.)
        white = chord & (m2>=.3) & (m2<=1.4) & (wd>0)
        heavy = chord & (m2>=1.2) & (m2<=100.) & (point>0)
        both.append(dict(period=p*TCB_RATE,t0=t,impact=impact,duration=d,duration_central=central,
                         detached=detached,m2=m2,amplitude_point=point,amplitude_wd=wd,
                         branch=np.full(len(t),b,np.int8),usable=white|heavy,
                         usable_wd=white,usable_nsbh=heavy,amplitude=np.where(heavy,point,wd)))
    return {k:np.concatenate([v[k] for v in both]) for k in both[0]}, info


def path(key):
    return BASE/key[:3]/(key+".npz")


def dump(key,d):
    """Retain full-precision clocks locally. Compact diagnostics are sufficient for the other axes."""
    dest = path(key)
    dest.parent.mkdir(parents=True,exist_ok=True)
    tmp = dest.with_suffix(".tmp.npz")
    exact = {"period","t0"}
    # A grazing chord must stay on the same side of b = 1 after storage.
    b = d["impact"]
    if np.any((b<1.) & (b.astype("f4")==1.)):
        exact.add("impact")
    np.savez(tmp,**{k:x if k in exact or x.dtype.kind!="f" else x.astype("f4")
                    for k,x in d.items() if k!="amplitude"})
    tmp.replace(dest)


def prediction(q,star):
    key = "-".join([q["number"],q["table"],q["row"]])
    summary = path(key).with_suffix(".json")
    if summary.exists():
        result = json.loads(summary.read_text())
        assert result["source_id"]==q["source_id"]
        if result["status"]!="ok" or path(key).exists():
            return result
    r = record(q)
    use = q["table"]=="oo"
    p,dp,inc,di = (("period_days","sigma_period_days","inclination_deg","sigma_inclination_deg")
                    if use else ("period","period_error","inclination","inclination_error"))
    star = star.copy()
    missing = []
    for name in ("mass_flame","radius_flame"):
        if not number(star,name)>0.:
            star[name] = 1.
            star[name+"_lower"],star[name+"_upper"] = .5,1.5
            missing.append(name.split("_")[0])
    h = dict(number=q["number"],source_id=q["source_id"],mission=star["mission"],
             solution=key,kind=q["kind"],table=q["table"],period=number(r,p)*TCB_RATE,
             period_error=number(r,dp)*TCB_RATE,inc=number(r,inc),inc_error=number(r,di),
             ecc=number(r,"eccentricity"),edge_assumed=q["kind"]=="SB1",
             oo_flags=int(r["flag_bits"]) if use else "",fallback=" ".join(missing),
             bias_missing=not star["tentative_parallax_bias"] if not use else r["bias_missing"]==84)
    try:
        if use:
            d = oo.sample(r,star,DRAWS)
        else:
            d,info = nss(r,star)
            h.update(fixed=" ".join(info["fixed_parameters"]),
                     eigen_min=info["minimum_correlation_eigenvalue"],
                     clip=info["roundoff_eigenvalue_clipped"])
        if not all(np.isfinite(v).all() for v in d.values()):
            raise ValueError("nonfinite_draws")
        d["t0"]+=2167.
        geom = (d["impact"]<1)&d["detached"]
        ok = d["usable"]
        h.update(status="ok",nodes=int(d["branch"].max())+1,
                 draws=int((d["branch"]==0).sum()),geometry=geom.mean(),useful=ok.mean(),
                 wd=d["usable_wd"].mean(),heavy=d["usable_nsbh"].mean(),m2=np.median(d["m2"]),
                 central_d=np.median(d["duration_central"]),
                 chord_d=np.median(d["duration"][geom]) if geom.any() else None,
                 pulse_ppm=1.e6*np.median(d["amplitude"][ok]) if ok.any() else None)
        dump(key,d)
    except (ValueError,np.linalg.LinAlgError) as exc:
        h.update(status=str(exc))
    h = clean(h)
    save(summary,h)
    return h


def task(pair):
    return prediction(*pair)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,default=6)
    parser.add_argument("--limit",type=int)
    args = parser.parse_args()
    stars = {r["number"]:r for r in rows(CAT/"matches.csv")}
    q = [r for r in rows(CAT/"solutions.csv") if r["modeled"]=="1"]
    q.sort(key=lambda v:(int(v["number"]) not in CONTROLS+(7190639,7373255),int(v["number"])))
    jobs = [(r,stars[r["number"]]) for r in q[:args.limit]]
    data = []
    with ProcessPoolExecutor(args.workers) as pool:
        for h in pool.map(task,jobs,chunksize=12):
            if int(h["number"]) in CONTROLS:
                print(h,flush=True)
            data.append(h)
            if len(data)%1000==0:
                print(len(data),len(jobs),Counter(v["status"] for v in data).most_common(5),flush=True)
    print(Counter((v["kind"],v["status"]) for v in data).most_common(20))
    if args.limit is None:
        write(RESULTS/"orbits.csv",data)


if __name__=="__main__":
    main()
