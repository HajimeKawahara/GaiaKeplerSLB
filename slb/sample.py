"""Crossmatch by propagated position. Keep orbit alternatives outside the source key."""
from collections import Counter, defaultdict
import json
import sys
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
import pyarrow.parquet as pq
import pyarrow as pa
from .archive import CACHE, DATA, PILOT, RESULTS, digest, rows, save, write
from .catalog import CAT, MAIN, OO, nss_files, propagate, tap, targets, unit

FIELDS = ["source_id","ra","dec","pmra","pmdec","phot_g_mean_mag"]
RAD = np.pi / 648000.


def stellar(paths):
    return {int(r["source_id"]):r for p in paths for r in rows(p)}


def fill_positions(data, name, orbital=None):
    """Repair missing positions using measured values at a known epoch."""
    missing = []
    for sid, row in data.items():
        row["astrometry"] = "gaia_source"
        if not row["ra"] or not row["pmra"] or not row["pmdec"]:
            if orbital and sid in orbital:
                pmra, pmdec, label = orbital[sid]
                row.update(pmra=pmra, pmdec=pmdec, astrometry=label)
            if not row["ra"] or not row["pmra"] or not row["pmdec"]:
                missing.append(sid)
    if missing:
        lookup = stellar(tap(missing,"fallback",name))
        for sid, r in lookup.items():
            row = data[sid]
            for k in ("ra","dec","ref_epoch","phot_g_mean_mag","parallax","parallax_error"):
                if not row[k] and r[k]:
                    row[k] = r[k]
                    if k=="ra":
                        row["astrometry"]="all_source"
            if not row["pmra"] or not row["pmdec"]:
                if r["jerk_ra"] and r["jerk_dec"]:
                    row.update(pmra=r["jerk_ra"],pmdec=r["jerk_dec"],astrometry="JerkColour")
                elif r["pmra"] and r["pmdec"]:
                    row.update(pmra=r["pmra"],pmdec=r["pmdec"],astrometry="all_source")
    assert all(r["ref_epoch"]=="2017.5" for r in data.values() if r["ra"])


def preliminary(stars, tree):
    """Get all possible astrometric matches before applying the magnitude test."""
    primary = np.zeros(len(stars), bool)
    with fits.open(OO/"OpenOrbit_v2.4.fits",memmap=True) as hdus:
        d = hdus[1].data.view(np.recarray)
        assert len(d)==4141690 and np.all(np.diff(d["source_id"])>0)
        mm = []
        for sl in np.array_split(d,16):
            pm = [np.where(np.isfinite(sl["gaia_pm"+k]), sl["gaia_pm"+k],
                           sl["theta_pm"+k+"_masyr"]) for k in ("ra","dec")]
            v = propagate(sl["ra"], sl["dec"], *pm)
            dist, idx = tree.query(v,distance_upper_bound=15*RAD,workers=3)
            close = np.isfinite(dist)
            mm.append(sl[close].copy())
            primary[idx[dist<=2*RAD]] = True
        oo = np.concatenate(mm)
        np.save(CAT/"openorbit.npy", oo)
        print("OpenOrbit",len(oo),flush=True)
    files = nss_files(stars)
    write(CAT/"tiles.csv", [dict(path=p.relative_to(DATA),sha256=digest(p)) for p in files])
    candidates = set(oo["source_id"])
    spec = []
    for path in files:
        d = pq.ParquetFile(path).read(columns=FIELDS[:5]+["solution_type"])
        sid, ra, dec, u, v, typ = [c.to_numpy() for c in d.columns]
        has = np.isfinite(ra+dec)
        spec.extend(sid[~has & np.isin(typ, ["SB1","SB1ScanAngleK1","SB1ScanAngleK12"])])
        xy = propagate(ra[has], dec[has], np.nan_to_num(u[has]), np.nan_to_num(v[has]))
        dst, idx = tree.query(xy,distance_upper_bound=20*RAD)
        candidates.update(sid[has][np.isfinite(dst)])
        primary[idx[(dst<=2*RAD) & np.isin(typ[has], MAIN)]] = True
    np.save(CAT/"spec.npy", np.unique(spec))
    np.save(CAT/"near.npy", np.array(sorted(candidates)))
    selected = stars[primary & np.isfinite(stars.kp) & (stars.observed!=0)]
    write(CAT/"prefetch.csv", [dict(number=n) for n in selected.number])
    print("Astrometric preselection",len(candidates),len(selected),
          "Kepler",sum(selected.number<200000000),"SB1 lookup",len(set(spec)),flush=True)


def enrich(tree):
    ids = np.load(CAT/"near.npy")
    rv = stellar(tap(np.load(CAT/"spec.npy"), False, "pre_sb1"))
    fill_positions(rv, "spec_astrometry")
    missing = [k for k,r in rv.items() if not r["ra"]]
    print("No DR4 source position for",len(missing),"spectroscopic IDs",flush=True)
    write(CAT/"rv_missing.csv", [dict(source_id=k) for k in missing], ["source_id"])
    arr = [r for r in rv.values() if r['ra'] and r['dec']]
    xy = propagate(*[np.array([float(r[k] or 0) for r in arr]) for k in FIELDS[1:5]])
    dst, _ = tree.query(xy,distance_upper_bound=15*RAD)
    add = np.array([int(r["source_id"]) for r,d in zip(arr,dst) if np.isfinite(d)],np.int64)
    sources = np.union1d(ids,add)
    print("Enrichment",len(sources),flush=True)
    tap(sources,True,"stars")


def nss(ids):
    groups = defaultdict(list)
    for rec in rows(CAT/"tiles.csv"):
        f = DATA / rec["path"]
        tab = pq.ParquetFile(f)
        take = np.isin(tab.read(columns=["source_id"])["source_id"].to_numpy(), ids)
        if take.any():
            group = "supp" if "Supp" in f.name else "main"
            data = tab.read().filter(pa.array(take))
            groups[group].append(data)
    assoc = defaultdict(list)
    for group, tables in groups.items():
        t = pa.concat_tables(tables)
        pq.write_table(t, CAT/(group+".parquet"))
        for j,(sid,typ) in enumerate(zip(t["source_id"].to_pylist(), t["solution_type"].to_pylist())):
            assoc[sid].append((typ,group,j))
    return assoc


def join(stars, tree):
    data = stellar([DATA/"tap"/r["file"] for r in rows(CAT/"stars.csv")])
    orbits = nss(np.array(list(data)))
    oo = np.load(CAT/"openorbit.npy",mmap_mode="r")
    index = {int(n):j for j,n in enumerate(oo["source_id"])}
    fallback = {}
    for group in ("main","supp"):
        tab = pq.ParquetFile(CAT/(group+".parquet")).read(columns=["source_id","pmra","pmdec"])
        for sid,a,b in zip(*[col.to_pylist() for col in tab.columns]):
            if a is not None and b is not None and np.isfinite(a+b):
                fallback.setdefault(sid,(a,b,group))
    for sid,j in index.items():
        a,b = oo[j]["theta_pmra_masyr"],oo[j]["theta_pmdec_masyr"]
        if np.isfinite(a+b):
            fallback.setdefault(sid,(float(a),float(b),"OpenOrbit"))
    fill_positions(data,"missing_astrometry",fallback)
    valid = [r for r in data.values() if r["ra"] and r["dec"]]
    ids = np.array([int(r["source_id"]) for r in valid])
    xy = propagate(*[np.array([float(r[k] or 0) for r in valid]) for k in FIELDS[1:5]])
    pairs = tree.sparse_distance_matrix(cKDTree(xy),12*RAD,output_type="ndarray")
    i,j,dist = pairs["i"],pairs["j"],pairs["v"]/RAD
    supported = np.array([sid in index or any(typ in MAIN for typ,_,_ in orbits[sid]) for sid in ids])
    close = (dist<=2) & supported[j]
    fwd = Counter(i[close])
    rev = Counter((y, stars.number[x]<200000000) for x,y in zip(i[close],j[close]))
    matches, neighbors, solutions = [], [], []
    for a,b,d in sorted(zip(i,j,dist),key=lambda p:(p[0],p[2])):
        n = int(stars.number[a])
        sid = int(ids[b])
        g = valid[b]
        kp = stars.kp[a]
        delta = kp-float(g["phot_g_mean_mag"] or "nan")
        sol = orbits[sid]
        has = any(z in MAIN for z,_,_ in sol)
        kind = "both" if sid in index and has else "OpenOrbit" if sid in index else "NSS"
        mission = "Kepler" if n<200000000 else "K2"
        if not supported[b]:
            state = "other_nss"
            kind = ""
        elif d>2:
            state = "wide"
        elif fwd[a]!=1 or rev[b,n<200000000]!=1:
            state = "ambiguous"
        elif not (g["pmra"] and g["pmdec"]) or stars.changed[a]:
            state = "position_review"
        elif not np.isfinite(delta):
            state = "missing_magnitude"
        elif abs(delta)>2:
            state = "magnitude_mismatch"
        else:
            state = "matched"
        row = dict(number=n, mission=mission, source_id=sid, catalog=kind, match=state,
                   separation_arcsec=d, kp_minus_g=delta, kp=kp,
                   primary=int(n not in PILOT), listed=int(stars.observed[a]).bit_count(),
                   nss_types=" ".join(z for z,_,_ in sol),
                   oo_flags=int(oo[index[sid]]["flag_bits"]) if sid in index else "")
        neighbors.append(row)
        if state!="matched":
            continue
        matches.append(dict(row, **{k:v for k,v in g.items() if k!="source_id"}))
        for typ,group,q in sol + ([("OpenOrbit","oo",index[sid])] if sid in index else []):
            solutions.append(dict(number=n,source_id=sid,kind=typ,table=group,row=q,
                                  modeled=int(typ in MAIN or typ=="OpenOrbit")))
    assert len({r["number"] for r in matches})==len(matches)
    write(CAT/"neighbors.csv",neighbors)
    write(CAT/"matches.csv",matches)
    write(CAT/"solutions.csv",solutions)
    prefetched={int(r["number"]) for r in rows(CAT/"prefetch.csv")}
    write(CAT/"extra.csv",[dict(number=r["number"]) for r in matches
                           if r["number"] not in prefetched], ["number"])
    print(Counter((r["mission"],r["catalog"]) for r in matches))
    print(Counter(r["match"] for r in neighbors))
    print([(r["number"],r["catalog"],r["match"]) for r in neighbors if r["number"] in PILOT])


def main():
    x = targets()
    stars = x[np.isfinite(x.ra+x.dec)]
    tree = cKDTree(unit(stars.ra,stars.dec))
    for action in sys.argv[1:]:
        if action=="prepare":
            preliminary(stars,tree)
        elif action=="enrich":
            enrich(tree)
        elif action=="join":
            join(stars,tree)
        else:
            raise ValueError(action)


if __name__=="__main__":
    main()
