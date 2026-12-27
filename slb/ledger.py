"""Reconcile targets and retain input provenance without archiving any source measurements."""
from collections import Counter,defaultdict
import json
import sys
from .archive import PILOT,DATA,TESS,RESULTS,rows,write,digest,save
from .catalog import CAT,OO
from .inventory import prior,contents
from .survey import products,verify
from .screen import gzip_writer


def associations():
    entries = list(rows(CAT/"neighbors.csv"))
    previous = prior()
    short = [q for q in entries if float(q["separation_arcsec"])<=2.]
    selected = list(rows(RESULTS/"targets.csv"))
    assert len(set(q["source_id"] for q in selected))==len(selected)
    state = {(q["number"],q["source_id"]):q["match"] for q in selected}
    rejected = []
    for q in short:
        pair = q["number"],q["source_id"]
        if q["match"]=="matched":
            assert pair in state
            continue
        rejected.append(dict(q,prior_sections=previous.get(pair)))
    write(RESULTS/"excluded.csv",rejected)
    unmatched = {k for k,v in previous.items() if v and k not in state}
    assert unmatched=={(q["number"],q["source_id"]) for q in rejected if q["prior_sections"]}
    data = {}
    for m in ("Kepler","K2"):
        s = [q for q in selected if q["mission"]==m]
        part = json.loads((CAT/(m+".json")).read_text())
        part.update(near_pairs=Counter(q["match"] for q in short if q["mission"]==m),
            matched_by_catalog=Counter(q["catalog"] for q in s),
            unique_by_catalog=Counter(q["catalog"] for q in s if q["match"]=="unique"),
            pm_source=Counter(q["pm_source"] for q in s),prior_searched=sum(int(q["prior_sections"] or 0)>0 for q in s))
        data[m] = part
    solutions = list(rows(CAT/"solutions.csv"))
    data["modeled"] = Counter(r["kind"] for r in solutions if int(r["modeled"]))
    data["unmodeled_on_matches"] = Counter(r["kind"] for r in solutions if not int(r["modeled"]))
    data["previous"] = dict(listed=len(previous),used=sum(bool(v) for v in previous.values()),
                      excluded=[dict(number=n,source_id=sid) for n,sid in sorted(unmatched)])
    save(RESULTS/"association.json",data)
    print(len(selected),"matches,",len(rejected),"other pairs within two arcsec")


def inputs():
    # Product hashes and queries only. Use archive-relative paths for retrieval.
    manifests = ["kepler/catalogs/*csv.gz","k2/catalogs/*csv.gz","kepler/lightcurves/*.txt",
                 "kepler/lightcurves/checksums.md5","k2/lightcurves/*.sha256","external/*.csv",
                 "gaia/Non-single_stars/*/_MD5SUM.txt","gaia/GaiaSource/_data_file_sizes.txt",
                 "kepler/fpc/*.csv","kepler/fpc/prf/*.fits","kepler/ffi/*.fits.*","targets/*/EPOCH_*",
                 "targets/*/neighbors.csv","targets/*/tic.json","targets/*/tess.json","targets/*/s*.zip",
                 "targets/*/source.csv","external/spectra/*.tsv","external/spectra/dr12_*.csv",
                 "external/spectra/dr12_lrs_*.fits",
                 "jpl/*/comets.json","jpl/*/asteroids.json","jpl/*/q3.txt","jpl/*/location.txt","jpl/*/mars?.txt"]
    checks = {str(f.relative_to(DATA)):digest(f) for pattern in manifests for f in sorted(DATA.glob(pattern))}
    checks.update({r["path"]:r["sha256"] for r in rows(CAT/"tiles.csv")})
    for f in (OO/"OpenOrbit_v2.4.fits",OO/"covariance_precision.csv",
              TESS/"catalogs/selection6/kepler_stars.csv.gz"):
        checks["GaiaTessSLB/"+str(f.relative_to(TESS))] = digest(f)
    batches = {}
    for name in ("pre_sb1","spec_astrometry","stars","missing_astrometry"):
        batches[name] = []
        f = CAT/(name+".csv")
        if f.is_file():
            for r in rows(f):
                info = json.loads((DATA/"tap"/r["file"]).with_suffix(".json").read_text())
                assert info["sha256"]==r["sha256"]
                batches[name].append(dict(file=r["file"],**info))
    fields = [json.loads((DATA/q["file"]).with_suffix(".json").read_text())
              for q in rows(CAT/"field_files.csv")]
    save(RESULTS/"sources.json",dict(sha256=checks,tap=batches,gaia_source_ranges=fields))
    rows_used = []
    for n,name,md in products(set(PILOT)|{8557406,8622875}):
        assert verify(DATA/name,md)
        rows_used.append(dict(number=n,package=name,files=len(md),sha256=digest(DATA/name)))
    write(RESULTS/"comparison_files.csv",rows_used)
    print(len(checks),"input checksums,",len(fields),"Gaia source partitions,",len(rows_used),"pilot packages")


def software():
    from importlib.metadata import version
    from pathlib import Path
    from . import other_epochs,velocities
    from scripts.search.selection6 import gaia_rvs,rvs_score
    modules = {Path(mod.__file__) for name,mod in tuple(sys.modules.items())
               if name.startswith("scripts.") and getattr(mod,"__file__",None)}
    kernels = {"local_snr","pair_scan","draw_peaks","rank_peaks"}
    modules.update(TESS/"scripts/search/selection6"/(name+".cpp") for name in kernels)
    deps = "numpy scipy astropy astropy-healpix fitsio matplotlib pyarrow requests tess-prf".split()
    save(RESULTS/"software.json",dict(python=sys.version.split()[0],
        packages={name:version(name) for name in deps},
        GaiaTessSLB_sha256={str(p.relative_to(TESS)):digest(p) for p in sorted(modules)}))


def coverage():
    data = list(rows(RESULTS/"coverage.csv"))
    grouped = defaultdict(Counter)
    fields = "checked usable searched raw_samples finite unflagged retained grid valid rises dips rises_supported dips_supported".split()
    keys = "number section channel product sha256 first last status samples finite clean retained".split()
    f,table = gzip_writer(RESULTS/"products.csv.gz",keys)
    for r in data:
        assert r["status"]!="incomplete" and r["checked"]==r["listed"]
        files,_ = contents(int(r["number"]))
        assert len(files)==int(r["checked"])
        for h,_ in files.values():
            table.writerow(h)
        c = grouped[r["mission"],r["match"],r["role"],r["catalog"]]
        c.update(targets=1,with_rise=int(int(r["rises"])>0),with_dip=int(int(r["dips"])>0))
        c["stars_"+r["status"]]+=1
        c.update({k:int(r[k]) for k in fields})
    f.close()
    summary = []
    for (m,state,role,cat),counts in sorted(grouped.items()):
        record = dict(mission=m,match=state,role=role,catalog=cat)
        for a in ("targets","stars_searched","stars_not_listed","stars_unusable","stars_no_windows","with_rise","with_dip",*fields):
            record[a] = counts[a]
        summary.append(record)
    write(RESULTS/"census.csv",summary)
    for m in ("Kepler","K2"):
        print(m,sum((u for k,u in grouped.items() if k[0]==m),Counter()))


if __name__=="__main__":
    for task in sys.argv[1:] or ["associations","inputs","coverage","software"]:
        {"associations":associations,"inputs":inputs,"coverage":coverage,"software":software}[task]()
