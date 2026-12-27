"""Verify derived products and identify input files without storing their payloads."""
import importlib.metadata as md
import sys
import numpy as np
from .inputs import OUT,WORK,RAW,TESS,IDS,STARS,ROOT,rows,epochs,digest,save,ground,ec
from .measurements import TRACKS
from .model import Model
from slb5_epochs.atmosphere import RAW as ATM


def sources():
    paths=set()
    for n in IDS:
        paths.update((RAW/str(n)).glob("*"))
        sid=STARS[n]["source_id"]
        for kind in ("EPOCH_SPECTRUM_RVS","EPOCH_PARAMETERS_RVS_SINGLE","EPOCH_PHOTOMETRY","EPOCH_ASTROMETRY"):
            paths.add(epochs(sid,kind))
        if ground(n):paths.add(ec.spectrum(ground(n)[0]['obsid'])[0])
    for kind in ("EPOCH_SPECTRUM_RVS","EPOCH_PARAMETERS_RVS_SINGLE"):
        paths.add(epochs("2133138010555585024",kind))
    paths.update([RAW/"Kepler.xml",RAW/"NUV.xml",ec.DATA/"dr12_combined.csv",ATM/"grid_ir.tar",
                  TRACKS/"gaia_g_response.xml",TESS/"data/raw/tesscut/tic158795331_s0081.zip"])
    paths.update((TESS/"data/raw/lightcurves").glob("*s0014*158795331*fits"))
    paths.update(TRACKS.glob("seq_*_thick.txt"))
    paths.update((TESS/"data/raw/slc6_wd_extension").glob("seq_*_thick.txt"))
    tref=next(r for r in rows(OUT/"tess.csv") if r["curve"]=="projected_prf")
    refs=[p for p in (RAW/"prf").rglob("*.fits") if digest(p) in tref["prfs"].split()]
    assert len(refs)==4
    paths.update(refs)
    names=["scripts/pixels/inspect_prf_centroids.py","scripts/pixels/inspect_382044802_pixels.py",
           "scripts/search/selection6/gaia_rvs.py","scripts/search/selection6/rvs_score.py",
           "scripts/search/selection6/lead_binary.py","scripts/search/selection6/epoch_prediction.py",
           "scripts/search/selection6/external_catalogs.py","joint_slb/jax_model.py",
           "joint_slb/model.py","joint_slb/wd.py","slb5_epochs/model.py","slb5_epochs/atmosphere.py",
           "slb5_epochs/data.py","slc6/model.py"]
    def label(p):
        return str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else "GaiaTessSLB/"+str(p.relative_to(TESS))
    return dict(survey_release=digest(ROOT/"mceg/release.json"),python=sys.version.split()[0],
        dependencies={k:md.version(k) for k in ("numpy","astropy","scipy","matplotlib","pybind11","emcee","jax","jaxlib","jaxoplanet")},
        sibling_sha256={p:digest(TESS/p) for p in names},
        raw_sha256={label(p):digest(p) for p in sorted(paths) if p.is_file()})


def check():
    def read(name):return list(rows(OUT/(name+".csv")))
    assert len(read("pixels"))==10 and len(read("injections"))==670
    assert all(r["success"]=="True" and r["strict"]=="False" for r in read("pixels"))
    for table,size in (("aligned",15),("fitted_masks",10)):
        shifted=read(table)
        assert len(shifted)==size and all(int(r["trials"])==1023 for r in shifted)
        assert all(0.<float(r["tail"])<=1. for r in shifted)
    assert len(read("crowding"))==12
    for name in ("windows","rv_forecast"):
        start=read(name)
        quiet=read(name+"_quiet")
        keys=lambda rows:[(r["number"],r["kind"],r.get("cycle",r.get("tdb"))) for r in rows]
        assert keys(start)==keys(quiet)
        assert all(float(r["p16"])<=float(r["p50"])<=float(r["p84"]) for r in start+quiet)
    assert len(read("al_period"))==6
    for r in read("al_period"):
        assert np.all(np.diff([float(r[k]) for k in ("lo95","lo1","period","hi1","hi95")])>0.)
        match=[v for v in read("al") if v["number"]==r["number"] and v["floor"]==r["floor"]
               and v["fit"]=="free" and v["omitted"]=="-1"]
        assert len(match)==1 and abs(float(match[0]["period"])-float(r["period"]))<.001
    for suffix in ("","_quiet","_sap","_flags","_short"):
        assert len(read("noise"+suffix))==40
        assert all(r["success"]=="True" for r in read("noise"+suffix))
    assert all(r["success"]=="True" for r in read("al"))
    assert len(read("primary"))==5
    assert len(read("coverage"))==12
    for key,limit in (("phot_ppm",5.),("orbit_mas",1.e-6),("delta_log_phot",.03),
                      ("rv_kms",1.e-7),("al_abs",.01),("ou_abs",.01)):
        assert max(float(r[key]) for r in read("numerics"))<limit
    assert max(float(r["log_error"]) for r in read("rear_numerics"))<.02
    for n in IDS:
        model=Model(n)
        with np.load(OUT/f"{n}.npz") as f:
            q=f["q"];z=f["z"]
            assert q.shape==(8192,25) and z.shape==(8192,18) and np.isfinite(q).all()
            assert (np.abs(f["sign"])==1).all() and np.isfinite(z).all()
            np.testing.assert_allclose(model.calc(q[::53]),z[::53],rtol=1.e-10,atol=1.e-7)
        with np.load(WORK/f"{n}_precision.npz") as f:
            assert not np.intersect1d(f["table"][:,0],model.phot[:,0]).size
        rows1=[r for r in read("ensembles") if r['number']==str(n) and r["ensemble"]!="combined"]
        assert len(rows1)==4 and np.isclose(sum(float(r["posterior_fraction"]) for r in rows1),1.)
        xyz=[r for r in read("posterior") if int(r["number"])==n]
        for r in xyz:
            a=np.array([float(r[k]) for k in ("p025","p05","p16","p50","p84","p95","p975")])
            assert np.isfinite(a).all() and np.all(np.diff(a)>=0)
        print(n,len(xyz),"parameters",len(q),"joint samples")
    checks=read("two_image")
    assert all(sum(int(r["number"])==n for r in checks)==2048 for n in IDS)
    assert all(np.isfinite(float(r["log_ratio"])) for r in checks)
    assert (OUT/"joint.pdf").read_bytes().startswith(b"%PDF")
    save(OUT/"provenance.json",sources())


if __name__=="__main__":check()
