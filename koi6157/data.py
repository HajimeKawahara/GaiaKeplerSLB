"""Read the retrievable data products for KIC 7190639."""
import io
import tarfile
from functools import lru_cache
from urllib.parse import urlencode

import numpy as np
from astropy.io import fits
from slb.archive import DATA, RESULTS, CACHE, MAST, get, digest, rows, write
from slb.pixels import CAD

KIC = 7190639
RAW, OUT, WORK = [p/"koi6157" for p in (DATA, RESULTS, CACHE)]
JOINT = RESULTS/"joint"
NEA = "https://exoplanetarchive.ipac.caltech.edu"
LC = "kepler/lightcurves/0071/007190639/kplr007190639_lc_Q111111111111111111.tar"
# Epoch (BKJD), period (d), total duration (h).
KOI = (170.33189, 98.1020983, 1.225)
SECOND = (170.3340, 98.10201, 1.952)
FIRST = (188.1279, 611.56123, 13.4241)
C = KOI[0] + KOI[1]*np.arange(15)
D = KOI[2]/24
S = np.load(JOINT/"7190639.npz")
FRONT = np.median(S["q"][:, 1, None] + S["q"][:, 0, None]*np.arange(3), axis=0)


def urls():
    ref = "0266fad7a1ce50be01ff8e08d805c098b53fcd82"
    for suffix in ("input.tar.gz", "output.txt"):
        name = "kplr_dr25_sup_robovetter_"+suffix
        yield f"https://raw.githubusercontent.com/nasa/kepler-robovetter/{ref}/{name}", RAW/name
    for name in ("cumulative", "q1_q16_koi", "q1_q17_dr25_sup_koi",
                 "q1_q17_dr24_tce", "q1_q17_dr25_tce"):
        query = urlencode(dict(query=f"select * from {name} where kepid={KIC}", format="csv"))
        yield NEA+"/TAP/sync?"+query, RAW/(name+".csv")
    query = urlencode(dict(query=f"select * from keplertimeseries where star_id={KIC}", format="csv"))
    yield NEA+"/TAP/sync?"+query, RAW/"keplertimeseries.csv"
    for i in (1, 2):
        name = f"kplr007190639_q1_q16_tce_0{i}_dvt_lc.tbl"
        yield NEA+"/data/ETSS/KeplerDV/000/865/72/"+name, RAW/name
    for key in ("001-20130826182306_dvs", "002-20130826182306_dvs", "20130815195353_dvr"):
        name = f"kplr007190639-{key}.pdf"
        yield NEA+"/data/KeplerData/007/007190/007190639/dv/"+name, RAW/name
    yield MAST+LC, DATA/LC


def vetting():
    with tarfile.open(RAW/"kplr_dr25_sup_robovetter_input.tar.gz") as f:
        lines = f.extractfile("kplr_dr25_sup_robovetter_input.txt").read().decode().splitlines()
    keys = next(x for x in lines if x.startswith("|")).replace("|", " ").split()
    fields, = [x.split() for x in lines if "007190639-01" in x]
    m = dict(zip(keys, fields, strict=True))
    report = (RAW/"kplr_dr25_sup_robovetter_output.txt").read_text()
    assert "007190639-01 0.300 FP 1 0 0 0 MOD_NONUNIQ_ALT---MOD_POS_ALT" in report
    assert float(m["modshiftval1_alt"]) > -3 and float(m["modshiftval3_alt"]) > 1
    return tuple(float(m[k]) for k in ("epoch", "period", "duration"))


@lru_cache(None)
def curves():
    out = {}
    with tarfile.open(DATA/LC) as tar:
        for member in tar:
            with fits.open(io.BytesIO(tar.extractfile(member).read())) as hd:
                header, data = hd[0].header, hd[1].data
                assert header["KEPLERID"] == KIC and hd[1].header["BJDREFI"] == 2454833
                t = data["TIME"]
                use = np.isfinite(t)
                q = header["QUARTER"]
                out[q] = {k: data[k][use].astype(float) for k in
                          ("TIME", "CADENCENO", "TIMECORR", "SAP_QUALITY", "PDCSAP_FLUX",
                           "SAP_FLUX", "SAP_BKG", "MOM_CENTR1", "MOM_CENTR2", "POS_CORR1", "POS_CORR2")}
    assert sorted(out) == list(range(18))
    return out


@lru_cache(None)
def dv(i):
    # The header describes a fixed-length IPAC table. Blank times here are 'null'.
    a = np.genfromtxt(RAW/f"kplr007190639_q1_q16_tce_0{i}_dvt_lc.tbl", skip_header=35,
                      missing_values="null")
    assert a.shape == (69810, 7)
    return a[np.isfinite(a[:, 0])]


def series(q, band="PDCSAP_FLUX", allow=0):
    d = curves()[q]
    if band.startswith("DV"):
        a = dv(int(band[-1]))
        use = (a[:, 1] >= d["CADENCENO"][0]) & (a[:, 1] <= d["CADENCENO"][-1])
        use &= np.isfinite(a[:, 2])
        return a[use, 0], 1e6*a[use, 2]
    use = ((d["SAP_QUALITY"].astype(int) & ~allow) == 0) & np.isfinite(d[band])
    y = d[band][use]
    return d["TIME"][use], (y/np.median(y)-1)*1e6


def box(x, width=D):
    return np.clip((width/2-abs(x))/CAD+.5, 0., 1.)


if __name__ == "__main__":
    WORK.mkdir(parents=True, exist_ok=True)
    write(OUT/"inputs.csv", [dict(url=u, sha256=digest(get(u, p))) for u, p in urls()])
    koi, = rows(RAW/"cumulative.csv")
    assert tuple(float(koi[k]) for k in ("koi_time0bk", "koi_period", "koi_duration")) == KOI
    for source in ("cumulative", "q1_q16_koi", "q1_q17_dr25_sup_koi"):
        r, = rows(RAW/(source+".csv"))
        assert r["koi_disposition"] == "FALSE POSITIVE"
        assert [int(r["koi_fpflag_"+k]) for k in ("nt","ss","co","ec")] == [1,0,0,0]
    for source in ("q1_q17_dr24_tce", "q1_q17_dr25_tce"):
        assert not list(rows(RAW/(source+".csv")))
    assert {r["targettype"].strip() for r in rows(RAW/"keplertimeseries.csv")} == {"long cadence"}
    for i in (1, 2):
        print("DV", i, len(dv(i)))
    print(len(curves()), "quarters", FRONT, "supplementary", vetting())
