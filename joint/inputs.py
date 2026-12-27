"""Read the survey files without modifying its frozen selection."""
import csv
from functools import lru_cache
from urllib.parse import urlencode
import numpy as np
from astropy.io import fits, ascii
from slb.archive import ROOT,DATA,RESULTS,CACHE,TESS,rows,get,digest,save,write
from slb.astrometry import CAT,epochs
from slb.catalog import TAP
from slb.pixels import product
from slb.inventory import contents
from scripts.search.selection6 import external_catalogs as ec

OUT = RESULTS/"joint"
WORK = CACHE/"joint"
RAW = DATA/"joint"
for d in (OUT,WORK,RAW):
    d.mkdir(exist_ok=True,parents=True)

# Anchors from the frozen search, in BJD(TDB) - 2454833.
IDS = (5015667,4751561,7190639)
STARS = {int(x["number"]):x for x in rows(CAT/"matches.csv") if int(x["number"]) in IDS}
PRI = {5015667: [(8,754.183514)],4751561:[(9,879.64766)],
       7190639:[(s,188.938534+611.541565*j) for j,s in enumerate((2,8,15))]}
DUR = dict(zip(IDS,(.673,.648,1.)))
PEAK = dict(zip(IDS,(5213.,6179.,681.)))
ec.DATA=DATA/"external/spectra"


def tap(query,dest):
    req=dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query)
    path=get(TAP+"?"+urlencode(req),dest)
    assert path.read_bytes().startswith(b"source_id,")
    return path


def neighbors(n):
    r=STARS[n]
    query=("SELECT source_id,ra,dec,pmra,pmdec,phot_g_mean_mag FROM gaiadr4.gaia_source "
           f"WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r['ra']},{r['dec']},0.015))")
    f=tap(query,RAW/str(n)/"field.csv")
    assert r["source_id"] in {x["source_id"] for x in rows(f)}
    return f


def atlas(n):
    r=STARS[n]
    pos=r['ra']+','+r['dec']
    base="https://irsa.ipac.caltech.edu/ibe/"
    directory=RAW/str(n)
    f=get(base+"search/twomass/allsky/allsky?"+urlencode(dict(POS=pos)),directory/"atlas.tbl")
    selected=[]
    for q in ascii.read(f,format='ipac'):
        if q['filter']!='j':
            continue
        name=q['fname']
        scan=f"{int(q['scanno']):03d}"
        rel=f"{int(q['ordate']):06d}{q['hemisphere']}/s{scan}/image/{name}"
        path=get(base+"data/twomass/allsky/allsky/"+rel+"?"+urlencode(dict(
            center=pos+"deg",size="150arcsec",gzip="false")),directory/name[:-3])
        with fits.open(path) as h:
            assert h[0].header["FILTER"].strip().lower()=="j"
        selected.append(path)
    assert selected
    return selected


def bandpass():
    return get("https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=Kepler/Kepler.K",RAW/"Kepler.xml")


def ground(n):
    for q in csv.DictReader((ec.DATA/"dr12_combined.csv").open(encoding='utf-8-sig')):
        if q['gaia_source_id']==STARS[n]['source_id']:
            _,h=ec.spectrum(q['obsid'],True)
            assert q["fibermask"]=="0"
            return q,h


def prepare(n):
    sid=STARS[n]["source_id"]
    for kind in ("EPOCH_PARAMETERS_RVS_SINGLE","EPOCH_SPECTRUM_RVS","EPOCH_ASTROMETRY","EPOCH_PHOTOMETRY"):
        print(n,epochs(sid,kind).name,flush=True)
    if ground(n):
        print(n,ground(n)[0]['obsid'],flush=True)
    print(n,neighbors(n),flush=True)
    for s,c in PRI[n]:
        info=contents(n)[0][s][0]
        print(n,s,product(info).name,flush=True)
    print(n,atlas(n),flush=True)


if __name__=="__main__":
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(3) as pool:
        tasks=[pool.submit(prepare,n) for n in IDS]
        print(bandpass())
        for task in tasks:
            task.result()
