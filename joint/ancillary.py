"""Independent checks on color, crowding, and spectroscopic provenance."""
from urllib.parse import urlencode
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from .inputs import STARS,IDS,RAW,OUT,TAP,contents,get,write,digest
from .centroid import field
from slb.pixels import read
from slb.scene import detector,scene


def catalog(n):
    r=STARS[n]
    loc=f"{r['ra']} {float(r['dec']):+.10f}"
    args={"-c":loc,"-c.rs":"14","-out.max":"100","-out.add":"_r,_RAJ2000,_DEJ2000",
          "-sort":"_r","-oc.form":"dec","-source":"J/ApJ/813/100,II/335/galex_ais,II/246/out,II/328/allwise"}
    f=get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"+urlencode(args),RAW/str(n)/"ancillary.tsv")
    print(n,f.name,f.stat().st_size,flush=True)
    for table in ("all_source_rvs","ap_xp"):
        query="SELECT * FROM gaiadr4."+table+" WHERE source_id="+r["source_id"]
        f=get(TAP+"?"+urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query)),
              RAW/str(n)/(table+".csv"))
        print(n,table,f.stat().st_size,flush=True)


def crowd(item):
    s,(info,_)=item
    stamp=read(info)
    t=stamp.time
    c=t[np.argmin(abs(t-np.median(t)))]
    profile,wcs,path=detector(info,stamp,"linear")
    xy,flux,_=field(4751561,wcs,c)
    q,*_=scene(stamp,c,1.,profile,xy,flux)
    return dict(quarter=s,crowding=info['crowding'],ratio=q["target_fraction"]/info["crowding"],
                tpf=stamp.file,tpf_sha256=stamp.sha256,prf=path.name,prf_sha256=digest(path),**q)


if __name__=="__main__":
    get("https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=GALEX/GALEX.NUV",RAW/"NUV.xml")
    with ThreadPoolExecutor(3) as pool:
        tasks=[pool.submit(catalog,n) for n in IDS]
        # A single worker avoids races when two quarters need the same PRF.
        values=[crowd(x) for x in contents(4751561)[0].items()]
        write(OUT/"dilution.csv",values)
        for task in tasks:task.result()
