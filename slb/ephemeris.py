"""Retrieve published eclipse clocks and test the three comparison apertures at KOI-5551."""
from collections import defaultdict
import csv
import gzip
import json
import re
from urllib.parse import urlencode
import numpy as np
import requests
from .archive import CACHE,DATA,RESULTS,digest,get,kepler_tars,mast,rows,write
from .catalog import CAT,targets
from .examples import raw

ROOT = DATA/"external"
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
EB = "https://keplerebs.villanova.edu/"
QUERIES = {
    "koi":"select kepid,kepoi_name,koi_period,koi_time0bk,koi_duration,koi_depth,koi_disposition,ra,dec from cumulative",
    "k2pc":"select epic_hostname,epic_candname,pl_orbper,pl_tranmid,pl_trandur,pl_trandep,disposition,ra,dec from k2pandc"}


def retrieve():
    ROOT.mkdir(exist_ok=True,parents=True)
    for name,query in QUERIES.items():
        get(TAP+"?"+urlencode(dict(query=query,format="csv")),ROOT/(name+".csv"))
    f = ROOT/"eb.csv"
    if not f.exists():
        with requests.Session() as client:
            page = client.get(EB,timeout=45)
            page.raise_for_status()
            token = re.search("name='csrfmiddlewaretoken' value='([^']+)'",page.text)[1]
            r = client.post(EB,headers={"Referer":EB},
                            data={"csrfmiddlewaretoken":token,"format":"file_csv"},timeout=60)
            r.raise_for_status()
            assert "#KIC,period," in r.text
            f.write_bytes(r.content)
    mast(kepler_tars()[8622875])


def ephemerides():
    for q in rows(ROOT/"koi.csv"):
        if q["koi_period"] and q["koi_time0bk"]:
            yield int(q["kepid"]),q["kepoi_name"],float(q["koi_period"]),float(q["koi_time0bk"])
    with (ROOT/"eb.csv").open() as f:
        for q in csv.DictReader(line for line in f if not line.startswith("##")):
            if q["period"] and q["bjd0"] and float(q["period"])>0:
                yield int(q["#KIC"]),"EB",float(q["period"]),float(q["bjd0"])-54833.
    for q in rows(ROOT/"k2pc.csv"):
        m = re.search(r"(\d{9})",q["epic_hostname"])
        if m and q["pl_orbper"] and q["pl_tranmid"]:
            yield int(m[1]),q["epic_candname"],float(q["pl_orbper"]),float(q["pl_tranmid"])-2454833.


def index():
    items = sorted(set(ephemerides()))
    lookup = {n for n,name,p,c in items}
    xy = {r.number:(r.ra,r.dec) for r in targets() if r.number in lookup}
    channels = defaultdict(dict)
    for mission,filename in (("k2","k2_ktc_epic_science_v.csv.gz"),
                             ("kepler","kepler_ktc_kic_science_v.csv.gz")):
        with gzip.open(DATA/mission/"catalogs"/filename,"rt") as f:
            reader = csv.reader(f)
            hdr = next(reader)
            a = hdr.index("sci_campaign" if mission=="k2" else "sci_data_quarter")
            b = hdr.index("sci_channel")
            for q in reader:
                if q[2]=="LC" and int(q[1]) in lookup:
                    channels[int(q[1])][q[a]] = q[b]
    write(CAT/"ephemerides.csv",[dict(number=n,name=l,period=p,epoch=c,ra=xy[n][0],dec=xy[n][1],
          channels=json.dumps(channels[n],sort_keys=True)) for n,l,p,c in items if n in xy])
    print("External clocks",len(items),"hosts",len(lookup),"located",len(xy),flush=True)


def inverted():
    _,label,p,c = next(x for x in ephemerides() if x[0]==8622875)
    files = kepler_tars()
    out = []
    for n in (8622134,8557406,8622875):
        for h,d in raw(n,files):
            s = h["section"]
            if s not in (5,9,13):
                continue
            when = c+p*((s-5)//4)
            x = abs(d["time"]-when)
            y = d["pdc"]
            good = np.isfinite(x+y)
            on = (x<.7)&good
            off = (x>1.2)&(x<3.2)&good
            height = 1.e6*(np.median(y[on])/np.median(y[off])-1)
            out.append(dict(number=n,section=s,channel=h["channel"],clock=label,bkjd=when,
                            in_samples=on.sum(),flagged=np.sum(d["flags"][on]!=0),
                            out_samples=off.sum(),contrast_ppm=height))
    assert len(out)==9
    write(RESULTS/"pilot/inverted.csv",out)


if __name__=="__main__":
    retrieve()
    inverted()
    index()
