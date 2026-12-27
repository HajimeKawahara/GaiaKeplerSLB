"""Check all Gaia DR4 gaia_source neighbors of orbit matches, including stars without orbits."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import io
import hashlib
import json
import threading
import time
import numpy as np
import pyarrow.parquet as pq
import requests
from astropy import units as u
from astropy_healpix import HEALPix
from scipy.spatial import cKDTree
from .archive import CACHE, DATA, DR4, PILOT, RESULTS, digest, get, rows, save, write
from .catalog import CAT, propagate, targets, unit
from .sample import RAD

OUT = DATA/"gaia/GaiaSource"
LOCAL = threading.local()
COLUMNS = ("source_id","unreliable_astrometry","unreliable_g_photometry","ref_epoch",
           "ra","dec","pmra","pmdec","phot_g_mean_mag")


def regions(x):
    h = HEALPix(nside=2048,order="nested")
    hp = np.unique(h.lonlat_to_healpix(x.ra*u.deg,x.dec*u.deg))
    hp = np.unique(np.r_[hp,h.neighbours(hp).ravel()])
    f = get(DR4+"GaiaSource/_data_file_sizes.txt",OUT/"_data_file_sizes.txt")
    for line in f.read_text().splitlines():
        name,size = line.split()
        key = name.split("region=")[1].split("/")[0]
        level = len(key)-1
        px = int(key[0],16)*4**level + int(key[1:],4)
        if np.any(hp//4**(11-level)==px):
            yield name[2:],int(size)


def subset(name,size):
    """Fetch only the Parquet footer and needed byte ranges. Verify endpoints and a stable ETag."""
    if not hasattr(LOCAL,"client"):
        LOCAL.client = requests.Session()
    url = DR4+"GaiaSource/"+name
    tags = set()
    spans = []
    def part(a,b):
        for wait in (0,5,15,45):
            time.sleep(wait)
            try:
                r = LOCAL.client.get(url,headers={"Range":f"bytes={a}-{b-1}"},
                                     timeout=(20,100))
                r.raise_for_status()
                if r.headers.get("Content-Range")!=f"bytes {a}-{b-1}/{size}" or len(r.content)!=b-a:
                    raise ValueError("range mismatch")
                tags.add(r.headers.get("ETag"))
                assert len(tags)==1
                spans.append([a,b,hashlib.sha256(r.content).hexdigest()])
                return r.content
            except (requests.RequestException,ValueError):
                if wait==45:
                    raise
    tail = part(max(0,size-262144),size)
    assert tail[-4:]==b"PAR1"
    footer = 8+int.from_bytes(tail[-8:-4],"little")
    if footer>len(tail):
        tail = part(size-footer,size)
    meta = pq.read_metadata(io.BytesIO(tail))
    ranges = []
    for k in range(meta.num_row_groups):
        for i in range(meta.num_columns):
            col = meta.row_group(k).column(i)
            if col.path_in_schema in COLUMNS:
                start = col.dictionary_page_offset or col.data_page_offset
                stop = start+col.total_compressed_size
                if ranges and 0<=start-ranges[-1][1]<3_000_000:
                    ranges[-1][1] = stop
                else:
                    ranges.append([start,stop])
    with io.BytesIO() as buf:
        buf.write(b"PAR1")
        buf.seek(size-len(tail))
        buf.write(tail)
        for a,b in ranges:
            buf.seek(a)
            buf.write(part(a,b))
        table = pq.ParquetFile(buf,metadata=meta).read(columns=COLUMNS,use_threads=False)
    assert table.num_rows==meta.num_rows and tuple(table.column_names)==COLUMNS
    return table,dict(file=name,bytes=size,etag=tags.pop(),spans=spans,rows=meta.num_rows)


def neighbors(task):
    name,size,x,tree,signature = task
    dst = OUT/signature/(name.split("/")[-1]+".csv")
    meta = dst.with_suffix(".json")
    if meta.exists() and json.loads(meta.read_text())["sha256"]==digest(dst):
        return dst
    table,info = subset(name,size)
    sid,bad,g_bad,epoch,ra,dec,u,v,mag = [c.to_numpy() for c in table.columns]
    assert np.all(epoch==2017.5)
    motion = np.isfinite(u+v)
    xy = propagate(ra,dec,np.where(motion,u,0.),np.where(motion,v,0.))
    # Keep a buffer for catalog-epoch diagnostics. Use the 12 arcsec limit in the final join.
    pairs = cKDTree(xy).sparse_distance_matrix(tree,15*RAD,output_type="ndarray")
    matches = [dict(number=x.number[j],source_id=sid[i],separation=d/RAD,g=mag[i],
                    measured_pm=int(motion[i]),bad_astrometry=bad[i],bad_g=g_bad[i])
               for i,j,d in pairs]
    write(dst,matches,"number source_id separation g measured_pm bad_astrometry bad_g".split())
    save(meta,dict(info,sha256=digest(dst)))
    return dst


def targets_for_review():
    focus = {int(r["number"]) for r in rows(CAT/"neighbors.csv")
             if r["match"] not in ("wide","other_nss")}|set(PILOT)|{8557406,8622875}
    x = targets()
    return x[np.isin(x.number,list(focus))]


def main():
    x = targets_for_review()
    tree = cKDTree(unit(x.ra,x.dec))
    signature = hashlib.sha256(x.tobytes()).hexdigest()[:16]
    todo = [(name,size,x,tree,signature) for name,size in regions(x)]
    print("Gaia fields",len(x),len(todo),signature,flush=True)
    data,files = [],[]
    with ThreadPoolExecutor(3) as pool:
        for p in pool.map(neighbors,todo):
            files.append(p)
            data.extend(rows(p))
            if len(files)%10==0:
                print(len(files),len(todo),len(data),flush=True)
    # Adopt the repaired PMs from the orbit lookup wherever present.
    keyed = {(r["number"],r["source_id"]):r for r in data}
    assert len(keyed)==len(data)
    for r in rows(CAT/"neighbors.csv"):
        a = r["number"],r["source_id"]
        if a in keyed:
            keyed[a]["separation"] = r["separation_arcsec"]
    data = [r for r in data if float(r["separation"])<=12.]
    data.sort(key=lambda r:(int(r["number"]),float(r["separation"])))
    write(CAT/"field.csv",data)
    write(CAT/"field_files.csv",[dict(file=p.relative_to(DATA),sha256=digest(p)) for p in files])
    print("Field rows",len(data),len(set(r["number"] for r in data)),flush=True)


if __name__=="__main__":
    main()
