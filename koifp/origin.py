"""Find DR4 counterparts for the KOI samples, including stars without published orbits."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import numpy as np
from scipy.spatial import cKDTree
from slb.catalog import targets, unit
from slb.field import neighbors, regions
from slb.archive import write, rows
from .inputs import EXTRA, hosts, supplement, OUT


def match():
    x = targets()
    x = x[np.isin(x.number, list(hosts() | supplement() | EXTRA))]
    tree = cKDTree(unit(x.ra, x.dec))
    tag = hashlib.sha256(x.tobytes()).hexdigest()[:16]
    jobs = [(n, size, x, tree, tag) for n, size in regions(x)]
    pairs = defaultdict(list)
    with ThreadPoolExecutor(3) as pool:
        for j, f in enumerate(pool.map(neighbors, jobs), 1):
            for r in rows(f):
                pairs[int(r["number"])].append(r)
            print(j, "/", len(jobs), flush=True)
    result = []
    for n, kp in zip(x.number, x.kp):
        zs = sorted(pairs[n], key=lambda r:float(r["separation"]))
        # Store match diagnostics only. A close positional match does not locate a pulse.
        obj = dict(kic=n, count_2as=sum(float(z["separation"])<2 for z in zs))
        if zs:
            r = zs[0]
            obj.update(source_id=r["source_id"], distance_arcsec=r["separation"],
                       kp_minus_g=kp-float(r["g"]), measured_pm=r["measured_pm"],
                       unreliable=r["bad_astrometry"])
            if len(zs)>1:
                obj.update(next_arcsec=zs[1]["separation"], delta_g=float(zs[1]["g"])-float(r["g"]))
            for field in ("kp_minus_g", "delta_g"):
                if field in obj and not np.isfinite(obj[field]):
                    obj[field] = None
        result.append(obj)
    write(OUT/"counterparts.csv", result)


if __name__=="__main__":
    match()
