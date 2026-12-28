"""Individual visits and difference images for the strongest eligible repeat per host."""
from concurrent.futures import ThreadPoolExecutor, as_completed
import json

from slb.archive import save
from slb.pulse import clean, load
from .astrometric import candidates
from .inputs import WORK, DATA, OUT, write, rows
from .light import paths
from .pixels import prepare, test
from .review import visits, centered


def targets():
    periods = candidates()
    seen = set()
    for r in rows(OUT/"periodic.csv"):
        k = int(r["kic"])
        P = float(r["period"])
        if k not in seen and k in periods and P in periods[k] and int(r["clear"])>=2:
            yield k, P, float(r["shape_center"]), float(r["shape_duration"])
            seen.add(k)
    yield 9449320, 88.91318664, 177.1370581, .079551964375
    yield 10389280, 358.8042023, 414.8270456, .298
    yield 10525487, 101.04006757525741, 1302.8, 1.35
    yield 11519182, 187.43305720512524, 1508.12, .69


def evaluate(k, P, c, d):
    path = WORK/"repeat"/f"{k}.json"
    if path.exists():
        result = json.loads(path.read_text())
        if result and (result[0]["period"], result[0]["epoch"], result[0]["days"])==(P, c, d):
            return result
    group = list(visits(k, c, P, d))
    # Avoid giving a single season all the weight when many periods are observable.
    ranked = sorted(group, key=lambda r:-min(r["z"],r["sap_z"]))
    by_season = {}
    for r in ranked:
        by_season.setdefault(r["quarter"]%4, r)
    keep = list(by_season.values())
    for r in ranked:
        if len(keep)<6 and r not in keep:
            keep.append(r)
    for info, _ in load(DATA/paths()[k], k):
        covered = [v for v in group if v["quarter"]==info["section"]]
        for r in covered:
            r["channel"] = info["channel"]
        events = [r for r in covered if r in keep]
        if events:
            stamp = prepare(info)
            for r in events:
                result = test(stamp, r["bkjd"], d)
                r["pixel_ok"] = centered(result)
                r.update(result)
    result = clean(group)
    save(path, result)
    return result


if __name__=="__main__":
    paths()
    result = []
    with ThreadPoolExecutor(4) as pool:
        jobs = {pool.submit(evaluate,*r):r[0] for r in targets()}
        for i, z in enumerate(as_completed(jobs),1):
            result.extend(z.result())
            print(i, "/", len(jobs), jobs[z], len(result), flush=True)
    write(OUT/"repeats.csv", sorted(result, key=lambda r:(r["kic"], r["bkjd"])))
