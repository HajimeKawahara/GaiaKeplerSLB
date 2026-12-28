"""Apply the same checks to selected Kepler and K2 hosts outside the orbit census."""
from concurrent.futures import ThreadPoolExecutor
import json
import sys
from slb.archive import DATA, digest, get, rows, write
from slb.catalog import k2_products
from slb.inventory import paths
from slb.pulse import load
from slb.survey import products, retrieve
from . import aliases, archive, folds, search
from .images import measure, selected
from .repeats import visits
from .search import OUT


def k2fp():
    table = list(rows(DATA/"external/k2pc.csv"))
    def epic(r):
        return int(r["epic_hostname"].removeprefix("EPIC ") or 0)
    keys = {epic(r) for r in table if r["disposition"] in ("FALSE POSITIVE", "REFUTED")}
    groups = {k: [] for k in sorted(keys-search.roster().keys())}
    for r in table:
        if epic(r) in groups:
            groups[epic(r)].append(r)
    return groups


def invpc():
    """Take every PC in the inverted Robovetter output and all INV records on its host."""
    file = get(archive.INV+"output.txt", archive.RAW/"invout.txt")
    candidates = {v[0]: v[1] for v in (s.split() for s in file.read_text().splitlines())
                  if len(v) >= 3 and v[0][:1].isdigit() and v[2] == "PC"}
    census = search.roster()
    ids = {int(v.split("-")[0]) for v in candidates}
    groups = {k: [] for k in sorted(ids-census.keys())}
    events = []
    for k, r in archive.inverted():
        if k in groups:
            groups[k].append(r)
        if r[1] in candidates:
            events.append(dict(number=k, name=r[1], period=r[2], epoch=r[3], duration=r[4],
                               score=candidates[r[1]], census=k in census, sha256=digest(file)))
    assert len(events) == len(candidates) == len(ids)
    write(OUT/"invpc_records.csv", events)
    return groups


def download(keys):
    items = (list(products(set(keys))) if min(keys) < 100000000 else
             [(k, name, sha) for k, _, name, sha in k2_products() if k in keys])
    with ThreadPoolExecutor(4) as pool:
        for i, (k, path) in enumerate(pool.map(retrieve, items), 1):
            assert k == items[i-1][0]
            paths()[k].append(path)
            if i % 50 == 0:
                print(i, "files checked", flush=True)


def analyze(k, group):
    meta = {i["section"]: i for p in paths()[k] for i, _ in load(p, k)}
    search.run((k, {v["product"]: v["sha256"] for v in meta.values()}))
    d = search.record(k)
    events, images, clocks, cycles, shorter = selected(d), [], [], [], []
    for r in events:
        if r["sign"] == 1:
            images.extend(measure(meta[r["section"]], [r]))
    periods = group if k < 100000000 else [
        ("k2pandc", r["epic_candname"], float(r["pl_orbper"]), float(r["pl_tranmid"])-2454833., None)
        for r in group if r["pl_orbper"] and r["pl_tranmid"]]
    for mode in ("native", "motion"):
        if mode in d:
            clocks.extend(archive.scan((k, periods, mode)))
    if "native" in d:
        for sign in (1, -1):
            folds.scan((k, [], sign))
            file = search.WORK/("folds" if sign == 1 else "inverted_folds")/f"{k}.json"
            clocks.extend(dict(r, number=k, sign=sign) for r in json.loads(file.read_text())["folds"] if r["selected"])
    for i, r in enumerate(clocks):
        if not r["selected"]:
            continue
        data = search.cached(k, r["mode"], r["sign"])
        checks = list(visits(data, r["shape_center"], r["period"], r["shape_duration"]))
        clear = [v for v in checks if v["clear"]]
        r.update(clock=f"{k}-F{i+1}", checked=len(checks), clear=len(clear),
                 missing=sum(r["shape_fit_ppm"] > 5*v["err"] and v["z"] < 2 for v in checks))
        cycles.extend(dict(clock=r["clock"], **v) for v in checks)
        if r["sign"] > 0 and len(clear) >= 2:
            shorter.append(aliases.test(r))
            for v in sorted(clear, key=lambda x: -x["z"])[:6]:
                case = dict(event=r["clock"]+"/"+str(v["cycle"]), bkjd=v["bkjd"], days=r["shape_duration"])
                images.extend(measure(meta[int(v["section"])], [case]))
    summary = dict(number=k, records=len(group), periods=len(periods), files=d["files"],
                   status="not listed" if not meta else "searched" if d.get("native", {}).get("valid") else "no windows",
                   **d.get("native", {}), motion_valid=d.get("motion", {}).get("valid", 0),
                   rises=sum(r["sign"] == 1 for r in events), dips=sum(r["sign"] == -1 for r in events))
    files = [dict(number=k, section=q, product=i["product"], sha256=i["sha256"], status=i["status"])
             for q, i in meta.items()]
    return [summary], files, events, clocks, images, cycles, shorter


if __name__ == "__main__":
    label = sys.argv[1]
    groups = {"k2fp": k2fp, "invpc": invpc}[label]()
    search.WORK = archive.WORK = folds.WORK = search.WORK/label
    download(groups)
    with ThreadPoolExecutor(3) as pool:
        blocks = list(pool.map(lambda k: analyze(k, groups[k]), groups))
    for name, entries in zip(("hosts", "files", "events", "periods", "pixels", "cycles", "aliases"), zip(*blocks)):
        results = [r for group in entries for r in group]
        write(OUT/f"{label}_{name}.csv", results)
        print(name, len(results))
