"""Match the isolated list to old triggers, catalog draws and comparison phases."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip

from slb.archive import COMPARISONS, CONTROLS, PILOT, RESULTS, rows, write
from slb.inventory import contents, paths
from slb.timing import jobs, link, PHASES
from koifp.review import geometry
from .images import selected
from .search import CAD, OUT, record, roster


def controls():
    for r in rows(RESULTS/"pilot/windows.csv"):
        k, sign, c = int(r["number"]), int(r["sign"]), float(r["expected_bkjd"])
        peaks = [x for x in record(k)["peaks"] if x["sign"] == sign]
        hits = [x for x in peaks if abs(x["t"]-c) <= .5*x["w"]*CAD]
        a = max(hits, key=lambda x: x["score"], default={})
        iso = any(x.get("isolated") and abs(x["bkjd"]-c) <= .5*x["days"] for x in peaks)
        yield dict(number=k, sign=sign, cycle=r["cycle"], expected=c, eligible=r["eligible"],
                   old=r["matched"], status=r["status"], found=bool(hits), isolated=iso,
                   t=a.get("t"), w=a.get("w"), score=a.get("score"), strong=a.get("strong", False))


def context(k, catalog):
    if k not in catalog:
        return dict(number=k, mission="Kepler", match="outside", catalog="absent",
                    role="positive" if k in CONTROLS else "comparison")
    return {key: catalog[k][key] for key in ("number", "mission", "match", "catalog", "role", "source_id")}


def comparisons():
    for r in rows(RESULTS/"pilot/pixels.csv"):
        k, c = int(r["number"]), float(r["bkjd"])
        if k not in COMPARISONS:
            continue
        peaks = [x for x in record(k)["peaks"] if x["sign"]==1 and x["section"]==int(r["section"])]
        hits = [x for x in peaks if abs(x["t"]-c) <= .5*x["w"]*CAD]
        a = max(hits, key=lambda x:x["score"], default={})
        fields = ("number","section","bkjd","width","window","flagged","rolling","blind")
        yield dict({f:r[f] for f in fields}, found=bool(hits), score=a.get("score"), strong=a.get("strong",False),
                   alternative=a.get("alternative"), advantage=a.get("advantage"), step=a.get("step"),
                   isolated=any(x.get("isolated") and abs(x["bkjd"]-c)<=.5*x["days"] for x in peaks))


def summarize(data):
    peaks = data["peaks"]
    counts = {**data.get("native", {}), **{"motion_"+a: b for a, b in data.get("motion", {}).items()}}
    for mode in ("native", "motion"):
        if mode == "motion" and mode not in data:
            continue
        for sign, tag in ((1, "up"), (-1, "down")):
            group = [x for x in peaks if x["mode"] == mode and x["sign"] == sign]
            key = mode+"_"+tag
            counts.update({key: len(group), key+"_strong": sum(x.get("strong", False) for x in group),
                           key+"_isolated": sum(x.get("isolated", False) for x in group)})
    return counts


def compare(job):
    k, events, solutions = job
    sources = [r for r in solutions if r["status"] == "ok"]
    measurements = [dict(r, support=True, duration_days=r["days"], amplitude_ppm=r["wide_ppm"],
                         z=r["sn"]) for r in events]
    links, shifts = link(k, measurements, sources)
    info = contents(k)[0]
    for r in events:
        r["channel"] = info[r["section"]][0]["channel"]
        best = geometry(sources, r)
        r.update(best)
        a = [x for x in links if x["event"] == r["event"]]
        if a:
            h = max(a, key=lambda x: (x["joint_supported"], x["scale"], x["lens"], x["hits"]))
            r.update(best_solution=h["solution"], best_node=h["node"], scale=h["scale"],
                     time_hits=h["hits"], joint=h["joint_supported"])
    return events, links, shifts


def main():
    catalog, sol = roster(), jobs()
    paths()
    summary, todo, old = [], [], defaultdict(list)
    with gzip.open(RESULTS/"signed_peaks.csv.gz", "rt") as stream:
        for x in csv.DictReader(stream):
            old[int(x["number"]), int(x["section"]), int(x["sign"])].append(x)
    prior = {(int(r["kic"]), float(r["bkjd"])) for r in rows(RESULTS/"koifp/isolated.csv")}
    for k in sorted(set(catalog) | set(PILOT)):
        data, star = record(k), context(k, catalog)
        events = selected(data)
        if k in catalog:
            src = catalog[k]
            assert data["files"] == int(src["checked"])
            assert all(data.get("native", {}).get(name, 0) == int(src[name]) for name in ("usable", "retained"))
            summary.append(dict(star, old_status=src["status"], old_up=src["rises"], old_down=src["dips"],
                                checked=data["files"], **summarize(data),
                                up=sum(x["sign"] == 1 for x in events), down=sum(x["sign"] < 0 for x in events)))
        if events:
            todo.append((k, events, sol[k]))
    output, pairs, counts = [], [], Counter()
    with ProcessPoolExecutor(4) as pool:
        for events, links, shifts in pool.map(compare, todo, chunksize=8):
            k = events[0]["number"]
            star = context(k, catalog)
            pairs.extend(links)
            for r in events:
                same = [a for a in old[k, r["section"], r["sign"]] if
                        abs(float(a["bkjd"])-r["bkjd"]) <= .5*max(float(a["duration_days"]), r["days"])]
                if same:
                    a = min(same, key=lambda x: abs(r["bkjd"]-float(x["bkjd"])))
                    r.update(old_event=a["event"], old_z=a["z"], old_support=a["support"],
                             old_review=a["review"], old_result=a["disposition"])
                r["support_overlap"] = any(x["support"] == "True" for x in same)
                r["prior_isolated"] = r["sign"] == 1 and (k, r["bkjd"]) in prior
                output.append({**star, **r})
            if k not in catalog or k in PILOT:
                continue
            for sign, values in shifts.items():
                for i, hits in enumerate(values):
                    for sample in (["all", "unique_new"] if star["match"] == "unique"
                                   and star["role"] == "new_sample" else ["all"]):
                        key = star["mission"], sample, sign, i
                        counts[key, 1] += int(hits >= 1)
                        counts[key, 2] += int(hits >= 2)
    stats = [dict(mission=m, sample=l, sign=s, shift=j/PHASES, stars=counts[(m,l,s,j),1],
                  repeats=counts[(m,l,s,j),2]) for m,l,s,j in sorted({key for key,n in counts})]
    overlap = Counter((int(r["number"]), r["sign"]) for r in output if r.get("old_event"))
    for star in summary:
        star["any_searched"] = star["old_status"] == "searched" or star.get("valid", 0) > 0
        for sign, name in ((1, "up"), (-1, "down")):
            star["added_"+name] = star[name] - overlap[int(star["number"]), sign]
    write(OUT/"coverage.csv", summary)
    write(OUT/"controls.csv", list(controls()))
    write(OUT/"comparisons.csv", list(comparisons()))
    write(OUT/"events.csv", output)
    write(OUT/"timing.csv", pairs)
    write(OUT/"shifts.csv", stats)
    print(len(summary), "targets", len(output), "signed isolated events", len(pairs), "node tests")


if __name__ == "__main__":
    main()
