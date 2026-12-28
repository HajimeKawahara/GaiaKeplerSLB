"""Replay the original paired panel with full-star competition between peaks."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np

from slb.archive import RESULTS, rows, save, write
from slb.inventory import contents, packages, paths
from slb.pixels import shape
from slb.pulse import detect, load
from slb.sensitivity import OUT as ORIGINAL, SEED, match as original_match, panel
from .search import CAD, OUT, WORK, array, classify, correction, doubles, join, preliminary, record


def hit(x, c):
    return abs(x["t"]-c) <= .5*x["w"]*CAD


def replay(job):
    k, period = job
    dest = WORK/"panel"/f"{k}.json"
    if dest.exists():
        return json.loads(dest.read_text())
    trials = json.loads((ORIGINAL/f"{k}.json").read_text())
    if not trials:
        return []
    meta = contents(k)[0]
    good = sorted(s for s, (f, _) in meta.items() if f["status"] == "usable")
    rng = np.random.default_rng([SEED, k])
    anchor = meta[rng.choice(good)][0]
    epoch = rng.uniform(anchor["first"], anchor["last"])
    groups = defaultdict(list)
    before = [p for p in record(k)["peaks"] if p["sign"] == 1]
    for r in trials:
        assert abs((r["bkjd"]-epoch)/period - round((r["bkjd"]-epoch)/period)) < 1.e-9
        groups[r["width"], r["ppm"]].append(r)
    series = []
    for path in packages(k):
        for f, d in load(path, k):
            if f["status"] != "usable":
                continue
            reg = correction(d) if f["mission"] == "K2" else None
            phase = (d["time"]-epoch+period/2) % period-period/2
            series.append((f, d, phase, reg))
    out = []
    for (w, a), cases in groups.items():
        variants = defaultdict(list)
        sections = {r["section"] for r in cases}
        legacy = {}
        for f, d, phase, reg in series:
            cad = f["cadence_days"]
            u = np.mean([shape(phase+cad*j/11, 0., w) for j in range(-5, 6)], axis=0)
            scale = 1+a*1.e-6*u
            model = dict(d, sap=d["sap"]*scale, pdc=d["pdc"]*scale)
            if f["section"] in sections:
                legacy[f["section"]] = detect(model, cad)[1]
            variants["native"].append(array(model, f["section"]))
            if reg is not None:
                variants["motion"].append(array(model, f["section"], reg))
        detected = []
        for mode, parts in variants.items():
            data = doubles(join(parts))
            for x in preliminary(data)[0]:
                if any(hit(x, v["bkjd"]) for v in cases):
                    detected.append(dict(x, mode=mode, **classify(data, x)))
        for r in cases:
            c = r["bkjd"]
            old = legacy[r["section"]]
            prior = original_match(old, c)
            assert bool(prior) == bool(r["found"])
            assert bool(prior and prior["support"]) == bool(r["support"])
            match = [x for x in detected if hit(x, c)]
            def strict(t, width):
                return abs(t-c) <= .5*min(w, width) and .5*w <= width <= 2*w
            first = any(x["sign"] == 1 and strict(x["bkjd"], x["duration_days"]) for x in old)
            score = max((x["score"] for x in match), default=0.)
            strict_score = max((x["score"] for x in match if strict(x["t"], x["w"]*CAD)), default=0.)
            second = strict_score > 0
            out.append(dict(number=k, mission=r["mission"], section=r["section"], bkjd=c,
                       width=w, ppm=a, eligible=r["eligible"], old_base=r["original"],
                       base=int(any(hit(x, c) for x in before)), old=r["found"],
                       supported=r["support"], native=int(any(x["mode"] == "native" for x in match)),
                       motion=int(any(x["mode"] == "motion" for x in match)),
                       score=score, strict_score=strict_score,
                       new=int(bool(match)), union=int(r["found"] or bool(match)),
                       strict_old=int(first), strict_new=int(second), strict_union=int(first or second),
                       strong=int(any(x.get("strong") for x in match)),
                       isolated=int(any(x.get("isolated") and abs(x["bkjd"]-c) <= .5*x["days"]
                                        for x in match))))
    save(dest, out)
    return out


def summarize(items):
    cases = defaultdict(list)
    summary = defaultdict(Counter)
    for r in items:
        cases[r["mission"], r["width"], r["ppm"], r["number"]].append(r)
    for (m, w, a, k), group in cases.items():
        valid = [x for x in group if x["eligible"]]
        clean = [x for x in valid if not (x["old_base"] or x["base"])]
        c = Counter(stars=1, windows=len(group), eligible=len(valid), clean=len(clean))
        for key in ("old", "supported", "native", "motion", "new", "union", "strong", "isolated",
                    "strict_old", "strict_new", "strict_union"):
            c[key] = sum(x[key] for x in valid)
            c["clean_"+key] = sum(x[key] for x in clean)
        c["repeated"] = int(c["union"] >= 2)
        for cycles in ("all", str(len(valid))):
            summary[m, a, w, cycles].update(c)
    return [dict(mission=m, ppm=a, width=w, cycles=z, **c)
            for (m, a, w, z), c in sorted(summary.items())]


def thresholds(chosen):
    """Match the original trigger counts outside the injection panel for each sign."""
    panel_ids = {k for k, _ in chosen}
    scores, counts, stars = defaultdict(list), Counter(), Counter()
    for r in rows(OUT/"coverage.csv"):
        k, m = int(r["number"]), r["mission"]
        if k in panel_ids or r["role"] != "new_sample" or r["match"] != "unique" or not int(r["checked"]):
            continue
        stars[m] += 1
        for sign, key in ((1, "old_up"), (-1, "old_down")):
            counts[m, sign] += int(r[key] or 0)
        for x in record(k)["peaks"]:
            scores[m, x["sign"]].append(x["score"])
    for key, n in counts.items():
        m, sign = key
        x = np.array(scores[key])
        threshold = np.partition(x, -n)[-n]
        yield dict(mission=m, sign=sign, sample=stars[m], original=n, peaks=len(x),
                   threshold=threshold, retained=int((x >= threshold).sum()))


def gains(items, chosen, limits):
    """Resample targets within injected period. Retain all widths and cycles together."""
    for j, mission in enumerate(("Kepler", "K2")):
        rng = np.random.default_rng([SEED, j, 1])
        groups = defaultdict(list)
        for k, p in chosen:
            if (k < 100000000) == (mission == "Kepler"):
                groups[p].append(k)
        stars = [k for group in groups.values() for k in group]
        index = {k: i for i, k in enumerate(stars)}
        bootstrap = np.hstack([rng.choice([index[k] for k in group], (5000, len(group)))
                               for group in groups.values()])
        clean = [r for r in items if r["mission"] == mission and r["eligible"]
                 and not (r["old_base"] or r["base"])]
        for a in sorted({v["ppm"] for v in clean}):
            tests = [v for v in clean if v["ppm"] == a]
            ids = [index[v["number"]] for v in tests]
            sizes = np.bincount(ids, minlength=len(stars))
            denominator = sizes[bootstrap].sum(axis=1)
            for prefix in ("", "strict_"):
                old, new, both = [sum(v[prefix+key] for v in tests) for key in ("old", "new", "union")]
                result = dict(mission=mission, ppm=a, rule="strict" if prefix else "initial",
                              targets=len(stars), contributing=len(set(ids)), clean=len(tests),
                              old=old, morphology=new, combined=both)
                if not prefix:
                    supported = sum(v["supported"] for v in tests)
                    extra = [v["isolated"] * (1-v["supported"]) for v in tests]
                    counts = np.bincount(ids, weights=extra, minlength=len(stars))
                    dist = 100*counts[bootstrap].sum(axis=1)/denominator
                    low, high = np.percentile(dist, [2.5, 97.5])
                    result.update(supported=supported, isolated=sum(v["isolated"] for v in tests),
                                  supported_or_isolated=supported+sum(extra),
                                  added_to_raw=sum(v["isolated"]*(1-v["old"]) for v in tests),
                                  support_gain_pp=100*sum(extra)/len(tests), support_lower_pp=low, support_upper_pp=high)
                for label, rule in (("", None), ("up_", 1), ("down_", -1)):
                    if rule:
                        cut = next(t["threshold"] for t in limits if (t["mission"], t["sign"]) == (mission, rule))
                        hits = [int(v[prefix+"score"] >= cut) for v in tests]
                        result[label+"matched"] = sum(hits)
                    else:
                        hits = [v[prefix+"union"] for v in tests]
                    diff = [b-v[prefix+"old"] for b, v in zip(hits, tests)]
                    gain = np.bincount(ids, weights=diff, minlength=len(stars))
                    dist = 100*gain[bootstrap].sum(axis=1)/denominator
                    result[label+"gain_pp"] = 100*(sum(hits)-old)/len(tests)
                    result[label+"lower_pp"], result[label+"upper_pp"] = np.percentile(dist, [2.5, 97.5])
                yield result


if __name__ == "__main__":
    paths()
    chosen = panel()
    assert chosen == [(int(x["number"]), float(x["period"])) for x in rows(RESULTS/"injection_stars.csv")]
    trials = []
    with ProcessPoolExecutor(6) as pool:
        for i, batch in enumerate(pool.map(replay, chosen), 1):
            trials.extend(batch)
            if i % 10 == 0:
                print(i, len(trials), flush=True)
    write(OUT/"trials.csv", trials)
    write(OUT/"injections.csv", summarize(trials))
    limits = list(thresholds(chosen))
    write(OUT/"thresholds.csv", limits)
    write(OUT/"gain.csv", list(gains(trials, chosen, limits)))
