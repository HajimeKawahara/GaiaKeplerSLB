"""Assemble the signed search, select follow-up clocks and count phase controls."""
from collections import Counter,defaultdict
import argparse
import csv
import gzip
import io
import json
import numpy as np
from .archive import CACHE,RESULTS,rows,write
from .inventory import contents
from . import motion,pairs,stack,timing
from .visits import forecast

PEAK = "event number section channel sign bkjd duration_days amplitude_ppm error_ppm z sap_z samples same drop_sample reduced contrast stable paired support".split()
LINK = "event solution node draws hits fraction geometry lens scale joint joint_lens joint_supported aliases supported_pairs partner cycles first_alias last_alias pair_period draw cycle offset_hours".split()
AUX = "number source_id mission role match solution method sign period epoch width separation score selected measured ppm error z chi2 drop_ppm drop_error drop1 tail expected draw branch m2 impact".split()


def gzip_writer(dest,fields):
    stream = io.TextIOWrapper(gzip.GzipFile(str(dest),"wb",compresslevel=6,mtime=0),newline="")
    writer = csv.DictWriter(stream,fieldnames=fields,extrasaction="ignore",lineterminator="\n")
    writer.writeheader()
    return stream,writer


def merits(r):
    """Prefer shared, scale-compatible draws over isolated time matches and aliases."""
    return (r["joint_supported"]>0,r["scale"]>0,r["joint_lens"]>0,r["lens"]>0,
            r["supported_pairs"]>0,r["joint"]>0,r["hits"]>0,r["joint_supported"],
            r["scale"],r["lens"],r["fraction"])


def phases(result,star,counts):
    if star["match"]!="unique" or star["role"]=="positive":
        return
    for s in ("1","-1"):
        for k,z in enumerate(result["background"][s]):
            counts[star["mission"],star["role"],s,k].update(stars=1,any_hit=int(z>0),
                                                        repeat=int(z>=2),three=int(z>=3))


def model_tests(n):
    for module in (pairs,stack):
        f = module.output(n)
        if not f.exists():
            continue
        out = json.loads(f.read_text())
        if module==pairs:
            for t in out["tests"]:
                yield dict(t,method="pair")
        else:
            for q in out["outcomes"]:
                yield from q["tests"]


def context(star):
    return {k:star[k] for k in ("number","source_id","mission","role","match")}


def independent(star,sol,aux=None):
    """Select informative supplemental maxima once per star and rule for a separate screen."""
    best = {}
    for t in model_tests(int(star["number"])):
        if aux:
            aux.writerow(dict(context(star),**t))
        if t["sign"]<0 or not t["measured"]:
            continue
        is_pair = t["method"]=="pair"
        if is_pair:
            if t["score"]<5.5 or t.get("drop1",-1.)<3.:
                continue
        elif t["z"]<6. or (t["measured"]>=2 and t.get("drop1",-1.)<3.) or (t["measured"]==1 and t["z"]<7.):
            continue
        label = "pair" if is_pair else ("stack" if t["measured"]>=2 else "single")
        if label in best and best[label]["score" if is_pair else "z"] >= t["score" if is_pair else "z"]:
            continue
        best[label] = t
    for label,t in best.items():
        h = sol[t["solution"]]
        yield dict(context(star),test=f"{star['number']}-{label}",route=label,solution=h["solution"],
                   kind=h["kind"],method=t["method"],period=t["period"],epoch=t["epoch"],
                   width=t["width"],draw=t.get("draw"),node=t.get("branch"),tail=t["tail"],
                   expected=t.get("expected",h["pulse_ppm"]),z=t["z"],drop1=t.get("drop1"),
                   measured=t["measured"],ppm=t["ppm"],score=t["score"],error=t["error"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--final",action="store_true")
    args = parser.parse_args()
    dest = RESULTS if args.final else CACHE
    sol = {r["solution"]:r for r in rows(RESULTS/"orbits.csv")}
    active = {int(r["number"]) for r in sol.values() if float(r["useful"] or 0)>0.}
    channels = defaultdict(list)
    counts,queue,other = defaultdict(Counter),[],[]
    total = Counter()
    aux = None
    if args.final:
        ls,links = gzip_writer(dest/"timing.csv.gz",LINK)
        ms,aux = gzip_writer(dest/"secondary.csv.gz",AUX)
    for star in rows(RESULTS/"targets.csv"):
        n = int(star["number"])
        if not int(star["listed"]):
            continue
        if args.final:
            assert timing.packed(n).exists() and pairs.output(n).exists()
            assert n not in active or stack.output(n).exists()
            assert n<200000000 or motion.output(n).exists()
        if not timing.packed(n).exists():
            continue
        data = timing.load(n)
        phases(data,star,counts)
        other.extend(independent(star,sol,aux))
        total["stars"]+=1
        if not data["links"]:
            continue
        info,events = contents(n)
        checks = defaultdict(list)
        for line in data["links"]:
            checks[line["event"]].append(line)
            if args.final:
                links.writerow(line)
        m = {v["event"]:v for v in json.loads(motion.output(n).read_text())} if motion.output(n).exists() else {}
        for e in events:
            key = e["event"]
            e["channel"] = info[e["section"]][0]["channel"]
            e.update(context(star))
            channels[e["mission"],e["section"],e["channel"]].append(e)
            b = max(checks[key],key=merits)
            e.update({k:b[k] for k in "solution node draws hits geometry lens scale joint joint_lens joint_supported aliases supported_pairs".split()})
            e.update(motion_z=m.get(key,{}).get("z"),kind=sol[b["solution"]]["kind"])
            support = e["support"]
            e["motion_support"] = bool(e["stable"] and e.get("contrast",-1)>0 and
                                       e["sign"]*(e["motion_z"] or 0.)>=2.)
            e["screen"] = ("repeat" if b["joint_supported"] else
                "single" if b["scale"] and support else
                "motion" if b["scale"] and e["motion_support"] else
                "unsupported" if not support else
                "period_only" if b["supported_pairs"] else
                "timing_only" if b["hits"] else "unresolved")
            total[e["sign"],e["screen"]]+=1
            if e["sign"]>0 and e["screen"] in ("repeat","single","motion"):
                p,c,w,expected = forecast(b["solution"],b["draw"])
                queue.append(dict(context(star),test=key,route=e["screen"],solution=b["solution"],
                    kind=e["kind"],method="blind",period=p,epoch=c,width=w,draw=b["draw"],
                    node=b["node"],expected=expected,z=e["z"],ppm=e["amplitude_ppm"],
                    error=e["error_ppm"],bkjd=e["bkjd"],section=e["section"],duration=e["duration_days"],
                    red=e["reduced"],sap_z=e["sap_z"],motion_z=e["motion_z"],scaled=b["scale"],
                    joint=b["joint_supported"],partner=b.get("partner"),pair_period=b.get("pair_period")))
    if args.final:
        ls.close()
        ms.close()
    # Same-channel excess, counting distinct other stars with either sign within a quarter width.
    events = []
    for group in channels.values():
        group.sort(key=lambda e:e["bkjd"])
        times = np.array([e["bkjd"] for e in group])
        widths = np.array([max(.06,.25*e["duration_days"]) for e in group])
        start,end = times.searchsorted(times-widths),times.searchsorted(times+widths,"right")
        for e,i,j in zip(group,start,end):
            d = group[i:j]
            others = {v["number"] for v in d if v["number"]!=e["number"]}
            e["coincident"] = len(others)
            e["inverted"] = len({v["number"] for v in d if v["number"] in others and v["sign"]!=e["sign"]})
            events.append(e)
    by_id = {e["event"]:e for e in events}
    for q in queue:
        q.update({k:by_id[q["test"]][k] for k in ("inverted","coincident","channel")})
    categories = ["repeat","single","motion","period_only","timing_only","unsupported","unresolved"]
    events.sort(key=lambda e:(-e["sign"],categories.index(e["screen"]),-abs(e["z"]),e["event"]))
    if args.final:
        fields = PEAK+"mission role match solution kind node draws hits geometry lens scale joint joint_lens joint_supported aliases supported_pairs motion_z motion_support screen coincident inverted".split()
        fp,table = gzip_writer(dest/"signed_peaks.csv.gz",fields)
        table.writerows(events)
        fp.close()
    queue.sort(key=lambda r:(categories.index(r["route"]),-r["z"],r["test"]))
    other.sort(key=lambda r:(r["route"],-r["z"],r["test"]))
    write(dest/"screen.csv",queue)
    write(dest/"secondary_screen.csv",other)
    write(dest/"phases.csv",[dict(mission=m,role=r,sign=s,shift=k/timing.PHASES,**v)
                 for (m,r,s,k),v in sorted(counts.items())])
    print(total)
    for subset in (queue,other):
        print("selected",len(subset),len({q["number"] for q in subset}),
              Counter((q["mission"],q["route"]) for q in subset))


if __name__=="__main__":
    main()
