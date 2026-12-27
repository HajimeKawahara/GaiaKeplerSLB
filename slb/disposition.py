"""Summarize the selected tests. Heuristic warnings set review order and never certify a lens."""
from collections import Counter,defaultdict
import argparse
import csv
import gzip
from .archive import CACHE,RESULTS,rows,write
from .follow import plans
from .screen import gzip_writer

# Individual judgments apply only to the named event or the tests of that particular system.
NOTES = {
    "5015667-8-1":("priority","Isolated stationary Q8 pulse. A dark companion fits both the pulse and Gaia scans with little extra astrometric loss. One observable passage and no verifying RVs."),
    "4751561-9-1":("tentative","Relaxed selection only. The Q9 stellar image disfavors the published moving-object track. Aperture dilution and a cost of 10.3 in astrometric chi-square remain concerns."),
    "7190639":("previous_candidate","Previously discussed system. Three positive visits at 611.54 d, two on the strict grid. Fixing the clock costs 9.7 in along-scan chi-square. The RV result is weak."),
    "6956136":("alternative","Fifteen rises cluster 1.14 to 1.45 d ahead of the KOI-3221 minimum. The eccentric 53.9 d orbit and the broad trough favor tidal variability."),
    "9958387":("alternative","The seven repeat peaks flank KOI-2677 dips about 1600 ppm deep. The individual Q7 rise at a different phase has a weak image and a background excursion."),
    "6292925":("unresolved","The broad repeat peaks favor a smooth fit. The catalog binary and SB1 clock agree at 13.61 d, distinct from the selected 15.8 d orbit."),
    "9290858":("unresolved","The Q4 feature favors a step. The Q13 repeat has a weak and displaced image. The separate Q12 rise does not repeat well."),
    "9268209":("unresolved","The two rises have smooth alternatives. The other visits have little signal at either anchored period."),
    "8479655":("unresolved","Over a hundred supported rises. The selected 57 d repeats have smooth alternatives."),
    "7373255":("alternative","A published heartbeat system. Repetition does not distinguish a lens from tidal variability here."),
    "8052474":("alternative","Known eclipsing binary and KOI-3640. Deep eclipses flank the apparent rises. A 245.5 d fold has declines of order one percent."),
    "4043443":("alternative","The approximately 120 d period matches deep recurring eclipses in the same binary. The positive lobes alone do not support lensing."),
    "11961695":("alternative","In Q5 and Q16 the positive lobes bracket deep eclipses of the 1082.815 d catalog binary. The flux declines by about four percent in each eclipse."),
    "6432059-7-1":("alternative","An eclipsing binary with short-period double peaks. The Q7 feature is embedded in that variability."),
    "6423415":("conflict","A conditional SB1 crossing conflicts with the approximately 129 degree orbital solutions near the same period."),
    "6616064":("conflict","The 654 d astrometric orbit is inclined about 61 degrees with an uncertainty near one degree."),
    "204008796":("conflict","Conditional SB1 timing. The astrometric orbit at 1330 d has inclination 105.73 plus or minus 0.28 degrees."),
    "212079776":("conflict","The conditional SB1 orbit conflicts with two astrometric solutions near 74 d with inclinations around 46 degrees."),
    "3746105":("unresolved","The nominal repeat loses support without the strongest visit. The Q14 pixel offset and halo flux also need an explanation."),
    "214363970":("unresolved","The C7 fold weakens without the strongest visit. Neither rise reaches a score of four in EVEREST. The Gaia solutions disagree on period."),
    "206166773-3-1":("unresolved","The C3 trigger on an SB1 clock falls below two in both EVEREST and the preferred K2SFF aperture. OpenOrbit has a much longer period."),
    "246280391":("alternative","Diffuse excess in all 45 pixels outside the aperture at both C12 peaks. EPIC 246295807 shows the second rise across its stamp too."),
    "3762777":("unresolved","Several short brightenings occur far closer together than the orbital period. The strongest is only a few cadences and the Gaia association is crowded."),
    "5470641":("unresolved","Short recurrent peaks occur at inconsistent intervals. Folding on the selected long clock fails to recover similar events."),
    "4075913-7-1":("unresolved","An abrupt rise follows missing cadences. Other predicted visits lack a comparable signal."),
    "4139254-4-2":("unresolved","Discontinuity near the apparent Q4 event. Both short and long Gaia orbital periods are present."),
    "3850331-pair":("alternative","Out-of-window oscillations near 0.624 and 1.248 cycles per day remove the 24 d positive fold."),
    "8539939-pair":("unresolved","The positive fold drops from 7.70 to 2.30 after removing oscillations fitted outside the windows."),
    "8558791-11-1":("unresolved","The refined pulse is long compared with a central transit and SAP favors a step. The orbital inclination also disfavors a crossing."),
    "7110815-9-1":("unresolved","Several other Q9 peaks and a better SAP alternative weaken the single-pulse interpretation."),
    "5545740-9-3":("conflict","Several Q9 rises. A central crossing at the selected time costs 29.6 in along-scan chi-square."),
    "7335749-pair":("conflict","The fitted period and epoch at central crossing cost 23.6 in along-scan chi-square."),
    "8114921-pair":("conflict","The fitted period and epoch at central crossing cost 16.8 in along-scan chi-square."),
    "11400842-stack":("unresolved","Both signs vary around periastron. A broad feature at 32.65 d and the SB1 timing also allow tidal variability."),
    "5785177-9-1":("unresolved","Both catalog inclinations are far from 90 degrees. No usable compact transit draw. SAP marginally prefers another shape."),
    "4570186-2-1":("unresolved","A pulse fits both flux products. Q11 scores only 1.83 at the anchored period. Forcing a timed central crossing adds 4.72 in astrometric chi-square."),
    "5308443-pair":("unresolved","Both peaks use the shortest pair width. No usable draw spans the two epochs. At least 46 of 1023 rolls match or exceed the score."),
    "8430822-pair":("unresolved","The fitted 0.0625 d width is short compared with a central passage near one day. No usable draw times both peaks."),
    "6424796-11-2":("unresolved","The orbital inclination is near 67 degrees. The stack of 41 visits is weaker than the selected Q11 peak."),
    "9944029-12-1":("unresolved","The timed central passage fits Gaia well. The other measured cycle scores only 0.25."),
    "7767605-11-1":("unresolved","The selected 2472 d orbit covers only one event. A separate 541 d alias gives two other visits with a combined score below one."),
    "4990664-6-1":("unresolved","The SAP shape strongly favors an alternative despite the PDCSAP rise."),
    "11251372-6-1":("unresolved","The Q16 visit scores 1.95 in PDCSAP and 1.03 in SAP. The Q6 shape advantage is small."),
    "7258871-15-1":("unresolved","The single visit is weak in SAP. A timed central crossing adds 10.5 in along-scan chi-square."),
    "6359932-9-5":("unresolved","A negative halo signal and large corrected offset undermine the Q9 localization. Another rise follows within ten days."),
    "3859838-5-1":("unresolved","The two other visits stack to less than one on the anchored clock."),
    "12203527-7-1":("unresolved","Three weaker visits have positive signs but each scores below two. The selected rise spans only a few cadences."),
    "11521678":("unresolved","The Q10 rise favors a step in both reductions. The other visits on the selected 305 d orbit fail to reproduce it."),
}


def grouped(folder,name):
    table = defaultdict(list)
    for q in rows(folder/(name+".csv")):
        table[q["test"]].append(q)
    return table


def value(q,k):
    return float(q.get(k) or 0.)


def evaluate(r,times,pixels,flags,shapes,sol):
    k,n = r["test"],r["number"]
    anchored = bool(r.get("bkjd"))
    original,last = times[0],times[-1]
    assert last["name"]==("anchored" if anchored else "input")
    assert float(original["period"])==float(last["period"])==float(r["period"])
    alias = next((u for u in times if u["name"]=="alias"),{})
    assert len(pixels)==len(flags)==len(shapes)>0
    for a,b,d in zip(pixels,flags,shapes):
        assert a["section"]==b["section"]==d["section"] and a["bkjd"]==b["bkjd"]==d["bkjd"]
    # For supplemental clocks use the highest scoring measured visit for window diagnostics.
    px,g,h = pixels[0],flags[0],shapes[0]
    m = r["mission"]=="K2"
    warn = []
    geometry = value(g,"closest_edge_sigma")
    profile = value(px,"corrected_profile_z")
    z = profile if m else max(profile,value(px,"profile_z"))
    if geometry>4:
        warn.append("inclination")
    if g["own"]:
        warn.append("listed_host")
    if value(last,"max_down")>max(20,3*value(r,"z")) or value(last,"dip_z")>max(20,3*value(r,"z")):
        warn.append("strong_dips")
    if value(g,"other_any")>=2:
        warn.append("coincidence")
    if g["mars_window"]=="True":
        warn.append("Mars_interval")
    if abs(value(px,"background_contrast"))>3:
        warn.append("background")
    if m and value(px,"roll_sap_z")<2:
        warn.append("roll_sensitive")
    if z<3:
        warn.append("weak_image")
    offsets = [value(px,a+"offset_tail") for a in ("","corrected_") if px[a+"offset_tail"]]
    if not offsets:
        warn.append("no_position")
    elif max(offsets)<.05:
        warn.append("offset")
    if not h["margin"] or value(h,"margin")<0:
        warn.append(h["alternative"] or "sparse")
    if value(h,"nearest_edge_h")>1:
        warn.append("edge_gap")
    if value(last,"supported_up")>8:
        warn.append("frequent")
    if anchored and value(last,"other") and value(last,"repeat_gap")>=4 and value(last,"other_z")<2:
        warn.append("unequal_visits")
    if not anchored and (value(last,"measured")<2 or value(last,"drop1")<2):
        warn.append("weak_repeat")
    caution = []
    if r["kind"]=="SB1":
        caution.append("assumed_edge_on")
    if r["match"]!="unique":
        caution.append("neighbor")
    if r["method"]=="relaxed":
        caution.append("relaxed")
    if r["method"]=="pair":
        caution.append("fitted_phase")
    if sol["fallback"]:
        caution.append("stellar_default")
    if value(sol,"oo_flags"):
        caution.append("orbit_flags")
    if value(px,"thruster") or value(px,"rolling"):
        caution.append("flagged_cadences")
    if anchored and not value(last,"other"):
        caution.append("one_visit")
    note = NOTES.get(k,NOTES.get(n))
    if r["role"]=="positive":
        note = ("control","Known SLB host. Only the reference-time matches in the pilot count as recoveries.")
    disposition,reason = note or ("unresolved","Review warnings remain." if warn else
          "No independent identification. A passing screen alone is insufficient.")
    core = "test number source_id mission role match method route solution kind node draw period epoch width z ppm expected".split()
    item = dict(disposition=disposition,review="individual" if note else "screen",
        **{q:r.get(q) for q in core},section=px["section"],bkjd=px["bkjd"],duration=px["width"],
        input_measured=original["measured"],input_z=original["z"],clock=last["name"],
        tested_period=last["period"],cycles=last["cycles"],measured=last["measured"],
        alias_period=alias.get("period"),alias_measured=alias.get("measured"),alias_other_z=alias.get("other_z"),
        stack_z=last["z"],sap_stack_z=last["sap_z"],drop1=last["drop1"],other_z=last["other_z"],
        margin=h["margin"],sap_margin=h["sap_margin"],profile_z=px["profile_z"],
        corrected_profile_z=px["corrected_profile_z"],roll_sap_z=px["roll_sap_z"],
        other_stars=g["other_any"],listed=g["own"],edge_sigma=g["closest_edge_sigma"],
        cautions=" ".join(caution),warnings=" ".join(warn),reason=reason)
    return item


def rank(q):
    order = ("priority","tentative","previous_candidate","unresolved","conflict","alternative","control")
    return (order.index(q["disposition"]),len(q["warnings"].split()),q["match"]!="unique",
            -value(q,"z"),q["test"])


def count(folder,review):
    group = defaultdict(Counter)
    for q in rows(folder/"coverage.csv"):
        a = group[q["mission"],q["role"],q["match"]]
        a.update(stars=1,searched=int(q["status"]=="searched"),rise_stars=int(int(q["rises"])>0),
                 dip_stars=int(int(q["dips"])>0),rises=int(q["rises"]),dips=int(q["dips"]))
    visited = {}
    for q in review:
        a = group[q["mission"],q["role"],q["match"]]
        event = q["method"] in ("blind","relaxed")
        if event:
            visited[q["test"]] = q
            a["events_"+q["disposition"]]+=1
            a["review_"+q["review"]]+=1
        else:
            a["supplemental_tests"]+=1
    seen = set()
    source = folder/"signed_peaks.csv.gz"
    tmp = source.with_suffix(".tmp.gz")
    with gzip.open(source,"rt") as f:
        reader = csv.DictReader(f)
        keys = list(dict.fromkeys(reader.fieldnames+["review","disposition"]))
        stream,table = gzip_writer(tmp,keys)
        for q in reader:
            a = group[q["mission"],q["role"],q["match"]]
            if q["sign"]=="1":
                a["positive_"+q["screen"]]+=1
                if q["event"] in visited:
                    seen.add(q["event"])
                    result = visited[q["event"]]
                    q.update(review=result["review"],disposition=result["disposition"])
                else:
                    a["unreviewed"]+=1
                    q.update(review="none",disposition="unreviewed")
            else:
                a["negative_"+q["screen"]]+=1
                q.update(review="comparison",disposition="negative")
            table.writerow(q)
        stream.close()
    assert seen==set(visited)
    summary = []
    fields = sorted({k for a in group.values() for k in a})
    for (m,role,match),a in sorted(group.items()):
        assert a["rises"]==a["unreviewed"]+a["review_screen"]+a["review_individual"]
        assert a["rises"]==sum(v for k,v in a.items() if k.startswith("positive_"))
        assert a["dips"]==sum(v for k,v in a.items() if k.startswith("negative_"))
        summary.append(dict(mission=m,role=role,match=match,**{k:a[k] for k in fields}))
    tmp.replace(source)
    write(folder/"counts.csv",summary)


def main(folder):
    tables = [grouped(folder,k) for k in ("clocks","pixels","flags","shapes")]
    sol = {q["solution"]:q for q in rows(RESULTS/"orbits.csv")}
    data = []
    for r in plans(folder):
        k = r["test"]
        data.append(evaluate(r,*(t[k] for t in tables),sol[r["solution"]]))
    data.sort(key=rank)
    write(folder/"review.csv",data)
    if folder==RESULTS:
        count(folder,data)
    print(len(data),"tests on",len(set(q["number"] for q in data)),"stars",Counter(r["disposition"] for r in data))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--final",action="store_true")
    main(RESULTS if p.parse_args().final else CACHE)
