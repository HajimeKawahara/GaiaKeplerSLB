"""Offline consistency checks using derived tables only."""
from collections import Counter
import csv
import gzip
import math
from pathlib import Path

OUT = Path(__file__).resolve().parents[1]/"results"/"koifp"


def table(name):
    with (OUT/f"{name}.csv").open() as f:
        data = list(csv.DictReader(f))
    assert data and all(None not in r and None not in r.values() for r in data), name
    return data


def check():
    survey = table("survey")
    assert len(survey)==len({r["kic"] for r in survey})==8123
    primary = {r["kic"] for r in survey if r["sample"]=="primary"}
    assert len(primary)==4713
    assert all(int(r["samples"])>0 and int(r["quarters"])>0 for r in survey)
    with gzip.open(OUT/"scores.csv.gz","rt") as f:
        scores = [r for r in csv.DictReader(f) if r["search"]=="all"]
    counts = Counter(r["kic"] for r in scores)
    assert all(counts[r["kic"]]==int(r["clocks"]) for r in survey)
    assert all(r["z"] for r in scores)
    pri = [r for r in scores if r["kic"] in primary]
    assert len(pri)==29132 and sum(r["name"].startswith("K") for r in pri)==4839
    assert sum(r["name"].startswith("INV") for r in pri)==3292
    assert sum(r["sample"]=="history" for r in survey)==470
    assert sum(r["long_orbit"]=="True" for r in survey)==3072
    assert len(table("counterparts"))==5190
    assert {r["kic"] for r in table("controls") if r["found"]=="True"} == {
        "3342467","3835482","6233093","8145411","12254688"}
    folds = table("periodic")
    ranked = [r for r in folds if r["kic"] in primary and r["name"]]
    assert len(ranked)==105 and len({r["kic"] for r in ranked})==60
    assert list(dict.fromkeys(r["kic"] for r in ranked))[:2]==["7190639","3342467"]
    assert math.isclose(float(ranked[0]["period"]),611.561)
    images = {(r["kic"],r["bkjd"]):r for r in table("pixels")}
    events = table("isolated")
    assert len(images)==len(events)==378
    for r in events:
        pix = images[r["kic"],r["bkjd"]]
        assert all(pix[key]==r[key] for key in ("quarter","channel","days"))
    candidates = [r for r in events if r["kic"] in primary]
    assert len(candidates)==179 and len({r["kic"] for r in candidates})==150
    assert sum(images[r["kic"],r["bkjd"]]["corrected_status"]=="measured" for r in candidates)==175
    passed = [r["kic"] for r in candidates if r["pixel_ok"]=="True"]
    assert len(passed)==15 and len(set(passed))==13
    assert set(passed) <= {r["kic"] for r in table("review") if r["role"]=="primary"}
    visits = table("repeats")
    passed = Counter(r["kic"] for r in visits if r["pixel_ok"]=="True" and r["kic"] in primary)
    assert {k for k,n in passed.items() if n>=2}=={"3342467","7190639","4634135","9328641"}
    assert all(float(r["center_ppm"])<0 for r in table("baseline") if r["half"]=="5.3")
    assert sum(r["status"]=="fit" for r in table("positions"))==69
    assert sum(int(r["matched"]) for r in table("crosstalk"))==118
    q = table("quarters")
    assert sum(int(r["retained"]) for r in q)==50360
    assert [r["quarter"] for r in q if r["original_event"]]==["10"]
    best = max((r for r in table("q8_grid") if r["grid_width"]=="True"),key=lambda r:float(r["z"]))
    assert math.isclose(float(best["local_snr"])/float(best["scale"]),float(best["z"]))
    assert 4.30<float(best["z"])<4.31 and float(best["z_without_pulse"])<5
    assert sum(int(r["scale"]) for r in table("q8_geometry") if r["event"]=="published")==0
    assert sum(int(r["scale"]) for r in table("q8_geometry") if r["event"]=="grid_at_four")==1
    q8 = [r for r in table("injections") if r["quarter"]=="8"]
    assert len(q8)==48 and sum(r["old_pass"]=="True" for r in q8)==3
    assert sum(r["new_resolved"]=="True" for r in q8)==46
    assert all(0<float(r["delta"])<1 for r in table("constrained"))
    assert any(r["kic"]=="2161250" and r["pixel_ok"]=="True" and
               abs(float(r["bkjd"])-797.478)<.05 for r in events)
    print("Verified",len(survey),"stars,",len(scores),"archive periods,",len(events),"isolated events")


if __name__=="__main__":
    check()
