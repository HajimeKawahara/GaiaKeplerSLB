"""Offline consistency checks on the published tables. No FITS files are needed."""
from collections import Counter, defaultdict
from pathlib import Path
import csv
import gzip
import math

ROOT = Path(__file__).resolve().parents[1]/"results"
PILOT = {"3342467", "3835482", "6233093", "12254688", "8145411",
         "8622134", "6522276", "1429653", "8112039"}


def read(name):
    if name in ("inverted_cycles", "peers"):
        with gzip.open(ROOT/"rescan"/(name+".csv.gz"), "rt", newline="") as stream:
            return list(csv.DictReader(stream))
    with (ROOT/"rescan"/(name+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def index(items, key="event"):
    out = {r[key]: r for r in items}
    assert len(out) == len(items)
    return out


def coverage():
    stars = index(read("coverage"), "number")
    previous = index(read("../coverage"), "number")
    assert stars.keys() == previous.keys()
    events = index(read("events"))
    counts = Counter((r["number"], r["sign"]) for r in events.values())
    added = Counter((r["number"], r["sign"]) for r in events.values() if not r["old_event"])
    for k, r in stars.items():
        old = previous[k]
        for key in ("source_id", "mission", "match", "role", "checked", "retained", "usable"):
            assert (r[key] or "0") == (old[key] or "0"), (k, key)
        for name, prior, sign in [("up", "rises", "1"), ("down", "dips", "-1")]:
            assert int(r["old_"+name] or 0) == int(old[prior] or 0)
            assert int(r[name]) == counts[k, sign] and int(r["added_"+name]) == added[k, sign]
        assert (r["any_searched"] == "True") == (old["status"] == "searched" or int(r["valid"] or 0) > 0)
    for m, ref in (("Kepler", (15596, 15596, 15596, 976, 1713, 745)), ("K2", (24451, 24303, 24305, 533, 983, 193))):
        g = [x for x in stars.values() if x["mission"] == m]
        assert (len(g), sum(int(x["valid"] or 0)>0 for x in g), sum(x["any_searched"]=="True" for x in g),
                *(sum(int(x[k]) for x in g) for k in ("up", "down", "added_up"))) == ref
    prior = {(x["kic"], float(x["bkjd"])) for x in read("../koifp/isolated") if x["kic"] in stars}
    assert len(prior) == 182
    assert prior == {(x["number"], float(x["bkjd"])) for x in events.values()
                     if x["prior_isolated"] == "True" and x["number"] in stars}
    positives = {k for k, x in events.items() if x["sign"] == "1"}
    pix = index(read("pixels"))
    assert pix.keys() == positives and len(pix) == 1512
    for k in pix:
        assert all(pix[k][f] == events[k][f] for f in ("number", "section", "bkjd", "days", "channel"))
    timings = read("timing")
    assert {r["event"] for r in timings} <= events.keys()
    assert {r["event"] for r in timings if int(r["scale"])} == {
        k for k, v in events.items() if int(v["scale"] or 0)}
    assert {events[r["event"]]["number"] for r in timings if int(r["joint_supported"])} == {"12254688"}
    assert events["2161250-8-n+1"]["old_event"] == "" and events["2161250-8-n+1"]["scale"] == "0"
    assert pix["2161250-8-n+1"]["pixel_ok"] == "True"
    supported = defaultdict(list)
    with gzip.open(ROOT/"signed_peaks.csv.gz", "rt", newline="") as f:
        for r in csv.DictReader(f):
            if r["support"] == "True":
                supported[r["number"], r["section"], r["sign"]].append((float(r["bkjd"]), float(r["duration_days"])))
    for r in events.values():
        overlap = any(abs(c-float(r["bkjd"])) <= .5*max(d, float(r["days"]))
                      for c,d in supported[r["number"], r["section"], r["sign"]])
        assert overlap == (r["support_overlap"] == "True")
    replay = index(read("replay"), "number")
    assert replay.keys() == stars.keys() | PILOT
    pilot = Counter(v["number"] for v in read("../pilot/files"))
    for k, row in replay.items():
        assert row["peaks_match"] == "True"
        assert int(row["files"]) == (int(stars[k]["checked"]) if k in stars else pilot[k])
        folded = k in PILOT or int(stars[k]["usable"] or 0)
        assert row["folds_match"] == ("True" if folded else "")
    return stars, events, positives


def recovery():
    controls = [x for x in read("controls") if x["sign"] == "1" and x["eligible"] == "True"]
    assert len(controls) == 21 and len({x["number"] for x in controls if x["found"] == "True"}) == 5
    assert sum(x["old"] == "True" for x in controls) == 10 and sum(x["found"] == "True" for x in controls) == 15
    assert all(r["found"] == "True" for r in controls if r["old"] == "True")
    comparison = read("comparisons")
    assert len(comparison) == 7 and len({r["number"] for r in comparison}) == 4
    assert sum(r["found"] == "True" for r in comparison) == 4
    assert all(r["isolated"] == "False" for r in comparison)
    assert sum(int(r["rolling"]) for r in comparison if r["number"] == "8622134") == 176
    trials = read("trials")
    assert len(trials) == 15300 and len({r["number"] for r in trials}) == 240
    limits = {(t["mission"], t["sign"]): float(t["threshold"]) for t in read("thresholds")}
    assert len(limits) == 4
    assert all(t["original"] == t["retained"] for t in read("thresholds"))
    groups = defaultdict(list)
    for r in trials:
        assert int(r["union"]) == max(int(r["old"]), int(r["new"]))
        assert int(r["new"]) == max(int(r["native"]), int(r["motion"]))
        assert (float(r["score"]) >= 4) == bool(int(r["new"]))
        assert (float(r["strict_score"]) >= 4) == bool(int(r["strict_new"]))
        assert int(r["new"]) >= int(r["strong"]) >= int(r["isolated"])
        assert int(r["strict_union"]) == max(int(r["strict_old"]), int(r["strict_new"]))
        assert all(int(r["strict_"+key]) <= int(r[key]) for key in ("old", "new", "union"))
        if r["eligible"] == "1":
            groups[r["mission"], r["ppm"], r["width"]].append(r)
    table = {(r["mission"], r["ppm"], r["width"]): r for r in read("injections") if r["cycles"] == "all"}
    for x in read("../injections"):
        if x["cycles"] == "all":
            key = x["mission"], x["ppm"], x["width"]
            assert (x["eligible"], x["found"]) == (table[key]["eligible"], table[key]["old"])
    for key, rows in groups.items():
        t = table[key]
        assert int(t["eligible"]) == len(rows)
        valid = [r for r in rows if r["base"] == r["old_base"] == "0"]
        assert int(t["clean"]) == len(valid)
        for tag in ("old", "new", "union", "strong", "isolated", "strict_old", "strict_new", "strict_union"):
            assert sum(int(r[tag]) for r in valid) == int(t["clean_"+tag])
    for r in read("gain"):
        part = [v for key, v in table.items() if key[:2] == (r["mission"], r["ppm"])]
        prefix = "clean_strict_" if r["rule"] == "strict" else "clean_"
        for src, dest in (("old", "old"), ("union", "combined"), ("new", "morphology")):
            assert int(r[dest]) == sum(int(x[prefix+src]) for x in part)
        valid = [v for key, g in groups.items() if key[:2] == (r["mission"], r["ppm"])
                 for v in g if v["base"] == v["old_base"] == "0"]
        if r["rule"] == "initial":
            for key in ("supported", "isolated"):
                assert int(r[key]) == sum(int(v[key]) for v in valid)
            assert int(r["added_to_raw"]) == sum(v["old"] < v["isolated"] for v in valid)
            extra = sum(v["supported"] < v["isolated"] for v in valid)
            assert int(r["supported_or_isolated"]) == int(r["supported"]) + extra
            assert math.isclose(100*extra/len(valid), float(r["support_gain_pp"]))
            assert float(r["support_lower_pp"]) <= float(r["support_gain_pp"]) <= float(r["support_upper_pp"])
        for label, sign in (("", None), ("up_", "1"), ("down_", "-1")):
            total = int(r["combined"])
            if sign:
                tag = "strict_score" if r["rule"] == "strict" else "score"
                total = sum(float(v[tag]) >= limits[r["mission"], sign] for v in valid)
                assert total == int(r[label+"matched"])
            gain = 100*(total-int(r["old"]))/int(r["clean"])
            assert math.isclose(gain, float(r[label+"gain_pp"]))
            assert float(r[label+"lower_pp"]) <= gain <= float(r[label+"upper_pp"])


def archive(stars):
    trials = read("archive")
    def identity(x):
        return x["number"], x["catalog"], x["name"], x["mode"], x["fixed"], x["period"]
    assert len(trials) == 33464
    assert Counter(identity(x) for x in trials if x["sign"] == "1") == Counter(
        identity(x) for x in trials if x["sign"] == "-1")
    k2 = read("k2_periods")
    assert Counter(x["status"] for x in k2) == {"measured": 200, "missing period": 4, "no curve": 2}
    assert Counter((x["number"], x["name"], mode) for x in k2 if x["status"] == "measured"
                   for mode in x["modes"].split()) == Counter(
        (x["number"], x["name"], x["mode"]) for x in trials if x["catalog"] == "k2pandc" and x["sign"] == "1")
    fp = {x["number"] for x in k2 if x["disposition"] in ("FALSE POSITIVE", "REFUTED")}
    extra = index(read("k2fp_hosts"), "number")
    assert len(fp) == 43 and len(extra) == 207 and extra.keys().isdisjoint(stars)
    assert sum(x["status"] == "searched" for x in extra.values()) == 205
    pc = index(read("invpc_records"), "number")
    assert len(pc) == 95 and len(pc.keys() & stars.keys()) == 12
    inv = index(read("invpc_hosts"), "number")
    assert inv.keys() == pc.keys() - stars.keys() and all(r["status"] == "searched" for r in inv.values())
    source = index(read("invpc_counterparts"), "number")
    assert source.keys() == pc.keys()
    al = index(read("invpc_gaia"))
    for k, r in pc.items():
        assert (r["census"] == "True") == (k in stars)
        a = al[r["name"]]
        assert (a["source_id"], a["period"], a["bkjd"]) == (source[k]["source_id"], r["period"], r["epoch"])
    assert all(float(x["gain"]) > -1e-5 for x in al.values() if x["status"] == "measured")
    rv = index(read("invpc_rv_sources"), "source_id")
    assert rv.keys() == {x["source_id"] for x in source.values()}
    for r in al.values():
        if r["status"] == "measured":
            s = rv[r["source_id"]]
            assert r["rv_sha"] == s["sha256"] and r["valid_rv"] == s["valid"]
            assert bool(r["signed_K"]) == (int(s["valid"]) >= 5)
        else:
            assert r["status"] == "uncertain match"
    assert sum(a["status"] == "measured" for a in al.values()) == 97
    assert sum(int(a["valid"]) for a in rv.values()) == 1522
    assert 38 < float(al[pc["9632829"]["name"]]["gain"]) < 39
    mass_profiles(al[pc["9632829"]["name"]])
    timed = read("invpc_visits")
    assert Counter(r["status"] for r in timed) == {"TESS":90, "Gaia G":2, "off_silicon":1}
    assert {r["sector"] for r in timed if r["status"] == "off_silicon"} == {"74"}
    for k in ("009632829-01", "9632829-F5"):
        tests = [r for r in timed if r["event"] == k and r["status"] == "TESS"]
        assert Counter(r["half"] for r in tests) == {"0.62":15, "0.9":15, "1.5":15}
        assert len({r["sector"] for r in tests}) == 11 and len({r["cycle"] for r in tests}) == 15
        for r in tests:
            assert math.isclose(float(r["bkjd"]), float(al[k]["bkjd"])+int(r["cycle"])*float(al[k]["period"]))
            assert int(r["controls"]) > 200 and min(float(r[f]) for f in ("error_ppm","scatter")) > 0
    spec = read("invpc_spectra")
    assert {(s["number"],s["strict"]) for s in spec} == {
        (k, f) for k in ("9632829", "10782875") for f in ("False", "True")}
    for s in spec:
        assert float(s["max_log_ratio"]) >= 0
        if s["number"] == "9632829":
            assert float(s["min_drop"]) > 0 and float(s["log_at_59"]) > 20
        else:
            assert float(s["max_drop"]) < 0
    assert all(float(r["lower_delta"]) > 100 for r in read("invpc_single"))
    assert len(read("invpc_single")) == 41
    example = read("invpc_example")
    assert Counter((r["floor"], r["velocities"]) for r in example) == Counter(
        (floor, n) for floor in ("0.0", "0.08") for n in ("37", "39"))
    for r in example:
        assert r["event"] == "10547494-10-n+2" and float(r["al_delta"]) < 0
        assert 8 < float(r["hours"]) < 9 and 0 < float(r["rv_delta"]) < 3 and float(r["flux"]) > 9
    assert all(v["pulse_ok"] == v["tide_ok"] == "True" for v in read("invpc_tides"))
    assert Counter(x["event"] for x in read("invpc_centered")) == Counter(
        {r["event"]: 2 for r in read("invpc_pixels") if r["pixel_ok"] == "True"})
    for tag, group, files, up, down, n, passed in (
            ("k2fp", extra, 304, 2, 10, 1040, 0), ("invpc", inv, 1189, 3, 7, 432, 12)):
        products = read(tag+"_files")
        assert len(products) == files
        assert Counter(r["number"] for r in products) == Counter({k: int(r["files"]) for k, r in group.items()})
        signals = read(tag+"_events")
        assert Counter(x["sign"] for x in signals) == {"1": up, "-1": down}
        tests = read(tag+"_periods")
        catalog = [r for r in tests if r["method"] == "archive"]
        assert len(catalog) == n
        assert Counter(identity(r) for r in catalog if r["sign"] == "1") == Counter(
            identity(r) for r in catalog if r["sign"] == "-1")
        if tag == "invpc":
            assert len(al) == 99
            for k, r in pc.items():
                found = [v for v in (trials if k in stars else catalog)
                         if v["name"] == r["name"] and v["catalog"] == "INV"]
                assert len(found) == 4 and all(v["period"] == r["period"] for v in found)
        sel = index([r for r in tests if r["selected"] == "True"], "clock")
        cycles = read(tag+"_cycles")
        counts = Counter(r["clock"] for r in cycles)
        clear = Counter(r["clock"] for r in cycles if r["clear"] == "True")
        assert counts.keys() <= sel.keys()
        assert all((counts[k], clear[k]) == (int(r["checked"]), int(r["clear"])) for k, r in sel.items())
        rises = [r for r in sel.values() if r["sign"] == "1"]
        assert sum(r["method"] == "archive" for r in rises) == passed
        assert len(rises) == (3 if tag == "k2fp" else 16)
        expect = {r["clock"]: min(6, clear[r["clock"]]) for r in rises if clear[r["clock"]] >= 2}
        assert index(read(tag+"_aliases"), "clock").keys() == expect.keys()
        images = index(read(tag+"_pixels"))
        expect.update({r["event"]: 1 for r in signals if r["sign"] == "1"})
        assert Counter(k.split("/")[0] for k in images) == expect
        assert sum(r["pixel_ok"] == "True" for r in images.values()) == (0 if tag == "k2fp" else 3)


def mass_profiles(ref):
    groups = defaultdict(list)
    for r in read("invpc_mass"):
        assert r["event"] == ref["event"]
        groups[r["test"], r["model"]].append(r)
        assert math.isclose(float(r["total"]), sum(float(r[k]) for k in ("flux", "position", "velocity")))
        assert float(r["flux"]) <= float(r["flux_best"])+1.e-6
        a1 = float(r["axis_au"])
        a = a1*(1+float(r["primary"])/float(r["mass"]))
        ci = float(r["impact"])*float(r["radius"])*.004650467260962157/a
        speed = math.tau*1731.4568368055554*a1*math.sqrt(1-ci*ci)/float(ref["period"])
        assert math.isclose(float(r["K"]), speed)
    assert len(groups) == 26
    for (case, model), records in groups.items():
        scale = 2 if case == "fine" else 1
        end = {"cold_wd":56, "point":100}[model]
        assert [float(r["mass"]) for r in records] == [j/(40*scale) for j in range(20*scale, end*scale+1)]
        if case == "standard":
            assert records[0]["visits"] == "50"
            for key in ("total", "flux_best"):
                a, b = (max(items, key=lambda r: float(r[key])) for items in (records, groups["fine", model]))
                assert abs(float(a["mass"])-float(b["mass"])) <= .026
                assert abs(float(a[key])-float(b[key])) < .03
    parity = read("invpc_parity")
    assert Counter((v["test"], v["place"]) for v in parity) == Counter(
        (t, p) for t in ("standard", "sap", "rolling", "longer") for p in ("pulse", "half", "late"))
    for row in parity:
        assert int(row["visits"]) == int(row["even"])+int(row["odd"])
        assert math.isclose(float(row["difference_ppm"]), float(row["odd_ppm"])-float(row["even_ppm"]))
        if row["place"] == "pulse":
            assert row["visits"] == groups[row["test"], "cold_wd"][0]["visits"]
            assert 0 < float(row["difference_ppm"]) < 2.1*float(row["difference_err"])


def margin(stars):
    data = read("margin")
    assert len(data) == 2895
    for r in data:
        assert abs(float(r["residual"])) <= .5*float(r["days"])
        assert (r["isolated"] == "True") == (not r["failed"])
        assert (r["follow"] == "True") == (r["sign"] == "1" and
                (len(r["failed"].split()) == 1 or int(r["joint"]) > 1))
    shifts = read("margin_shifts")
    assert len({(v["mission"], v["sign"], v["rule"], v["shift"]) for v in shifts}) == len(shifts) == 128
    for v in shifts:
        assert len(set(v["targets"].split())) == int(v["stars"])
        if float(v["shift"]) == 0:
            expected = {r["number"] for r in data if r["number"] not in PILOT and r["sign"] == v["sign"]
                        and stars[r["number"]]["mission"] == v["mission"] and
                        (int(r["joint"]) > 1 if v["rule"] == "multiple" else len(r["failed"].split()) == 1)}
            assert expected == set(v["targets"].split())
    selected = [r for r in data if r["follow"] == "True"]
    keys = {x["event"] for x in selected}
    assert len(keys) == 134 and len({x["number"] for x in selected}) == 67
    assert index(read("margin_pixels")).keys() == keys
    assert sum(v["pixel_ok"] == "True" for v in read("margin_pixels")) == 12
    assert Counter((x["event"], x["solution"], x["draw"]) for x in read("margin_returns")) == Counter(
        (x["event"], x["solution"], x["draw"]) for x in selected)
    assert Counter((x["event"], x["band"]) for x in read("margin_noise")) == Counter(
        (k, b) for k in keys if int(k.split("-")[0]) < 100000000 for b in ("pdc", "sap"))
    assert all(v["converged"] != "False" for v in read("margin_noise"))
    sources = index(read("margin_rv_sources"), "source_id")
    assert sources.keys() == {stars[r["number"]]["source_id"] for r in selected}
    base = index([x for x in read("margin_epoch") if x["floor"] != "0.08"])
    assert base.keys() == keys
    spec = index(read("margin_sb1"))
    sb = {r["number"] for r in read("../orbits") if r["kind"] in ("SB1", "AstroSpectroSB1")}
    assert spec.keys() == {k for k in keys if base[k]["number"] in sb}
    for r in read("margin_epoch")+list(spec.values()):
        assert (r["rv_sha"], r["valid_rv"]) == (sources[r["source_id"]]["sha256"], sources[r["source_id"]]["valid"])
        if r["delta"]:
            assert r["converged"] == "True"
            assert math.isclose(float(r["delta"]), float(r["locked_chi"])-float(r["free_chi"]), abs_tol=1e-7)


def repeats(stars, events, positives):
    folds = index(read("folds"), "number")
    assert folds.keys() == PILOT | {k for k, r in stars.items() if int(r["usable"] or 0)}
    counts = {}
    for prefix, sign in (("", "1"), ("inverted_", "-1")):
        f = index(read(prefix+"folds"), "number")
        assert f.keys() == folds.keys()
        p = index(read(prefix+"periodic"), "clock")
        assert all(r["sign"] == sign for r in p.values())
        archive = Counter(r["number"] for r in read("archive") if r["sign"] == sign and r["selected"] == "True")
        assert archive == Counter(r["number"] for r in p.values() if r["method"] == "archive")
        assert all(int(r["archive_selected"]) == archive[k] for k, r in f.items())
        sel = Counter(v["number"] for v in p.values())
        assert all(sel[k] == int(v["selected"]) for k, v in f.items())
        cycles = read(prefix+"cycles")
        n = Counter(v["clock"] for v in cycles)
        clear = Counter(v["clock"] for v in cycles if v["clear"] == "True")
        assert n.keys() <= p.keys()
        for key, r in p.items():
            assert n[key] == int(r["checked"]) and clear[key] == int(r["clear"])
            assert bool(int(r["matching"] or 0)) == ("0" in r["shift_bins"].split())
            if r["shift_bins"]:
                assert clear[key] >= 2
        for r in read("repeat_shifts"):
            if r["sign"] == sign:
                shift = str(round(float(r["shift"])*16))
                subset = {x["number"] for x in p.values() if x["number"] not in PILOT
                          and stars[x["number"]]["mission"] == r["mission"] and shift in x["shift_bins"].split()}
                assert subset == set(r["targets"].split()) and len(subset) == int(r["stars"])
        if sign == "1":
            assert any(x["number"] == "3342467" and clear[k] >= 12 and abs(float(x["period"])-88.18) < .01
                       for k, x in p.items())
            counts = {k: min(6, clear[k]) for k in p if clear[k] >= 2}
            selected = {k for k in counts if p[k]["consistent_period"] == "True"}
    visits = index(read("repeat_images"))
    assert len(visits) == 2464 and len(counts) == 1069
    assert Counter(k.split("/")[0] for k in visits) == counts
    assert index(read("aliases"), "clock").keys() == counts.keys()
    dips = index(read("eclipses"), "clock")
    assert dips.keys() == {r["clock"] for f in ("periodic", "invpc_periods", "k2fp_periods")
                           for r in read(f) if r["sign"] == "1" and r["clock"] and int(r["clear"]) >= 3}
    for r in dips.values():
        assert 0 < int(r["tested"]) < int(r["phases"]) <= 4096
        assert int(r["low_n"]) >= max(3, .7*int(r["rise_n"]))
        assert all(int(r[key+"_coherent"] or 0) <= int(r[key+"_n"]) for key in ("rise", "half", "low"))
    control = dips["3342467-P1"]
    assert .508 < float(control["low_phase"]) < .511
    assert min(float(control[key]) for key in ("rise_ppm", "rise_sap")) > 700
    assert max(float(control[key]) for key in ("low_ppm", "low_sap", "low_even", "low_odd")) < -800
    assert abs(float(dips["9632829-F2"]["half_ppm"])) < 20
    assert dips["5768927-P1"]["low_coherent"] == dips["5768927-P1"]["low_n"] == "186"
    masks = read("transit_masks")
    assert len(masks) == len({(v["event"], v["cycle"]) for v in masks}) == 3222
    assert len({v["event"] for v in masks}) == 127 and len({v["number"] for v in masks}) == 67
    for v in masks:
        assert 0 <= int(v["central_removed"]) <= int(v["removed"])
        assert not v["masked"] or v["original"]
        if not int(v["removed"]):
            assert all(v["original"+s] == v["masked"+s] for s in ("", "_sap"))
    for key, n in (("7190639-P1", 3), ("3342467-P1", 15)):
        visits_at_key = [v for v in masks if v["event"] == key]
        assert len(visits_at_key) == n and all(v["removed"] == "0" for v in visits_at_key)
    assert index(read("background")).keys() == positives | visits.keys()
    assert index(read("coincidence")).keys() == events.keys() | visits.keys()
    season = index(read("seasons"))
    assert season.keys() == {k for k, r in events.items() if r["mission"] == "Kepler"} | index(read("invpc_events")).keys()
    for k, r in season.items():
        if k in events:
            assert r["channel"] == events[k]["channel"]
        assert 0 <= int(r["same_centers"]) <= int(r["centers"])
        for prefix in ("", "sap_"):
            if r[prefix+"event_ppm"]:
                assert float(r[prefix+"event_ppm"]) <= float(r[prefix+"mean_ppm"])+1.e-8
            for key in ("up", "down"):
                name = prefix+key
                assert 0 <= int(r[name+"_same"]) <= int(r[name]) <= 20
    assert season["10547494-10-n+2"]["up_quarters"] == "6 10 14"
    stamps = read("invpc_channel")
    assert Counter(x["section"] for x in stamps) == {"2":3, "6":3, "10":3, "14":3}
    for r in stamps:
        if r["section"] != "2":
            assert (int(r["column"]), int(r["row"])) == (471, 566)
            assert float(r["fraction"]) > .5
    ledger = index(read("review"))
    assert ledger.keys() == positives | counts.keys()
    cases = index(read("cases"))
    extra = {r.get("event") or r.get("clock") for tag in
             ("periodic","rolling_events","rolling_periods","margin","invpc_events","invpc_periods","k2fp_periods") for r in read(tag)}
    assert "" not in cases and cases.keys() <= ledger.keys() | extra
    assert all(r["reason"] and r["disposition"] for r in cases.values())
    assert {k for k, r in cases.items() if r["disposition"] == "candidate"} == {
        "2161250-8-n+1", "5015667-8-n+1", "4751561-9-n+1", "7190639-P1"}
    prf = index(read("prf"))
    assert prf.keys() == {x["event"] for x in read("pixels") if x["number"] in stars and
        stars[x["number"]]["mission"] == "Kepler" and x["corrected_status"] == "measured"
        and max(float(x[key] or 0) for key in ("profile_z","corrected_profile_z")) >= 3}
    for k, r in prf.items():
        passed = float(r["fixed_ppm"]) > 0 and float(r["offset"]) <= float(r["injection_95"])
        assert str(passed) == ledger[k]["inside_prf95"] and r["source_id"] == ledger[k]["source_id"]
    contrast = index(read("concentration"))
    assert contrast.keys() == prf.keys()
    for k, r in contrast.items():
        assert 0 <= int(r["as_high"]) <= int(r["trials"]) == int(prf[k]["injections"])
        gain = max(0., float(r["peak_z"]))**2-max(0., float(r["target_z"]))**2
        assert math.isclose(float(r["delta"]), gain, abs_tol=1.e-6)
    for k in ("2161250-8-n+1", "5015667-8-n+1", "4751561-9-n+1", "7190639-8-n+1"):
        assert float(contrast[k]["others_z"]) > 7 and float(contrast[k]["delta"]) < 0
    focus = {k for k in positives if ledger[k]["scaled"] == "True" or ledger[k]["relaxed"] == "True"
             or int(ledger[k]["alternate_draws"] or 0)}
    assert len(focus) == 66
    selected.update(k for k in counts if int(ledger[k]["centered"]))
    assert index(read("locked"), "clock").keys() == selected
    assert {r["event"] for r in read("epoch")} == {k for k in positives if ledger[k]["source_id"]}
    k2 = {k for k in positives if ledger[k]["mission"] == "K2"}
    k2.update(k for k, v in visits.items() if stars[v["number"]]["mission"] == "K2")
    channel = index(read("channel"))
    assert channel.keys() == positives | k2
    peers = defaultdict(list)
    for row in read("peers"):
        assert row["number"] != row["other"]
        peers[row["event"]].append(float(row["z"]))
    for k, r in channel.items():
        assert int(r["measured"]) == len(peers[k])
        assert int(r["up"] or 0) == sum(z >= 4 for z in peers[k])
        assert int(r["down"] or 0) == sum(z <= -4 for z in peers[k])
    assert index(read("halo")).keys() == k2
    methods = defaultdict(set)
    for r in read("alternate"):
        assert r["status"] in ("measured", "gap", "not_listed") and bool(r["z"]) == (r["status"] == "measured")
        methods[r["test"]].add((r["method"], r["aperture"]))
    assert methods.keys() == k2 and len(read("alternate")) == sum(map(len, methods.values()))
    for v in methods.values():
        assert {("sap", ""), ("pdc", "")} <= v
        assert {j for k,j in v if k == "everest"} in ({"1"}, {""})
        assert {j for k,j in v if k == "k2sff"} in ({str(i) for i in range(1, 22)}, {""})
    selected_flux = defaultdict(dict)
    for r in read("alternate"):
        if r["z"] and (r["method"] != "k2sff" or r["extension"] == "BESTAPER"):
            selected_flux[r["test"]][r["method"]] = float(r["z"])
    four = {k for k,v in selected_flux.items() if len(v) == 4}
    assert Counter("/" in k for k in four) == {False: 369, True: 165}
    strong = {k for k in four if min(selected_flux[k].values()) >= 3}
    assert Counter("/" in k for k in strong) == {False: 25, True: 3}
    assert {k for k in strong if int(ledger[k.split("/")[0]]["centered"])} == {"211938625-16-n+13"}
    centers = index(read("k2_context"))
    assert centers.keys() == {k for k in k2 if "/" not in k and int(ledger[k]["centered"])}
    assert all(int(v["native_inside"]) >= int(v["motion_inside"]) for v in centers.values())
    short = defaultdict(list)
    for v in read("short_tracks"):
        if v["inside"] == "True":
            short[v["event"]].append(v)
    short_ones = {k for k in centers if float(ledger[k]["days"]) < .2}
    durations = {v["event"]:float(v["days"]) for t in ("pixels","repeat_images") for v in read(t)}
    assert short.keys() == short_ones | {k for k in strong if durations[k] < .2 or max(selected_flux[k].values()) >= 25}
    assert len(short["201449820-102-m+1"]) == len(short["246420312-12-n+2"]) == 6
    assert len(short["211938625-16-n+13"]) == 7
    assert max(float(v["offset"]) for v in short["201449820-102-m+1"]) < .14
    assert min(float(v["offset"]) for v in short["246420312-12-n+2"]) > 1.5
    cross = read("crosstalk")
    assert len(cross) == 21 and all(int(x["checksum"]) == 0 for x in cross)
    q9 = index([x for x in cross if x["section"] == "9" and x["donor"] in ("49","50")])
    a, b = q9["4751561-9-n+1"], q9["5545740-9-n+1"]
    assert math.dist(*(tuple(float(x[key]) for key in ("column","row")) for x in (a,b))) > 44
    assert a["sha256"] == b["sha256"] and a["donor"] == b["channel"] and b["donor"] == a["channel"]
    assert float(b["coefficient"])*float(a["excess_e_s"]) < .001*float(b["excess_e_s"])
    gaps = read("q9")
    assert Counter((r["event"],r["mask_each_side"]) for r in gaps) == Counter(
        (k, mask) for k in q9 for mask in ("0","6"))
    assert all(r["flags"] == "32800" and r["cadence"] == "37734" for r in gaps)
    for k in q9:
        x, y = [r for r in gaps if r["event"] == k]
        assert int(y["n"]) < int(x["n"]) and .9 < float(y["sap"])/float(x["sap"]) < 1.1
    controls = read("detector")
    assert len(controls) == 19
    assert all(int(r["pdc_over4"]) == 0 and int(r["sap_over4"]) == 0
               for r in controls if r["number"] in ("4751561","5545740"))
    assert {(r["quarter"],r["allow"]) for r in read("flagged")} == {
        (q, mask) for q in ("5","11","14") for mask in ("0","128")}


def campaign9(stars):
    missing = [r for r in read("k2fp_hosts") if r["status"] == "not listed"]
    assert [r["number"] for r in missing] == ["207517400"]
    c0 = read("c0_search")
    assert Counter((x["sign"],x["correction"]) for x in c0) == Counter(
        (s,c) for s in ("1","-1") for c in ("standard","spatial"))
    for r in c0:
        assert r["number"] == "207517400" and r["host"] == "202136151"
        assert int(r["samples"]) >= int(r["kept"]) > 0 and len(r["sha256"]) == 64
        assert float(r["primary_px"]) < .05 < float(r["neighbor_px"]) < float(r["host_px"])
        assert all(int(r[k]) == 0 for k in ("isolated","archive","passed"))
    cycles = [r for r in read("c0_visits") if r["correction"] == "spatial" and r["measured"] == "True"]
    assert len(cycles) == 5 and all(float(r["z"]) < -5 and float(r["sap_z"]) < -4 for r in cycles)
    assert any(r["sign"] == "-1" and r["method"] == "blind" and abs(float(r["period"])-6.3878)<.001
               for r in read("c0_periods"))
    products = read("c9_files")
    patch = {k for k,s in stars.items() if s["old_status"]=="not_listed"}
    ids = {x["number"] for x in products}
    assert len(patch) == 27 and patch < ids <= stars.keys() and len(ids) == 28
    assert Counter((r["number"],r["section"]) for r in products) == Counter(
        (k,q) for k in ids for q in ("91","92"))
    for v in products:
        assert len(v["sha256"]) == 64 and int(v["samples"]) >= int(v["corrected"]) >= 0
        assert 6 < int(v["small"]) < int(v["large"])
    tests = read("c9_search")
    assert Counter((r["number"],r["sign"]) for r in tests) == Counter(
        (k,s) for k in ids for s in ("1","-1"))
    events = index(read("c9_events"))
    for v in tests:
        assert int(v["valid"]) > 0 and int(v["passed"]) == 0
        assert int(v["isolated"]) == sum(r["number"] == v["number"] and r["sign"] == v["sign"]
                                         for r in events.values())
    assert Counter(r["sign"] for r in events.values()) == {"1":4,"-1":3}
    assert not any(int(r.get("pass_draws") or 0) for r in events.values())
    assert not any(int(r["repeated"] or 0) for r in read("c9_draws"))


def extended(stars):
    files, signals, repeats = map(read, ("rolling_files","rolling_events","rolling_periods"))
    assert len(files)==4806 and len({r["number"] for r in files})==2788
    for r in files:
        assert 2*int(r["clean"]) < int(r["finite"]) or stars[r["number"]]["any_searched"]=="False"
        n = int(r["clean"])+int(r["added"])
        assert int(r["after"]) <= n <= int(r["finite"])
    assert Counter(r["sign"] for r in signals) == {"1":66,"-1":112}
    assert all(int(r["flagged"])>0 for r in signals)
    assert Counter(r["sign"] for r in repeats) == {"1":31,"-1":92}
    clocks = index(repeats, "clock")
    cycles = read("rolling_cycles")
    assert Counter(v["clock"] for v in cycles)=={k:int(v["checked"]) for k,v in clocks.items()}
    assert all(int(r["flagged"])>0 for r in repeats)
    ids = {r["event"] for r in signals if r["sign"]=="1"}
    fold = {k for k,v in clocks.items() if v["sign"]=="1" and int(v["clear"])>=2}
    windows = ids | {r["clock"]+"/"+r["cycle"] for r in cycles if r["clock"] in fold
                     and int(r["flagged"]) and r["clear"]=="True"}
    assert index(read("rolling_peers")).keys()==index(read("rolling_pixels")).keys()==windows
    fp = read("rolling_fp")
    assert len(fp)==12 and not any(r["sign"]=="1" and r["selected"]=="True" for r in fp)
    alt = read("alternate_search")
    assert len(alt)==4 and all(int(r["valid"])>0 and int(r["isolated"])==int(r["passed"])==0 for r in alt)
    restored = index(read("k2_extension"), "number")
    assert restored.keys()=={k for k,v in stars.items() if not int(v["valid"] or 0)}
    assert all(stars[k]["source_id"]==r["source_id"] and int(r["valid"])>0 for k,r in restored.items())
    assert Counter(r["method"] for r in restored.values())=={
        "rolling band":120, "Campaign 9 pixels":27, "K2SFF and SAP":1}
    extra = ids | fold | {r["event"] for r in read("c9_events") if r["sign"]=="1"}
    sources = index(read("extra_rv_sources"), "source_id")
    a = read("extra_epoch")
    assert Counter(r["clock"] or r["event"] for r in a if r["floor"]!="0.08")==Counter(extra)
    for r in a+read("extra_sb1"):
        assert r["source_id"]==stars[r["number"]]["source_id"]
        assert r["rv_sha"]==sources[r["source_id"]]["sha256"]
        if r["delta"]:
            assert r["converged"]=="True"
            assert math.isclose(float(r["delta"]),float(r["locked_chi"])-float(r["free_chi"]),abs_tol=1e-7)
    missing = {r["number"] for r in a if r["status"] == "tested" and not r["primary"]}
    assert missing == {"225330052", "227420856"}
    assert all(r["expected_K"] and not r["companion_mass_msun"] for r in a if r["number"] in missing)
    times = {r["clock"]: r["shape_center"] for r in read("periodic")}
    times.update({r["event"]:r["bkjd"] for r in read("rolling_events")})
    checks = read("sector75")
    assert Counter(r["event"] for r in checks) == {"9654385-P2":5, "R8677016-3-n+7":6}
    for r in checks:
        assert math.isclose(float(r["bkjd"]), float(times[r["event"]])+float(r["period"])*int(r["cycle"]))
        assert int(r["controls"]) > 200 and float(r["ppm"]) < 2*float(r["scatter"])


def stack():
    clocks = index(read("periodic"), "clock")
    for tag in ("invpc_", "k2fp_"):
        clocks.update(index([r for r in read(tag+"periods") if r["selected"] == "True" and r["sign"] == "1"], "clock"))
    expected = {(r["clock"], r["cycle"]): r for tag in ("", "invpc_", "k2fp_")
                for r in read(tag+"cycles") if r["clock"] in clocks}
    visits = read("stack_visits")
    assert len(visits) == len(expected) == 9133
    assert {(r["clock"], r["cycle"]) for r in visits} == expected.keys()
    by_clock = defaultdict(list)
    for r in visits:
        key = r["clock"]
        v = expected[key, r["cycle"]]
        assert all(r[k] == v[k] for k in ("section", "bkjd", "clear"))
        assert r["number"] == clocks[key]["number"] and r["days"] == clocks[key]["shape_duration"]
        assert len(r["sha256"]) == 64
        if r["status"] == "measured":
            by_clock[key].append(r)
    summary = index(read("stack"), "clock")
    assert summary.keys() == clocks.keys()
    passed = set()
    for key, r in summary.items():
        group = by_clock[key]
        assert int(r["measured"]) == len(group) and r["covered"] == clocks[key]["checked"]
        assert int(r["clear"]) == sum(v["clear"] == "True" for v in group)
        if group:
            weights = [float(v["sum_err"])**-2 for v in group]
            mean = sum(w*float(v["sum_ppm"]) for w,v in zip(weights,group))/sum(weights)
            assert math.isclose(mean, float(r["sum_ppm"]), abs_tol=1e-7)
            assert bool(r["arcsec"]) == (mean > 0)
            if (len(group) >= 2 and min(float(r[k]) for k in ("profile_z","sum_z")) > 4
                    and float(r["wide_z"]) > 2 and float(r["omit_z"]) >= 3 and float(r["arcsec"]) <= float(r["q95"])):
                passed.add(key)
    assert len(passed) == 131 and len({summary[k]["number"] for k in passed}) == 92
    outside = {summary[k]["number"] for k in passed if "F" in k}
    checks = read("invpc_coverage")
    assert Counter((x["number"], x["mask"]) for x in checks) == Counter(
        (k, m) for k in outside for m in ("original","rolling"))
    assert all(int(x["positive"]) <= int(x["measured"]) <= int(x["sampled"]) <= int(x["cycles"]) for x in checks)
    extra = {k for k in passed if "F" not in k} - index(read("locked"), "clock").keys()
    assert index(read("stack_aliases"),"clock").keys() == extra
    fitted = index(read("stack_epoch"), "clock")
    assert fitted.keys() == extra and len(extra) == 25
    sources = index(read("stack_rv_sources"), "source_id")
    assert sources.keys() == {r["source_id"] for r in fitted.values()}
    for v in list(fitted.values()) + read("stack_sb1"):
        key = v.get("clock") or v["event"]
        assert key in extra and v["rv_sha"] == sources[v["source_id"]]["sha256"]
        if v["delta"]:
            assert v["converged"] == "True"
            assert math.isclose(float(v["delta"]), float(v["locked_chi"])-float(v["free_chi"]), abs_tol=1e-7)
    more = read("additional")
    two = {v["clock"] for v in more}
    assert two - {"8249933-P1"} <= passed
    assert Counter((v["clock"],v["floor"],v["inner_mass"]) for v in more) == Counter(
        (k,f,m) for k in two for f in ("0.0","0.08") for m in ("0.0","0.2","0.4","free axis"))
    assert all(v["converged"] == "True" and bool(v["inner_K"]) == (int(v["valid_rv"]) >= 6) for v in more)


def spectroscopic_sky(base, spec, ledger):
    only = {k for k, r in base.items() if r["status"] == "SB1 only"}
    positions = read("sb1_sky")
    assert len(only) == 157 and len({r["source_id"] for r in positions}) == 134
    assert Counter((v["event"], v["floor"]) for v in positions) == Counter(
        (k, s) for k in only for s in ("0.0", "0.08"))
    stars = {v["source_id"]: v for v in positions}
    assert [sum(int(v[h]) for v in stars.values()) for h in ("transits", "ccds")] == [9910, 87058]
    interior = []
    for v in positions:
        r = spec[v["event"]]
        if v["floor"] == "0.0":
            row = ledger[v["event"]]
            assert row["sb1_joint_delta"] == v["joint_delta"] and row["sb1_joint_K"] == v["joint_kms"]
            assert row["sb1_joint_boundary"] == str("True" in (v["locked_bound"], v["free_bound"]))
            assert row["sb1_joint_outside"] == v["outside"]
            if row["sb1_joint_boundary"] == row["sb1_joint_outside"] == "False":
                interior.append(row)
        assert v["source_id"] == r["source_id"] and len(v["al_sha"]) == 64
        assert 4*int(v["transits"]) <= int(v["ccds"]) <= 9*int(v["transits"])
        p, k, e = (float(r["locked_"+x]) for x in ("P", "K", "e"))
        axis = p*k*math.sqrt(1-e*e)/(math.tau*1731.4568368055554)
        assert math.isclose(axis, float(v["dark_au"]))
        assert math.isclose(axis*float(v["dark_px"]), float(v["dark_mas"]))
        assert float(v["tilted_chi"]) <= float(v["free_chi"])+1.e-6 <= float(v["null_chi"])+2.e-6
        assert float(v["major_mas"]) >= float(v["minor_mas"]) >= 0
        assert math.isclose(float(v["delta"]), float(v["dark_chi"])-float(v["free_chi"]), abs_tol=1.e-7)
        assert float(v["delta"]) > -1.e-6 and v["joint_converged"] == "True"
        assert math.isclose(float(v["joint_delta"]), float(v["locked_joint"])-float(v["free_joint"]), abs_tol=1.e-7)
        assert v["outside"] == "True" or float(v["joint_delta"]) >= -1.e-5
        for sky, chi in (("free", "free_joint"), ("joint", "locked_joint")):
            assert math.isclose(float(v[chi]), float(v[sky+"_al"])+float(v[sky+"_velocity"]))
    low = [r for r in interior if float(r["sb1_joint_K"]) > 0
           and max(float(r["sb1_joint_delta"]), float(r["sb1_delta"])) < 20]
    assert len(interior) == 87 and len(low) == 8
    assert all(float(r["ppm"]) > 3*float(spec[r["event"]]["uniform_point_ppm"]) for r in low)
    checks = index(read("sb1_followup"))
    assert len(checks) == 6 and checks.keys() <= only
    for r in checks.values():
        assert float(spec[r["event"]]["delta"]) < 20
        assert .1 <= float(r["height_ratio"]) <= 3 and .18 <= float(r["width_ratio"]) <= 3
        if r["measured"]:
            assert int(r["minimum"]) <= int(r["measured"]) <= int(r["maximum"])
            assert min(float(r["median_pdc"]), float(r["median_sap"])) <= float(r["best_weaker_median"])
        assert bool(r["field_sha"]) == (int(r["number"]) < 100000000)


def orbit_checks():
    ledger = index(read("review"))
    known = defaultdict(set)
    rv = set()
    for r in read("../orbits"):
        if r["kind"] != "SB1":
            known[r["number"]].add(r["solution"])
        if r["kind"] in ("SB1", "AstroSpectroSB1"):
            rv.add(r["number"])
    one, many, other, spec = map(read, ("epoch", "locked", "other_seeds", "sb1"))
    base = {r.get("clock") or r.get("event"): r for r in one+many if r["floor"] != "0.08"}
    assert len(base) == 1509+923
    sources = index(read("rv_sources"), "source_id")
    assert sources.keys() == {r["source_id"] for r in base.values()}
    assert sum(bool(r["datalink_sha"]) for r in sources.values()) >= 6
    assert sum(int(v["valid"]) for v in sources.values()) == 53794
    assert sum(int(v["rows"]) for v in sources.values()) == 65765
    for r in base.values():
        v = sources[r["source_id"]]
        assert (r["rv_sha"], r["valid_rv"]) == (v["sha256"], v["valid"])
        assert int(v["rows"]) >= int(v["valid"])
    for r in read("rv_ranges"):
        assert 0 <= int(r["start"]) < int(r["stop"]) <= int(r["size"]) and len(r["sha256"]) == 64
    assert index(spec).keys() == {k for k, r in base.items() if r["number"] in rv}
    spectroscopic_sky(base, index(spec), ledger)
    for key, count, contact in (("al_peri_rstar", 2275, 15), ("sb1_peri_rstar", 945, 33)):
        radii = [float(r[key]) for r in ledger.values() if r[key]]
        assert len(radii) == count and min(radii) > 0 and sum(x <= 1 for x in radii) == contact
    assert {r["number"] for r in ledger.values() if r["sb1_full_cycle"] == "True"} == {"5439987", "12170216"}
    assert Counter(r["event"] for r in one if r["floor"] == "0.08") == Counter(
        r["event"] for r in one if r["floor"] == "0.0")
    complete = Counter()
    for r in one+many+other+spec:
        k = r.get("clock") or r.get("event")
        assert r["source_id"] == ledger[k]["source_id"]
        assert r["rv_sha"] == base[k]["rv_sha"] and r["valid_rv"] == base[k]["valid_rv"]
        if "al_sha" in r:
            assert r["al_sha"] == base[k]["al_sha"]
            assert (r["status"] == "tested") == bool(known[r["number"]])
            if r["status"] == "tested" and r["floor"] != "0.08":
                complete[k, r["solution"]] += 1
        if r["delta"]:
            assert math.isclose(float(r["delta"]), float(r["locked_chi"])-float(r["free_chi"]), abs_tol=1e-7)
            assert float(r["delta"]) >= -1e-5 or r["outside_period_window"] == "True"
            assert r["converged"] == "True"
        else:
            assert r.get("status") == "SB1 only" or int(r["valid_rv"]) < 9
    assert complete == Counter((k, solution) for k, r in base.items() for solution in known[r["number"]])
    expected = {}
    for r in [*base.values(), *other]:
        k = r.get("clock") or r.get("event")
        if (r["status"] == "tested" and r["locked_bound"] == "False" and
                (float(r["delta"]) < 20 or k == "211996306-P1")):
            expected.setdefault(k, r)
    spectra = read("spectra")
    assert Counter((r["event"], r["strict"]) for r in spectra) == Counter(
        (k, flag) for k in expected for flag in ("True", "False"))
    for row in spectra:
        orbit = expected[row["event"]]
        assert row["dark_K"] == orbit["expected_K"] and row["solution"] == orbit["solution"]
        if row["event"] == "249234732-P1":
            assert float(row["max_drop"]) < 0 and float(row["best_phase_log_pred_constant"]) < 0
    red = read("rednoise")
    assert Counter(r["event"] for r in red if r["band"] == "pdc") == Counter(
        r["event"] for r in red if r["band"] == "sap")
    assert all(r["converged"] != "False" for r in red)
    bounded = read("mass_bounds")
    assert Counter((r["event"], r["floor"], r["lower"]) for r in bounded) == Counter(
        (r["event"], floor, mass) for r in one if r["floor"] == "0.0" and r["locked_bound"] == "False"
        and float(r["delta"]) < 20 and r["companion_mass_msun"]
        and (float(r["companion_mass_msun"]) < .2 or r["number"] in ("2161250", "5015667"))
        for floor in ("0.0", "0.08") for mass in ("0.2", "0.4"))
    for r in bounded:
        assert r["reference_ok"] == r["converged"] == "True" and float(r["parallax"]) > 0
        assert float(r["lower"]) <= float(r["mass"]) <= 1.4 and 0 <= float(r["eccentricity"]) <= .97
        assert math.isclose(float(r["delta"]), float(r["chi"])-float(r["reference_chi"]), abs_tol=1.e-7)
        assert float(r["delta"]) >= -1.e-5
        assert bool(r["rv_delta_constant"]) == (int(base[r["event"]]["valid_rv"]) >= 5)
        if r["event"] in ("2161250-8-n+1", "5015667-8-n+1"):
            assert float(r["delta"]) < 1.e-5
    contrasts = index(read("background"))
    chords = read("chords")
    assert Counter((r["event"], r["solution"]) for r in chords) == Counter(
        (r["event"], r["solution"]) for r in one+other
        if r.get("event") and r["status"] == "tested" and r["floor"] != "0.08"
        and r["locked_bound"] == "False" and float(r["delta"]) < 20
        and int(r["number"]) < 100000000 and r["cold_wd_rsun"]
        and contrasts[r["event"]]["valid"] == "True"
        and 3*float(ledger[r["event"]]["days"]) <= 5
        and 3*float(ledger[r["event"]]["days"]) < float(r["locked_P"])
        and 1.3*float(r["radius"])*.00466 <= float(r["separation_au"]))
    for r in chords:
        assert float(r["nominal_max"]) <= float(r["wd_max"]) and 0 <= float(r["impact"]) <= 1.05
        assert math.isclose(float(contrasts[r["event"]]["middle_ppm"]), float(r["pdcsap"]), abs_tol=1e-5)
    sample = {"12254688-P1", "7190639-P1", "9654385-P1", "9654385-P2"}
    visits = {(r["clock"],r["cycle"]):r for r in read("cycles") if r["clock"] in sample and r["clear"]=="True"}
    tests = read("passages")
    assert Counter((r["clock"],r["cycle"],r["band"],r["noise"]) for r in tests) == Counter(
        (k,j,b,n) for k,j in visits for b in ("sap","pdc") for n in ("all","flanks"))
    for r in tests:
        assert math.isclose(float(r["bkjd"]),float(visits[r["clock"],r["cycle"]]["bkjd"]))
        assert int(r["comparisons"]) > 0 and 0 <= int(r["above"]) <= int(r["comparisons"])
        assert max(float(r[key]) for key in ("nominal","common","from_others","predictive")) <= float(r["best"])+1.e-6
        assert r["duration"] == base[r["clock"]]["central_width_days"]
        if r["clock"] in ("12254688-P1", "7190639-P1"):
            assert float(r["predictive"]) > 0.
    cycles, periods = read("recurrence"), read("recurrence_periods")
    assert Counter(r["event"] for r in periods) == {r["event"]:161 for r in cycles}
    assert len({(r["event"], r["trial"]) for r in periods}) == len(periods)
    total = Counter()
    for sign, group in ((1, cycles), (-1, periods)):
        for r in group:
            assert int(r["similar"] or 0)+int(r["missing"] or 0) <= int(r["measured"]) <= int(r["in_span"])
            for field in ("similar","missing","measured","in_span"):
                total[r["event"],field] += sign*int(r[field] or 0)
            if sign == 1:
                assert int(r["in_span"]) <= int(r["trials"]) == 161
            else:
                assert 0 <= int(r["trial"]) <= 160 and len(r["cycles"].split()) == int(r["similar"])
                if r["trial"] == "80":
                    assert math.isclose(float(r["period"]), float(base[r["event"]]["locked_P"]))
    assert not any(total.values())


def continuous():
    one = index([x for x in read("epoch") if x["floor"] == "0.0"])
    events = index(read("events"))
    positive_stars = {r["number"] for r in one.values()}
    dips = {k for k, r in events.items() if r["number"] in positive_stars and r["sign"] == "-1"}
    paired = {events[k]["number"] for k in dips}
    images = {r["event"] for r in read("pixels") if r["pixel_ok"] == "True"}
    checks = read("epoch_shifts")
    assert Counter((r["event"],float(r["shift"])) for r in checks) == Counter(
        (k,j/16) for k in one.keys() | dips for j in range(-7,9))
    free = defaultdict(lambda: math.inf)
    for r in checks:
        k = r["event"]
        assert all(r[key] == events[k][key] for key in ("mission","number","sign"))
        assert math.isclose(float(r["bkjd"]),float(events[k]["bkjd"])+float(r["shift"])*float(r["catalog_P"]))
        assert r["converged"] == "True"
        free[k] = min(free[k],float(r["free_chi"]))
        if float(r["shift"]) == 0 and k in one:
            for key in ("free_chi","locked_chi","locked_P"):
                assert math.isclose(float(r[key]),float(one[k][key]),abs_tol=1.e-5)
    groups = defaultdict(list)
    for r in checks:
        k = r["event"]
        assert math.isclose(float(r["locked_chi"])-free[k], float(r["delta"]), abs_tol=1.e-7)
        assert float(r["delta"]) >= -1.e-5
        if r["number"] in PILOT:
            continue
        group = (r["mission"], r["shift"])
        if k in one:
            groups[group,"rises"].append(r)
            if k in images:
                groups[group,"centered"].append(r)
        if r["number"] in paired:
            groups[group,"shared dips" if k in dips else "shared rises"].append(r)
    summary = read("epoch_shift_counts")
    assert len(summary) == 2*16*4*3
    for s in summary:
        selection = groups[(s["mission"],s["shift"]),s["sample"]]
        assert len(selection) == int(s["windows"])
        assert len({v["number"] for v in selection}) == int(s["stars"])
        assert int(s["passed"]) == len({v["number"] for v in selection
            if v["locked_bound"]=="False" and float(v["delta"]) <= int(s["limit"])})


def motion():
    k2 = {r["event"] for t in ("pixels", "repeat_images") for r in read(t) if int(r["number"]) > 100000000}
    tracks = read("tracks")
    assert Counter((r["event"], r["shift"]) for r in tracks) == Counter(
        (k, s) for k in k2 for s in ("0", "-2.5", "2.5"))
    hits = {r["event"] for r in tracks if r["track"] == "True"}
    assert len(hits) == 11 and not any(r["track"] == "True" and r["shift"] != "0" for r in tracks)
    assert sum(r["shift"] != "0" and int(r["cadences"]) >= 7 for r in tracks) == 1395
    moving = read("movers")
    by_asteroid = index([r for r in moving if r["kind"] == "a"])
    cores = Counter()
    samples = defaultdict(list)
    for point in read("short_tracks"):
        use = point["inside"] == "True" and float(point["peak"]) > 5 and bool(point["dx"])
        cores[point["event"]] += int(use)
        if use:
            samples[point["event"]].append(point)
    assert len(cores) == 15 and cores.keys() == {k for k,r in by_asteroid.items() if r["core_samples"]}
    for k, count in cores.items():
        obj = by_asteroid[k]
        assert int(obj["core_samples"]) == count and bool(obj["core_rms"]) == (count >= 3)
        if count >= 3 and int(obj["count"]):
            for label in ("catalog", "target"):
                sq = 0
                for p in samples[k]:
                    for x in ("east", "north"):
                        pred = float(obj[x])+float(p["hours"])*float(obj[x+"_rate"]) if label == "catalog" else 0.
                        sq += (float(p[x])-pred)**2
                assert math.isclose(math.sqrt(sq/count), float(obj[label+"_rms"]))
            for suffix, key in (("", "core_delta_arcsec"), ("_rate", "core_delta_rate")):
                xy = [float(obj[x+suffix]) for x in ("east","north")]
                test = [float(obj["core_"+x+suffix]) for x in ("east","north")]
                assert math.isclose(math.dist(xy, test), float(obj[key]), abs_tol=1.e-6)
    assert hits <= by_asteroid.keys()
    assert all(len(r["parts"].split()) == len(r["search_sha"].split()) for r in moving)
    first = by_asteroid["246420312-P1/0"]
    for key, name in (("201184294-102-n+1", "11328 "), ("211631458-18-n+1", "1280 ")):
        ref = by_asteroid[key]
        assert ref["nearest"].startswith(name) and ref["core_samples"] == "6"
        assert float(ref["core_delta_arcsec"]) < 1.1 and float(ref["core_delta_rate"]) < 1.1
    assert first["nearest"].startswith("223129 ") and float(first["delta_rate"]) < .1
    assert float(first["delta_arcsec"]) < 1.5
    for key, name in (("246194159-12-n+17", "10328 "), ("249607983-15-n+1", "562488 ")):
        obj = by_asteroid[key]
        assert obj["nearest"].startswith(name) and float(obj["catalog_rms"]) < float(obj["target_rms"])
        assert float(obj["core_delta_rate"]) > 2
    close = {k for k,v in by_asteroid.items() if v["delta_rate"] and float(v["delta_rate"]) < .45
             and float(v["delta_arcsec"]) < 1.8}
    assert close == hits - {"212585652-P1/26"} and len({by_asteroid[k]["number"] for k in close}) == 9
    assert by_asteroid["246420312-12-n+2"]["nearest"] == first["nearest"]
    assert any(r["event"] == "212585652-P1/26" and r["kind"] == "c" and r["count"] == "0" for r in moving)
    assert len(read("drift")) == 12
    for r in read("drift"):
        assert float(r["displacement_px"]) < float(r["stationary_q95"])
        assert {v["kind"] for v in moving if v["number"] == r["number"] and int(v["count"]) == 0} == {"a", "c"}


def joint():
    posterior = index(read("lens_posterior"), "parameter")
    for r in posterior.values():
        values = [float(r[k]) for k in ("p025", "p05", "p16", "p50", "p84", "p95", "p975")]
        assert sorted(values) == values
    assert 1239 < float(posterior["period_d"]["p50"]) < 1240
    assert .50 < float(posterior["mass_wd_msun"]["p50"]) < .51
    assert 1800 < float(posterior["net_ppm"]["p50"]) < 1820
    # SkyDex catalog at a2890e8, row 4. Compare only after the fit.
    ref = 797.478
    event = index(read("events"))["2161250-8-n+1"]
    assert event["source_id"] == "2051797656466491520"
    assert max(abs(float(event[x])-ref) for x in ("t", "bkjd")) < float(event["days"])/2
    center = posterior["front_bkjd"]
    assert float(center["p16"]) < ref < float(center["p84"])
    assert round(1440*(float(center["p50"])-ref), 2) == 4.44
    variants = read("lens_sensitivity")
    assert len(variants) == 10 and all(float(v["front16"]) < ref < float(v["front84"]) for v in variants)
    local, = read("lens_primary")
    assert float(local["t16"]) < ref < float(local["t84"])
    clocks = read("contact_times")
    assert Counter((r["shape"], r["band"]) for r in clocks) == Counter(
        (s, b) for s in ("box", "rounded") for b in ("pdc", "sap"))
    for r in clocks:
        t = [float(r[h]) for h in ("t025", "t16", "t50", "t84", "t975")]
        assert t == sorted(t) and r["samples"] == "294" and t[0] < ref < t[-1]
        assert (t[1] < ref < t[3]) == (r["shape"] == "rounded")
    mixing = read("lens_mixing")
    assert len(mixing) == 20 and all(r["kept"] == "320000" for r in mixing)
    assert max(float(r[k]) for r in mixing for k in ("split_walkers", "split_ensemble_means")) < 1.01
    precision = read("lens_precision")
    assert math.isclose(sum(float(r["posterior_fraction"] or 0) for r in precision), 1.)
    assert min(float(r["ess"]) for r in precision if r["ess"]) > 1000
    tests = read("lens_numerics")
    assert len(tests) == 16 and max(abs(float(r["phot_ppm"])) for r in tests) < .5
    assert max(abs(float(r["delta_log_phot"])) for r in tests) < .001
    rear = index(read("lens_rear"), "variant")
    for r in rear.values():
        stable = float(r["kish"]) >= 100 and float(r["max_group"]) < .05
        assert (r["stable"] == "True") == stable == bool(r["P50"])
    assert rear["sap"]["stable"] == "False" and rear["sap_trim"]["stable"] == "True"
    assert all(abs(float(r["log_eclipse"])) < .5 for r in rear.values() if r["stable"] == "True")
    assert all(float(r["radius"]) < float(r["q95"]) for r in read("lens_aligned") if r["mode"] == "field")
    front = next(r for r in read("lens_windows") if r["kind"] == "front" and r["cycle"] == "5")
    assert front["p50_tdb"].startswith("2028-02-24")


if __name__ == "__main__":
    stars, events, positives = coverage()
    recovery()
    archive(stars)
    margin(stars)
    campaign9(stars)
    extended(stars)
    repeats(stars, events, positives)
    stack()
    orbit_checks()
    continuous()
    motion()
    joint()
    print("Passed coverage, signed searches, archive, controls, injections, imaging, orbit and joint-fit checks.")
