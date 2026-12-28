"""Read-only checks on the published tables. Python standard library only."""
import csv
import math
from pathlib import Path

OUT = Path(__file__).resolve().parents[1]/"results"/"2161250"


def read(stem):
    with (OUT/(stem+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def test():
    four = read("comparison")
    assert [int(r["kic"]) for r in four] == [5015667, 2161250, 7190639, 4751561]
    row = four[1]
    assert round(1440*(float(row["front_bkjd"])-797.478), 2) == 4.44
    assert float(row["disk_ppm_p16"]) < 1620 < float(row["disk_ppm_p84"]) < float(row["peak_ppm"])
    assert all(r["rows"] == "0" for r in read("ground"))
    assert [int(r["too_bright"]) for r in read("ultraviolet")] == [279, 33, 10]
    sources = read("two_sources")
    ctrl = read("pixel_controls")
    assert len(ctrl) == 2115 and len(set(r["block"] for r in ctrl)) == 19
    assert len(read("difference")) == 20
    assert max(float(r["target_ppm"]) for r in ctrl) < float(sources[0]["target_ppm"])
    assert float(sources[0]["neighbor_lo"]) < 0 < float(sources[0]["neighbor_hi"])
    omit = [r for r in sources if r["case"].startswith("omit_")]
    assert len(omit) == 20
    assert [(r["omit_x"],r["omit_y"]) for r in omit if float(r["target_lo"]) < 0] == [("2","2")]
    ccd = [r for r in read("astrometry") if float(r["floor_mas"]) == 0]
    omit = [r for r in ccd if r["case"] == "timed" and int(r["omitted"]) >= 0]
    assert len(omit) == 56 and all(1225 < float(r["period_d"]) < 1245 for r in omit)
    base = {r["case"]:float(r["cost"]) for r in ccd if r["omitted"] == "-1"}
    assert base["free"] == 0 < base["edge"] < base["timed"] < .6 < base["skydex"] < 2 < base["linear"]
    rv = read("spectral_checks")
    for r in read("ca_tests"):
        if r["sample"] not in ("all", "strict"):
            continue
        s = next(u for u in rv if u["sample"] == r["sample"] and u["half_width"] == "35")
        for k in ("k16", "k50", "k84", "log_pred_constant"):
            assert abs(float(s[k])-float(r[k])) < 1e-6
        phase = [float(u["log_vs_zero"]) for u in read("phase") if u["sample"] == r["sample"]]
        assert len(phase) == 256 and sum(v >= phase[128] for v in phase) == int(s["matching"])
    dips = [r for r in read("eclipse_scan") if r["kind"] == "dip" and r["rank"] == "1"]
    assert len(dips) == 5 and all(abs(float(r["bkjd"])-1324.1) < .15 for r in dips)
    null = read("eclipse_null")
    z = float(dips[0]["score"])
    assert len(null) == int(dips[0]["trials"]) == 16384
    assert sum(float(r["max_dip"]) >= z for r in null) == int(dips[0]["exceed"])
    assert sum(max(map(float, r.values())) >= z for r in null) == int(dips[0]["either"])
    par = {(r["case"],r["parameter"]):r for r in read("parameters")}
    for r in par.values():
        v = [float(r[k]) for k in ("p025","p05","p16","p50","p84","p95","p975")]
        assert v == sorted(v) and all(map(math.isfinite, v))
    for r in read("methods"):
        assert float(r["kish"]) > 100 and .1 < float(r["min_share"]) <= .25
        assert float(r["max_group"]) < .05
        assert float(par[r["case"], "rv_sep28"]["p975"]) < 0
    for name in ("mist", "dark"):
        chain = read(name+"_mixing")
        assert len(chain) == 20 and all(int(r["kept"]) == 320000 for r in chain)
        assert max(float(r["split_walkers"]) for r in chain) < 1.03
        assert .42 < float(par[name,"m2"]["p50"]) < .6
    assert float(par["dark", "r2"]["p95"]) < float(par["dark_area", "r2"]["p95"]) < .06
    tests = read("integrals")
    for key in ("survey", "mist", "dark"):
        subset = read("two_image") if key == "survey" else [r for r in tests if r["case"] == key]
        assert len(subset) == 2048
        w = [math.exp(float(r["log_ratio"])) for r in subset]
        m = [float(r["mass"]) for r in subset]
        assert sum(w)**2 / sum(x*x for x in w) > 1900
        assert abs(sum(a*b for a, b in zip(w, m))/sum(w)-sum(m)/len(m)) < .003
    assert max(abs(float(r["log_error"])) for r in read("eclipse_accuracy")) < .001
    for r in read("schedule"):
        if r["tdb"] == "2027-05-01":
            assert float(r["p50"]) == 0
        if r["tdb"] == "2028-09-01":
            assert abs(float(r["p50"])-float(par[r["case"],"rv_sep28"]["p50"])) < .2
    print("Verified the four candidate summaries, Q8 pixels, Gaia fits, eclipse trials, posterior checks and RV forecasts.")


if __name__ == "__main__":
    test()
