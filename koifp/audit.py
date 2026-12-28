"""Replay the original selection for KIC 2161250 without changing its frozen events."""
import json

import numpy as np

from slb import timing, scene
from slb.archive import DATA, RESULTS, rows, write
from slb.inventory import contents
from slb.orbits import path
from slb.pulse import detect, events, fast
from slb.screen import model_tests, merits
from .inputs import OUT, WORK
from .light import CAD, curve
from .profile import profile

KIC = 2161250
SID = "2051797656466491520"
EPOCH = 797.478
D = 25.8/24


def field():
    """Reconstruct the small local field for the Kepler PRF model."""
    from slb.field import subset
    dest = DATA/"targets"/SID/"neighbors.csv"
    if dest.is_file():
        return
    name = "data/region=32033/sector_001/GaiaSource_32033_001_001.parquet"
    table, _ = subset(name, 304912309)
    use = np.hypot((table["ra"].to_numpy()-291.668639)*.793,
                   table["dec"].to_numpy()-37.525909) < .005
    cols = "source_id ra dec pmra pmdec phot_g_mean_mag".split()
    write(dest, table.filter(use).select(cols).to_pylist())


def trace():
    info, frozen = contents(KIC)
    assert len(frozen) == 1 and frozen[0]["section"] == 10
    history = []
    for section, (meta, _) in sorted(info.items()):
        peak = next((r for r in frozen if r["section"]==section), {})
        history.append(dict(quarter=section, status=meta["status"], channel=meta["channel"],
            retained=meta["retained"], valid_1p2=meta["scales"][-1]["valid"],
            scale_1p2=meta["scales"][-1]["scale"], original_event=peak.get("event"),
            bkjd=peak.get("bkjd"), duration=peak.get("duration_days"), z=peak.get("z"),
            sha256=meta["sha256"]))
    write(OUT/"quarters.csv", history)
    t, p, s, _, q = curve(KIC)
    j = q == 8
    c = EPOCH
    t, p, s = t[j], p[j], s[j]
    # Replay the exact floating point values before any light-curve cache quantization.
    from slb.pulse import load
    from .light import paths
    f, raw = next((f, d) for f, d in load(DATA/paths()[KIC], KIC) if f["section"] == 8)
    assert f["sha256"] == info[8][0]["sha256"]
    assert not detect(raw, f["cadence_days"])[1] and np.allclose(t, raw["time"])
    y, sap = [raw[key]/np.median(raw[key])-1 for key in ("pdc", "sap")]
    cad = f["cadence_days"]
    grid = np.arange(t.min()+1, t.max()-1, cad)
    diagnostics = []
    for w in [*fast.DURATIONS, D]:
        z = fast.scan(t, y, grid, w, cad)
        scale = max(1., fast.robust_sigma(z))
        k = np.nanargmax(np.where(abs(grid-c) < .6, z, np.nan))
        a = grid[k]
        r = events.measure(t, y, a, w, cad, scale)
        u = events.measure(t, sap, a, w, cad, max(1., fast.robust_sigma(fast.scan(t, sap, grid, w, cad))))
        exc = fast.robust_sigma(z[abs(grid-c) > max(1.5, 2.5*w)])
        diagnostics.append(dict(grid_width=w in fast.DURATIONS, center=a, width=w,
            samples=r["samples"], same=r["same"], drop_ppm=r["drop_sample"], contrast=r["contrast"],
            local_snr=r["local_snr"], scale=scale, z=r["z"], amplitude_ppm=r["amplitude_ppm"],
            sap_z=u["z"], scale_without_pulse=exc, z_without_pulse=r["local_snr"]/exc))
    write(OUT/"q8_grid.csv", diagnostics)
    best = max(diagnostics[:-1], key=lambda x:x["z"])
    peaks, _ = events.found(t, y, fast.DURATIONS, cad, 4.)
    pick = max((r for r in peaks if r["sign"] == 1), key=lambda r:r["z"])
    assert np.isclose(pick["center_btjd"], best["center"]) and 4 < best["z"] < 5
    assert (best["sap_z"] >= 2 and best["same"] >= .7*best["samples"] and
            best["drop_ppm"] >= .5*best["amplitude_ppm"] and best["contrast"] > 0)
    # Keep the external window and the threshold-only counterfactual distinct.
    tests = [dict(event="grid_at_four", support=True, bkjd=best["center"],
                  duration_days=best["width"], amplitude_ppm=best["amplitude_ppm"], z=best["z"], sign=1),
             dict(event="published", support=True, bkjd=c, duration_days=D,
                  amplitude_ppm=1620., z=1620/120, sign=1), *frozen]
    h = [r for r in rows(RESULTS/"orbits.csv") if int(r["number"]) == KIC]
    checks = []
    for a in tests:
        hits, _ = timing.link(KIC, [a], h)
        for r in hits:
            z = np.load(path(r["solution"]))
            take = z["branch"] == r["node"]
            dt = (z["t0"] - a["bkjd"] + .5*z["period"]) % z["period"] - .5*z["period"]
            checks.append(dict(**r, useful_total=int(sum(take & z["usable"])),
                               nearest_useful_days=min(abs(dt[take & z["usable"]]))))
    assert max((r for r in checks if r["event"] == "grid_at_four"), key=merits)["scale"] > 0
    write(OUT/"q8_geometry.csv", checks)
    write(OUT/"secondary_checks.csv", [r for r in model_tests(KIC) if r["sign"] > 0])
    new = json.loads((WORK/"windows"/f"{KIC}.json").read_text())["singles"][0]
    assert abs(new["t"] - c) < .1
    tests = []
    for label, a, w in [("published", c, D), ("new_search", new["t"], new["w"]*CAD)]:
        for factor in (1.5, 2., 2.5, 3.):
            tests.append(dict(center=a, duration=w, label=label, span_factor=factor,
                              **profile(t, p, s, a, w, factor*w)))
    write(OUT/"q8_photometry.csv", tests)
    field()
    scene.analyze(KIC, 8, c, D)


if __name__ == "__main__":
    trace()
