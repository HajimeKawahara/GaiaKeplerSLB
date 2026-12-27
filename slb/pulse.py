"""Blind, signed search at Kepler long cadence. No ephemerides enter this module."""
from concurrent.futures import ProcessPoolExecutor
import hashlib
import io
import json
import sys
import tarfile
import numpy as np

from .archive import CACHE, DATA, PILOT, RESULTS, TESS, digest, kepler_tars, save, write

# Use the original six-width search, including its gap guard and robust fit.
# The optional TESS pixel tools imported by that package need its PRF dependency.
sys.path.insert(0, str(TESS))
sys.path.extend(map(str, (TESS / ".venv/lib").glob("python*/site-packages")))
from scripts.search.selection6 import fast, kepler_light as light, kepler_events as events
from scripts.search.selection3_review import clean

fast.OUT = CACHE


def sections(path, number):
    """Yield verified native measurements for each member. Do not extract tar paths."""
    if path.suffix == ".tar":
        with tarfile.open(path) as tar:
            expected = path.stem.split("_Q")[1].count("1")
            members = [member for member in tar if member.name.endswith("_llc.fits")]
            assert len(members) == expected
            for member in members:
                payload = tar.extractfile(member).read()
                yield member.name.split("/")[-1], hashlib.sha256(payload).hexdigest(), io.BytesIO(payload)
    else:
        yield path.name, digest(path), path


def load(path, number, select=None):
    mission = "Kepler" if path.suffix == ".tar" else "K2"
    part = "" if mission == "Kepler" else int(path.stem.split("-c")[1].split("_")[0])
    for name, sha, source in sections(path, number):
        if select and name != select:
            continue
        data, info = light.extract(source, dict(number=number, mission=mission), part)
        data["time"] += 2167.0  # GaiaTessSLB returns BTJD. All local times are BKJD.
        info.update(number=number, mission=mission, product=name, sha256=sha, **light.assess(data))
        good = light.which(data)
        yield info, {k: v[good] for k, v in data.items()}


def detect(data, cadence):
    t = data["time"]
    pdc, sap = (data[k] / np.median(data[k]) - 1. for k in ("pdc", "sap"))
    peaks, scales = events.found(t, pdc, fast.DURATIONS, cadence, 5.)
    grid = np.arange(t.min() + 1., t.max() - 1., cadence)
    for scale in scales:
        w = scale["width"]
        if any(r["duration_days"] == w for r in peaks):
            scatter = max(1., fast.robust_sigma(fast.scan(t, sap, grid, w, cadence)))
            scale["sap_scale"] = scatter
            for r in peaks:
                if r["duration_days"] != w:
                    continue
                c = r.pop("center_btjd")
                r["bkjd"] = c
                q = events.measure(t, sap, c, w, cadence, scatter)
                r.update({"sap_" + k: q[k] for k in ("amplitude_ppm", "error_ppm", "z") if k in q})
                r["paired"] = r["sign"] * q.get("z", 0.) >= 2.
                r["stable"] = (r["drop_sample"] >= .5 * abs(r["amplitude_ppm"])
                               and r["same"] >= .7 * r["samples"])
                r["support"] = r["paired"] and r["stable"] and r.get("contrast", -1.) > 0.
    return scales, peaks


def checkpoint(path):
    return CACHE / "detections" / path.name[:8] / (path.stem + ".json")


def scan(task):
    number, path = task
    f = checkpoint(path)
    if f.exists():
        return json.loads(f.read_text())
    result = dict(number=number, source=path.name, sha256=digest(path), files=[], peaks=[])
    for info, data in load(path, number):
        result["files"].append(info)
        if info["status"] != "usable":
            continue
        scales, peaks = detect(data, info["cadence_days"])
        info["scales"] = scales
        for j, peak in enumerate(peaks, 1):
            key = f"{number}-{info['section']}-{j}"
            result["peaks"].append(dict(number=number, section=info["section"], event=key, **peak))
    assert len({f["section"] for f in result["files"]}) == len(result["files"]) > 0
    result = clean(result)
    save(f, result)
    return result


def pilot():
    paths = kepler_tars()
    jobs = [(k, DATA / paths[k]) for k in PILOT + (8557406,)]
    with ProcessPoolExecutor(6) as pool:
        entries = list(pool.map(scan, jobs))
    for r in entries:
        print(r["number"], len(r["files"]), len(r["peaks"]), sum(p["support"] for p in r["peaks"]))
    out = RESULTS / "pilot"
    write(out / "files.csv", [{k:v for k,v in f.items() if k != "scales"}
                             for r in entries for f in r["files"]])
    write(out / "peaks.csv", [p for r in entries for p in r["peaks"]])


if __name__ == "__main__":
    pilot()
