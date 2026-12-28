"""Check the individual events against motion-corrected Kepler difference images."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import numpy as np

from slb import pixels
from slb.archive import DATA, get, save, write
from slb.pulse import load, clean
from .contacts import selected
from .inputs import WORK, OUT
from .light import paths


def prepare(f):
    k = f["number"]
    name = f["product"].replace("_llc.fits", "_lpd-targ.fits.gz")
    rel = f"target_pixel_files/{k//100000:04d}/{k:09d}/" + name
    dest = DATA/"kepler"/rel
    if not dest.exists():
        get("https://stpubdata.s3.amazonaws.com/kepler/public/"+rel, dest)
    return pixels.read(f)


def test(stamp, c, d, n=161):
    result = dict(sha256=stamp.sha256)
    for motion in (False, True):
        r, arrays = pixels.check(stamp, c, d, motion=motion, trials=n)
        prefix = "corrected_" if motion else ""
        result[prefix+"status"] = r["status"]
        if arrays is None:
            continue
        for key in ("sum_ppm", "sum_z", "profile_z", "halo_z", "wide_z",
                    "offset_px", "q95_px", "offset_tail", "comparisons"):
            result[prefix+key] = r.get(key)
        delta = arrays[0]
        result[prefix+"brightest_px"] = np.linalg.norm(stamp.xy[delta.argmax()]-stamp.ax)
    return result


def evaluate(k, group):
    dest = WORK/"pixels"/f"{k}.json"
    if dest.exists():
        return json.loads(dest.read_text())
    out = []
    for f, data in load(DATA/paths()[k], k):
        window = [r for r in group if r["quarter"] == f["section"]]
        if not window:
            continue
        stamp = prepare(f)
        for r in window:
            c, d = r["bkjd"], r["days"]
            flags = data["flags"][abs(data["time"]-c)<d/2]
            out.append(dict(kic=k, quarter=f["section"], channel=f["channel"], bkjd=c, days=d,
                            retained=len(flags), image_pixels=len(stamp.body), **test(stamp, c, d)))
    assert len(out) == len(group)
    out = clean(out)
    save(dest, out)
    return out


if __name__ == "__main__":
    paths()
    groups = defaultdict(list)
    for r in selected():
        groups[r["kic"]].append(r)
    output, errors = [], []
    print(len(groups), "stars", sum(map(len, groups.values())), "events", flush=True)
    with ThreadPoolExecutor(5) as pool:
        tasks = {pool.submit(evaluate, k, v): k for k, v in groups.items()}
        for i, z in enumerate(as_completed(tasks), 1):
            try:
                output.extend(z.result())
            except Exception as exc:
                errors.append(tasks[z])
                print(tasks[z], type(exc).__name__, str(exc)[:150], flush=True)
            if i % 25 == 0:
                print(i, "stars,", len(output), "events", flush=True)
    if errors:
        raise RuntimeError(errors)
    write(OUT/"pixels.csv", sorted(output, key=lambda r: (r["kic"], r["bkjd"])))
