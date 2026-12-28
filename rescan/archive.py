"""Check both surveys at published periods, including archive false positives."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import tarfile

from koifp.inputs import INV, RAW, RUNS, earlier, query, sample
from koifp.profile import local_noise
from koifp.scan import contrasts, folded
from slb.archive import DATA, digest, get, rows, write
from .folds import compact, evaluate
from .search import CAD, OUT, WORK, roster


def inverted():
    """Return the DR25 inverted periods, transit centers and durations in days."""
    with tarfile.open(get(INV+"input.tar.gz", RAW/"invinput.tar.gz")) as f:
        for line in f.extractfile("kplr_dr25_inv_robovetter_input.txt"):
            if line.lstrip().startswith(b"INV "):
                v = line.decode().split()
                yield int(v[2]), ("INV", v[1], float(v[26]), float(v[28]), float(v[30])/24)


def trials():
    groups = {k: [] for k, s in roster().items() if s["mission"] == "Kepler"}
    for r in sample()+earlier():
        k = int(r["kepid"])
        if k in groups:
            groups[k].append((r.get("table", "cumulative"), r["kepoi_name"], float(r["koi_period"]),
                              float(r["koi_time0bk"]), None))
    for run in RUNS:
        for r in query(run, "kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,tce_depth,tce_datalink_dvs"):
            k = int(r["kepid"])
            if k in groups:
                groups[k].append((run, r["tce_plnt_num"], float(r["tce_period"]), float(r["tce_time0bk"]), None))
    for k, trial in inverted():
        if k in groups:
            groups[k].append(trial)
    return [(k, records) for k, records in groups.items() if records]


def k2_trials():
    path = DATA/"external/k2pc.csv"
    sha = digest(path)
    stars = roster()
    for i, r in enumerate(rows(path), 1):
        epic = r["epic_hostname"].removeprefix("EPIC ")
        if not epic.isdigit() or int(epic) not in stars:
            continue
        k = int(epic)
        period = float(r["pl_orbper"]) if r["pl_orbper"] else None
        epoch = float(r["pl_tranmid"])-2454833. if r["pl_tranmid"] else None
        modes = [m for m in ("native", "motion") if (WORK/m/f"{k}.npz").exists()]
        status = "missing period" if not period else "measured" if modes else "no curve"
        assert epoch is not None
        yield dict(number=k, name=r["epic_candname"], row=i, disposition=r["disposition"],
                   status=status, modes=" ".join(modes), period=period, epoch=epoch, sha256=sha)


def scan(job):
    k, records, mode = job
    out = []
    for sign in (1, -1):
        data = compact(k, mode, sign)
        scales = [(w, ok, z) for w, ok, _, _, z, _, _ in contrasts(*data)]
        noise = local_noise(data[1], data[-1])
        for catalog, name, period, epoch, duration in records:
            peak = folded(data[0], period, epoch, scales).get("all")
            for fixed in ([False, True] if duration else [False]):
                r = dict(number=k, mode=mode, sign=sign, method="archive", catalog=catalog,
                         name=name, period=period, fixed=fixed)
                if fixed:
                    r.update(t=epoch, width=duration)
                elif peak:
                    r.update(t=peak["t"], width=CAD*peak["w"], score=peak["z"])
                fit = evaluate(data, r, noise) if "t" in r else None
                out.append(fit or dict(r, selected=False))
    return out


if __name__ == "__main__":
    jobs = [(k, records, "native") for k, records in trials()]
    k2 = list(k2_trials())
    write(OUT/"k2_periods.csv", k2)
    groups = defaultdict(list)
    for r in k2:
        if r["status"] == "measured":
            for mode in r["modes"].split():
                groups[r["number"], mode].append(("k2pandc", r["name"], r["period"], r["epoch"], None))
    jobs.extend((k, records, mode) for (k, mode), records in groups.items())
    with ProcessPoolExecutor(12) as pool:
        results = [r for batch in pool.map(scan, jobs, chunksize=4) for r in batch]
    write(OUT/"archive.csv", results)
    print(len({j[0] for j in jobs}), "hosts", len(results), "signed tests", sum(r["selected"] for r in results), "passes")
