"""Retrieve the cumulative KOI false positives and verify their Kepler light curves."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import lru_cache
import tarfile
import time

import requests

from slb.archive import CACHE, CONTROLS, DATA, RESULTS, get, rows, write

RAW = DATA / "koifp"
WORK = CACHE / "koifp"
OUT = RESULTS / "koifp"
EXTRA = set(CONTROLS) | {2161250, 7190639, 5015667, 4751561, 9632829}
TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
RUNS = ("q1_q12_tce", "q1_q16_tce", "q1_q17_dr24_tce", "q1_q17_dr25_tce")
HISTORY = ("q1_q6_koi", "q1_q8_koi", "q1_q12_koi", "q1_q16_koi", "q1_q17_dr24_koi",
           "q1_q17_dr25_koi", "q1_q17_dr25_sup_koi")
INV = "https://raw.githubusercontent.com/nasa/kepler-robovetter/0266fad7a1ce50be01ff8e08d805c098b53fcd82/kplr_dr25_inv_robovetter_"


def query(table, columns="*", where=""):
    path = RAW / f"{table}.csv"
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        response = requests.get(TAP, params={"query": f"select {columns} from {table}{where}",
                                            "format": "csv"}, timeout=240)
        response.raise_for_status()
        if not response.content.startswith(b"kepid,"):
            raise ValueError(response.text[:300])
        path.write_bytes(response.content)
    return list(rows(path))


@lru_cache(None)
def sample():
    return [r for r in query("cumulative") if r["koi_disposition"] == "FALSE POSITIVE"]


@lru_cache(None)
def hosts():
    return {int(r["kepid"]) for r in sample()}


@lru_cache(None)
def earlier():
    """Supplement only stars outside the primary, cumulative FP sample."""
    old = []
    for table in HISTORY:
        for r in query(table, "kepid,kepoi_name,koi_disposition,koi_pdisposition,"
                       "koi_period,koi_time0bk,koi_duration"):
            if int(r["kepid"]) not in hosts() and "FALSE POSITIVE" in (
                    r["koi_disposition"], r["koi_pdisposition"]):
                old.append(dict(r, table=table))
    return old


def supplement():
    return {int(r["kepid"]) for r in earlier()}


def clocks():
    """Keep duplicates across deliveries so the original clocks remain identifiable."""
    groups = {k: [] for k in hosts() | supplement() | EXTRA}
    for r in earlier():
        groups[int(r["kepid"])].append((r["table"]+"-"+r["kepoi_name"], float(r["koi_period"]),
                                      float(r["koi_time0bk"]), float(r["koi_duration"] or 0)))
    for r in sample():
        groups[int(r["kepid"])].append((r["kepoi_name"], float(r["koi_period"]),
                                      float(r["koi_time0bk"]), float(r["koi_duration"])))
    for run in RUNS:
        for r in query(run, "kepid,tce_plnt_num,tce_period,tce_time0bk,tce_duration,"
                       "tce_depth,tce_datalink_dvs"):
            k = int(r["kepid"])
            if k in groups:
                groups[k].append((run + "-" + r["tce_plnt_num"], float(r["tce_period"]),
                                  float(r["tce_time0bk"]), float(r["tce_duration"])))
    path = get(INV + "input.tar.gz", RAW / "invinput.tar.gz")
    out = get(INV + "output.txt", RAW / "invout.txt")
    ids = {x.split()[0] for x in out.read_text().splitlines() if x[:1].isdigit()}
    with tarfile.open(path) as f:
        lines = f.extractfile("kplr_dr25_inv_robovetter_input.txt").read().decode().splitlines()
    keys = next(x for x in lines if x.startswith("|")).replace("|", " ").split()
    assert [keys[i] for i in (1, 2, 26, 28, 30)] == ["TCE_ID", "KIC", "period", "epoch", "duration"]
    for line in lines:
        if line.lstrip().startswith("INV "):
            v = line.split()
            ids.remove(v[1])
            k = int(v[2])
            if k in groups:
                groups[k].append(("INV-" + v[1], float(v[26]), float(v[28]), float(v[30])))
    assert not ids
    return groups


def retrieve_all():
    from slb.survey import products, retrieve
    WORK.mkdir(exist_ok=True, parents=True)
    note = "kepler-self-lensing-gaia-dr4_note.pdf"
    get("https://zenodo.org/records/25673438/files/"+note, RAW/note,
        "3d48e2649d72fc61b8c65bc7dcfaaca4056540e454bbb9658c56d3c781fd1fc5")
    targets = hosts() | supplement() | EXTRA
    order = {int(r["kepid"]): float(r["koi_period"]) for r in
             sorted(sample(), key=lambda r: float(r["koi_period"]))}
    jobs = sorted((j for j in products(targets) if j[1].endswith(".tar")),
                  key=lambda j: (j[0] not in EXTRA, -order.get(j[0], 0)))
    assert {j[0] for j in jobs} == targets and len(jobs) == len(targets)
    start = time.monotonic()
    print("Targets", len(jobs), flush=True)
    failures = []
    with ThreadPoolExecutor(8) as pool:
        futures = {pool.submit(retrieve, job): job[0] for job in jobs}
        for i, future in enumerate(as_completed(futures), 1):
            try:
                future.result()
            except Exception as exc:
                failures.append(dict(kic=futures[future], error=str(exc)))
                print("Error", failures[-1], flush=True)
            if i % 50 == 0:
                print(i, "checked,", len(failures), "failed, elapsed",
                      round(time.monotonic() - start), "s", flush=True)
    write(WORK / "failed.csv", failures, ["kic", "error"])
    print("Verified", len(jobs) - len(failures), "targets", flush=True)
    if failures:
        raise RuntimeError("Check failed.csv and retry")


if __name__ == "__main__":
    retrieve_all()
