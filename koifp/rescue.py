"""Apply the single-pulse recovery test to the old long-period Kepler orbit sample."""
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

from slb.archive import RESULTS, rows
from .inputs import hosts, supplement, EXTRA
from .light import paths
from .morph import evaluate as compare
from .scan import scan
from .vet import evaluate


def orbits():
    entries = defaultdict(list)
    for r in rows(RESULTS/"orbits.csv"):
        if (r["mission"] == "Kepler" and r["status"] == "ok" and float(r["period"]) >= 35
                and r["inc"] and r["inc_error"] and r["edge_assumed"] == "False"
                and abs(float(r["inc"])-90) <= 3*float(r["inc_error"])+.3):
            entries[int(r["number"])].append(r)
    return entries


def run(k):
    scan(k, [])
    evaluate(k)
    compare(k)


if __name__ == "__main__":
    paths()
    keys = sorted(set(orbits())-hosts()-supplement()-EXTRA)
    with ProcessPoolExecutor(7) as p:
        for i, _ in enumerate(p.map(run, keys), 1):
            if i % 100 == 0 or i == len(keys):
                print(i, "/", len(keys), flush=True)
