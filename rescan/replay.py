"""Recompute both signed searches from every original package into temporary storage."""
from concurrent.futures import ProcessPoolExecutor
import json
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from slb.archive import PILOT, rows, write
from slb.inventory import paths
from slb.timing import jobs
from . import folds, search


def compare(k):
    search.run((k, files[k]))
    assert search.record(k) == json.loads((prior/"search"/f"{k}.json").read_text()), k
    for mode in ("native", "motion"):
        f = Path(mode)/f"{k}.npz"
        assert (search.WORK/f).exists() == (prior/f).exists()
        if (prior/f).exists():
            with np.load(search.WORK/f) as x, np.load(prior/f) as y:
                assert all(np.array_equal(x[key], y[key]) for key in x.files), (k, mode)
    folded = (prior/"native"/f"{k}.npz").exists()
    if folded:
        for sign, folder in ((1, "folds"), (-1, "inverted_folds")):
            folds.scan((k, solutions[k], sign))
            f = Path(folder)/f"{k}.json"
            assert json.loads((prior/f).read_text()) == json.loads((search.WORK/f).read_text()), (k, sign)
    return dict(number=k, files=len(files[k]), peaks_match=True, folds_match=True if folded else None)


if __name__ == "__main__":
    paths()
    prior, files, solutions = search.WORK, search.inventory(), jobs()
    ids = set(PILOT) | {int(r["number"]) for r in rows(search.OUT/"coverage.csv")}
    print(len(ids), "replays", flush=True)
    with TemporaryDirectory(dir=prior) as work:
        search.WORK = folds.WORK = Path(work)
        with ProcessPoolExecutor(8, mp_context=get_context("fork")) as pool:
            result = []
            for r in pool.map(compare, sorted(ids), chunksize=3):
                result.append(r)
                if len(result) % 1000 == 0:
                    print(len(result), "checked", flush=True)
            write(search.OUT/"replay.csv", result)
