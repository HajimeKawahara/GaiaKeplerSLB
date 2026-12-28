"""Cache common good long-cadence samples for independent timing and profile tests."""
from functools import lru_cache
import numpy as np

from slb.archive import DATA, kepler_tars
from slb.pulse import load
from .inputs import WORK

CAD = 0.02043359821692
paths = lru_cache(None)(kepler_tars)


def curve(k):
    path = WORK / "curves" / f"{k}.npz"
    if not path.is_file():
        parts = []
        for f, d in load(DATA / paths()[k], k):
            if f["status"] != "usable":
                continue
            p, s = [(d[key] / np.median(d[key]) - 1.) * 1e6 for key in ("pdc", "sap")]
            parts.append((d["time"], p, s, d["cadence"], np.full(len(p), f["section"])))
        parts.sort(key=lambda part: part[0][0])
        arrays = [np.concatenate(col).astype(typ) for col, typ in
                  zip(zip(*parts), ("f8", "f4", "f4", "i4", "i1"))] if parts else [np.array([])] * 5
        assert all(np.all(np.diff(arrays[i]) > 0) for i in (0, 3))
        path.parent.mkdir(exist_ok=True, parents=True)
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, **dict(zip("tpsnq", arrays, strict=True)))
        tmp.replace(path)
    with np.load(path) as a:
        return tuple(a[name].astype(float if name in "tps" else int) for name in "tpsnq")


def mad(y):
    return 1.4826 * np.median(abs(y - np.median(y)))


def quarters(q):
    return [slice(i, j) for i, j in zip(np.r_[0, np.flatnonzero(np.diff(q)) + 1],
            np.r_[np.flatnonzero(np.diff(q)) + 1, len(q)]) if j > i]
