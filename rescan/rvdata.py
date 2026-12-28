"""Read the DR4 single-transit RV columns for the stars under epoch review."""
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
import hashlib
import io
import json
import sys
import time

import numpy as np
import pyarrow.parquet as pq
import requests

from koifp.gaia import bkjd
from slb.archive import DATA, DR4, digest, get, rows, save, write
from slb.astrometry import epochs
from .search import OUT, WORK

FOLDER = "Spectroscopy/RvsEpochParametersSingle/"
COLUMNS = ("source_id", "transit_id", "rv_validity_flag", "rv_invalid_reason", "radial_velocity",
           "radial_velocity_error", "obs_time_rv")


def jobs(ids):
    listing = "_data_file_sizes.txt"
    manifest = get(DR4+FOLDER+listing, DATA/"gaia"/FOLDER/listing)
    for line in manifest.read_text().splitlines():
        name, size = line.split()
        region = name.split("region=")[1].split("/")[0]
        order = len(region)-1
        cell = int(region[0], 16)*4**order + int(region[1:], 4)
        wanted = [v for v in ids if v >> (59-2*order) == cell]
        if wanted:
            yield name[2:], int(size), wanted


def subset(job):
    name, size, ids = job
    tmp = WORK/"rvparts"/(name.split("/")[-1]+".json")
    if tmp.exists() and (cached := json.loads(tmp.read_text()))["ids"] == ids:
        return cached
    spans, tags = [], set()
    client = requests.Session()
    def part(a, b):
        for delay in (0, 4, 20, 60):
            time.sleep(delay)
            try:
                r = client.get(DR4+FOLDER+name, headers={"Range": f"bytes={a}-{b-1}"}, timeout=(20, 150))
                r.raise_for_status()
                if len(r.content) != b-a or r.headers.get("Content-Range") != f"bytes {a}-{b-1}/{size}":
                    raise ValueError("Unexpected range")
                tags.add(r.headers["ETag"])
                assert len(tags) == 1
                spans.append([a, b, hashlib.sha256(r.content).hexdigest()])
                return r.content
            except (requests.RequestException, ValueError):
                if delay == 60:
                    raise
    tail = part(max(0, size-65536), size)
    assert tail[-4:] == b"PAR1"
    length = 8+int.from_bytes(tail[-8:-4], "little")
    if length > len(tail):
        tail = part(size-length, size)
    meta = pq.read_metadata(io.BytesIO(tail))
    data = []
    for i in range(meta.num_row_groups):
        group = meta.row_group(i)
        stat = group.column(1).statistics
        assert group.column(1).path_in_schema == "source_id" and stat.has_min_max
        if not any(stat.min <= v <= stat.max for v in ids):
            continue
        spans_needed = []
        for j in range(group.num_columns):
            col = group.column(j)
            if col.path_in_schema in COLUMNS:
                a = col.dictionary_page_offset or col.data_page_offset
                b = a+col.total_compressed_size
                if spans_needed and 0 <= a-spans_needed[-1][1] < 200000:
                    spans_needed[-1][1] = b
                else:
                    spans_needed.append([a,b])
        with io.BytesIO() as buf:
            for a, b in spans_needed:
                buf.seek(a)
                buf.write(part(a,b))
            table = pq.ParquetFile(buf, metadata=meta).read_row_group(i, columns=COLUMNS, use_threads=False)
            assert tuple(table.column_names) == COLUMNS
            data.extend(table.filter(np.isin(table["source_id"].to_numpy(), ids)).to_pylist())
    client.close()
    result = dict(ids=ids, file=name, size=size, etag=tags.pop(), spans=spans, data=data)
    save(tmp, result)
    return result


def rvfile(sid, directory=None):
    return (directory or WORK)/"velocities"/f"{sid}.csv"


def valid(row):
    return str(row["rv_validity_flag"]).lower() == "true" and str(row["rv_invalid_reason"]) == "0"


def velocity(sid, directory=None):
    data = [[float(r[k]) for k in COLUMNS[-3:]] for r in rows(rvfile(sid, directory)) if valid(r)]
    if not data:
        return np.empty((3, 0))
    y, err, t = np.array(data).T
    return bkjd(t), y, err


def compare(sid, data):
    """Check individual ESA DataLink deliveries independent of row order and float formatting."""
    file = epochs(str(sid), "EPOCH_PARAMETERS_RVS_SINGLE")
    direct = list(rows(file))
    ref = {int(x["transit_id"]): x for x in direct}
    assert len(ref) == len(data) == len(direct)
    for r in data:
        x = ref[r["transit_id"]]
        assert int(x["source_id"]) == sid and valid(x) == valid(r)
        if valid(r):
            assert all(np.float32(x[k]) == np.float32(r[k]) for k in COLUMNS[-3:-1])
            assert abs(float(x["obs_time_rv"])-r["obs_time_rv"]) < 1e-9
    return digest(file)


def fetch(ids, tests, prefix=""):
    batches = list(jobs(ids))
    transits, sources, ranges = defaultdict(list), [], []
    with ThreadPoolExecutor(3) as pool:
        for i, z in enumerate(pool.map(subset, batches), 1):
            ranges.extend(dict(file=z["file"], size=z["size"], etag=z["etag"], start=a, stop=b, sha256=h)
                          for a, b, h in z["spans"])
            for r in z["data"]:
                transits[r["source_id"]].append(r)
            print(i, len(batches), len(transits), flush=True)
    for sid in ids:
        data = sorted(transits[sid], key=lambda r: r["transit_id"])
        assert len({r["transit_id"] for r in data}) == len(data)
        have = (DATA/"targets"/str(sid)/"EPOCH_PARAMETERS_RVS_SINGLE.csv").exists()
        check = compare(sid, data) if sid in tests or have else None
        write(rvfile(sid), data, COLUMNS)
        sources.append(dict(source_id=sid, rows=len(data), valid=sum(map(valid, data)),
                            sha256=digest(rvfile(sid)), datalink_sha=check))
    write(OUT/(prefix+"rv_sources.csv"), sources)
    write(OUT/(prefix+"rv_ranges.csv"), ranges)


if __name__ == "__main__":
    if "--invpc" in sys.argv:
        WORK = WORK/"invpc"
        fetch(sorted({int(r["source_id"]) for r in rows(OUT/"invpc_counterparts.csv")}), set(), "invpc_")
    else:
        from .epoch import singles, repeats
        ids = sorted({int(r["source_id"]) for r in singles()+repeats()})
        tests = {int(r["source_id"]) for r in singles()
                 if int(r["number"]) in (2161250, 4751561, 5015667, 7190639, 12254688)}
        tests.update(int(r["source_id"]) for r in repeats() if r["number"] == "249234732")
        assert len(tests) == 6
        fetch(ids, tests)
