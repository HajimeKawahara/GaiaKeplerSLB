"""Resumable product retrieval and blind scans. Only the matched list sets the census."""
import argparse
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import hashlib
import json
import re
import tarfile
import time
import traceback

from .archive import CACHE, DATA, PILOT, PREVIOUS, RESULTS, digest, get, kepler_tars, mast, rows, save
from .catalog import CAT, k2_products
from .pulse import checkpoint, scan

AWS = "https://stpubdata.s3.amazonaws.com/kepler/public/lightcurves/"


def products(numbers):
    files = kepler_tars()
    hashes = {}
    wanted = numbers & set(files)
    for line in (DATA/"kepler/lightcurves/checksums.md5").open():
        if line.rstrip().endswith("_llc.fits"):
            md, name = line.split()
            n = int(name.split("/")[1])
            if n in wanted:
                hashes.setdefault(n,{})[name.split("/")[-1]] = md
    for n in sorted(wanted):
        yield n, files[n], hashes[n]
    for n, part, name, sha in k2_products():
        if n in numbers:
            yield n, name, sha


def verify(path, checks):
    if isinstance(checks,str):
        return digest(path)==checks
    with tarfile.open(path) as tar:
        md = {m.name.split("/")[-1]:hashlib.md5(tar.extractfile(m).read()).hexdigest()
              for m in tar if m.name.endswith("_llc.fits")}
        return md==checks


def retrieve(job):
    n, name, hashes = job
    path = DATA/name
    if not name.endswith(".tar"):
        return n, mast(name, hashes)
    if not path.is_file():
        try:
            get(AWS+name.split("lightcurves/")[1], path, timeout=60)
        except Exception as exc:
            print("Fallback to MAST",name,str(exc)[:110],flush=True)
            mast(name)
    if not verify(path, hashes):
        alt = get("https://archive.stsci.edu/pub/"+name, DATA/"retry"/name)
        if not verify(alt,hashes):
            raise ValueError("Kepler light curves disagree with published checksums")
        alt.replace(path)
    return n, path


def process(item):
    n, path = item
    record = scan((n,path))
    if record["number"]!=n or record["sha256"]!=digest(path):
        raise ValueError("Stale checkpoint")
    return len(record["files"]),len(record["peaks"])


def run(selection, workers, processes, limit, start, step, log):
    numbers = {int(r["number"]) for r in rows(CAT/(selection+".csv"))}
    jobs = sorted(products(numbers),key=lambda x:(x[0] not in PILOT+(7190639,7373255),x[0],x[1]))
    print("Input",selection,len(numbers),"jobs",len(jobs),flush=True)
    jobs = jobs[start::step][:limit]
    pending = {}
    completed = failures = files = peaks = 0
    t0 = time.monotonic()
    log = CACHE/(log+".json")
    def report():
        status = dict(selection=selection, jobs=len(jobs), checked=completed, failed=failures,
                      files=files, peaks=peaks, elapsed_s=round(time.monotonic()-t0,1))
        print(status,flush=True)
        save(log,status)
    def check(key):
        nonlocal completed,failures,files,peaks
        job = pending.pop(key)
        try:
            count,events = key.result()
            files += count
            peaks += events
        except Exception:
            print("Failed scan",job[1],traceback.format_exc(),flush=True)
            failures += 1
        completed += 1
        if completed % 100 == 0:
            report()
    with ProcessPoolExecutor(processes) as cpu, ThreadPoolExecutor(workers) as pool:
        # Start the CPU pool before opening network connections.
        cpu.submit(time.time).result()
        tasks = {pool.submit(retrieve,j):j for j in jobs}
        for task in as_completed(tasks):
            job = tasks.pop(task)
            try:
                item = task.result()
            except Exception:
                print("Failed fetch",job[1],traceback.format_exc(),flush=True)
                failures += 1
                completed += 1
                continue
            pending[cpu.submit(process,item)] = job
            for f in list(pending):
                if f.done():
                    check(f)
            if len(pending) > 5*processes:
                check(next(as_completed(pending)))
        for f in as_completed(pending):
            check(f)
    report()
    if failures:
        raise SystemExit(1)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("selection",choices=["prefetch","matches","extra"])
    parser.add_argument("--workers",type=int,default=5)
    parser.add_argument("--processes",type=int,default=7)
    parser.add_argument("--limit",type=int)
    parser.add_argument("--start",type=int,default=0)
    parser.add_argument("--step",type=int,default=1)
    parser.add_argument("--log",default="progress")
    run(**vars(parser.parse_args()))
