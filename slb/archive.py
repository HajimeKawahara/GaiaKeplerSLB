"""Fetch public archive products and keep payloads outside the evidence graph."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import csv
import hashlib
import json
import os
import re
import threading
import time

import requests

ROOT = Path(__file__).resolve().parents[1]
TESS = Path(os.getenv("GAIATESS", ROOT.parent / "GaiaTessSLB"))
PREVIOUS = TESS / "results/selection6_search_20261223"
DATA = ROOT / "data"
CACHE = ROOT / "cache"
RESULTS = ROOT / "results"
MAST = "https://archive.stsci.edu/pub/"
DR4 = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
CONTROLS = (3342467, 3835482, 6233093, 12254688, 8145411)
COMPARISONS = (8622134, 6522276, 1429653, 8112039)
PILOT = CONTROLS + COMPARISONS
LOCAL = threading.local()


def digest(file, algo="sha256"):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, algo).hexdigest()


def save(file, obj):
    file.parent.mkdir(parents=True, exist_ok=True)
    tmp = file.with_suffix(file.suffix + ".tmp")
    tmp.write_text(json.dumps(obj, allow_nan=False, indent=2) + "\n")
    tmp.replace(file)


def rows(file):
    with file.open(newline="") as stream:
        yield from csv.DictReader(stream)


def write(file, items, fields=None):
    file.parent.mkdir(parents=True, exist_ok=True)
    tmp = file.with_suffix(file.suffix + ".tmp")
    with tmp.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fields or dict.fromkeys(k for r in items for k in r),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)
    tmp.replace(file)


def get(url, file, expected=None, timeout=120):
    """Cache atomically, with bounded retries. Compare published checksums where available."""
    algo = "md5" if expected and len(expected) == 32 else "sha256"
    if file.is_file() and (not expected or digest(file, algo) == expected):
        return file
    file.parent.mkdir(parents=True, exist_ok=True)
    if not hasattr(LOCAL, "session"):
        LOCAL.session = requests.Session()
    tmp = file.with_name(f"{file.name}.{os.getpid()}.{threading.get_ident()}.part")
    for attempt, delay in enumerate((0, 3, 12, 40)):
        time.sleep(delay)
        try:
            with LOCAL.session.get(url, stream=True, timeout=(15, timeout)) as response:
                if response.status_code == 429:
                    time.sleep(max(60, int(response.headers.get("Retry-After", 60))))
                response.raise_for_status()
                with tmp.open("wb") as stream:
                    for block in response.iter_content(256 * 1024):
                        stream.write(block)
            if not tmp.stat().st_size or (expected and digest(tmp, algo) != expected):
                raise ValueError(f"Bad download {url}")
            tmp.replace(file)
            return file
        except (requests.RequestException, ValueError) as error:
            if attempt == 3 or getattr(getattr(error, "response", None), "status_code", 0) == 404:
                raise


def mast(path, sha=None):
    old = PREVIOUS / "kepler_light/archive" / path
    if sha and old.is_file() and digest(old) == sha:
        return old
    try:
        return get(MAST + path, DATA / path, sha)
    except requests.RequestException:
        if not path.startswith("k2/"):
            raise
        api = "https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:K2/url/missions/"
        return get(api + path, DATA / path, sha)


def kepler_tars():
    file = mast("kepler/lightcurves/lc_tars.txt")
    return {int(path.split("/")[1]): "kepler/lightcurves/" + path
            for path in file.read_text().splitlines()}


def pilot():
    targets = kepler_tars()
    with ThreadPoolExecutor(3) as pool:
        for path in pool.map(mast, [targets[k] for k in PILOT + (8557406,)]):
            print(path.name, path.stat().st_size, digest(path), flush=True)


def lists():
    urls = ["k2/catalogs/k2_ktc_epic_science_v.csv.gz",
            "kepler/catalogs/kepler_ktc_kic_science_v.csv.gz",
            "kepler/lightcurves/lc_tars.txt", "kepler/lightcurves/checksums.md5"]
    index = get(
        MAST + "k2/lightcurves/", DATA / "k2/lightcurves/index.html")
    urls += ["k2/lightcurves/" + name for name in re.findall(
        r'href="(ktwo_lightcurves_manifest_c\d+\.sha256)"', index.read_text())]
    with ThreadPoolExecutor(3) as pool:
        for path in pool.map(mast, urls):
            print(path.name, path.stat().st_size, digest(path), flush=True)


if __name__ == "__main__":
    import sys
    {"pilot": pilot, "lists": lists}[sys.argv[1]]()
