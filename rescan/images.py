"""Measure both difference images for every positive isolated pulse."""
from concurrent.futures import ThreadPoolExecutor, as_completed
from collections import defaultdict
import json
import traceback

from requests import RequestException
from koifp.pixels import prepare, test
from koifp.review import centered
from slb.archive import rows, save, write
from slb.inventory import contents, paths
from slb.pixels import read
from slb.pulse import clean
from .search import OUT, WORK, record


def selected(data):
    """Deduplicate within a sign and section, keeping the native estimate on ties."""
    unique = []
    for r in data["peaks"]:
        if not r.get("isolated"):
            continue
        same = next((x for x in unique if x["sign"] == r["sign"] and x["section"] == r["section"]
                     and abs(x["bkjd"]-r["bkjd"]) <= .5*max(x["days"], r["days"])), None)
        if same is not None:
            if same["mode"] != r["mode"]:
                same["both"] = True
            continue
        key = f'{data["number"]}-{r["section"]}-{r["mode"][0]}{r["sign"]*r["rank"]:+}'
        unique.append(dict(r, event=key, number=data["number"], both=False))
    return unique


def stamp(f):
    if f["mission"] == "Kepler":
        try:
            return prepare(f)
        except RequestException:
            pass
    return read(f)


def measure(f, events):
    a = stamp(f)
    for r in events:
        c, w = r["bkjd"], r["days"]
        result = test(a, c, w)
        row = dict(number=f["number"], section=f["section"], channel=f["channel"], event=r["event"],
                   bkjd=c, days=w, product=a.file, pixel_ok=centered(result), **result)
        yield row


def process(k):
    group = defaultdict(list)
    for r in selected(record(k)):
        if r["sign"] == 1:
            group[r["section"]].append(r)
    if not group:
        return 0
    info = contents(k)[0]
    out = [a for s, events in group.items() for a in measure(info[s][0], events)]
    save(WORK/"images"/f"{k}.json", clean(out))
    return len(out)


if __name__ == "__main__":
    paths()
    positive = [r for r in rows(OUT/"events.csv") if r["sign"] == "1"]
    stars = sorted({int(r["number"]) for r in positive})
    todo = [k for k in stars if not (WORK/"images"/f"{k}.json").exists()]
    errors, count = [], 0
    with ThreadPoolExecutor(5) as pool:
        tasks = {pool.submit(process, k): k for k in todo}
        for i, f in enumerate(as_completed(tasks), 1):
            try:
                count += f.result()
            except Exception:
                errors.append(tasks[f])
                print(tasks[f], traceback.format_exc(), flush=True)
            if i % 50 == 0 or i == len(tasks):
                print(i, len(tasks), count, "images", flush=True)
    if errors:
        raise RuntimeError(errors)
    images = {x["event"]: x for k in stars for x in json.loads((WORK/"images"/f"{k}.json").read_text())}
    assert len(images) == len(positive)
    for r in positive:
        x = images[r["event"]]
        assert all(str(x[f]) == r[f] for f in ("number", "section", "bkjd", "days", "channel"))
    write(OUT/"pixels.csv", [images[r["event"]] for r in positive])
