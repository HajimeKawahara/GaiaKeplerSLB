"""Score the saved blind peaks. Fit published centers as separate diagnostics."""
import json
import numpy as np

from .archive import CACHE, CONTROLS, DATA, RESULTS, ROOT, digest, kepler_tars, rows, save, write
from .pulse import checkpoint, fast, load


def references():
    for line in (ROOT/"README.md").read_text().splitlines():
        if line.startswith("| ") and line.split("|")[1].strip().isdigit():
            _, k, _, period, epoch, count, *_ = line.split("|")
            if int(k) in CONTROLS:
                yield int(k), float(period), float(epoch), int(count)


def score(number, path, period, epoch, sign, blind):
    record = json.loads(checkpoint(path).read_text())
    ref = {r["section"]:r["scales"] for r in record["files"] if r["status"]=="usable"}
    sections = [(info,d) for info,d in load(path, number) if info["status"]=="usable"]
    first = min(info["first"] for info,d in sections)
    last = max(info["last"] for info,d in sections)
    used = set()
    for cycle in range(int(np.ceil((first-epoch)/period)), int(np.floor((last-epoch)/period))+1):
        center = epoch + period*cycle
        row = dict(number=number, cycle=cycle, sign=sign, expected_bkjd=center,
                   status="no_section", eligible=False, matched=False)
        for info,d in sections:
            t = d["time"]
            if not t[0]<=center<=t[-1]:
                continue
            sec = info["section"]
            cad = info["cadence_days"]
            row.update(section=sec, nearest_hours=24*float(np.min(abs(t-center))))
            fits = []
            for s in ref[sec]:
                width=s["width"]
                fit=fast.fit_pulse(t,d["pdc"]/np.median(d["pdc"])-1,center,width,bin_days=cad)
                if fit and t[0]+1<=center<t[-1]-1:
                    fits.append((sign*fit["local_snr"]/s["scale"],width,fit["amplitude_ppm"]))
            if fits:
                z,w,a = max(fits)
                row.update(eligible=True,forced_z=z,forced_d=w,forced_ppm=a,status="below_cut" if z<5 else "no_peak")
            else:
                row["status"] = "edge" if min(center-t[0],t[-1]-center)<1 else "quality_or_gap"
        peaks = [p for p in blind if int(p["number"])==number and int(p["sign"])==sign
                 and p["event"] not in used and abs(float(p["bkjd"])-center)<=float(p["duration_days"])/2]
        if peaks:
            p = max(peaks,key=lambda v:abs(float(v["z"])))
            used.add(p["event"])
            row.update(event=p["event"],matched=True,z=p["z"],offset_h=24*(float(p["bkjd"])-center),
                       width_d=p["duration_days"],support=p["support"],
                       status="matched" if row["eligible"] else "matched_off_center")
        yield row


def run():
    out=RESULTS/"pilot"
    blind=list(rows(out/"peaks.csv"))
    files=kepler_tars()
    results, summary=[],[]
    for n,p,t,published in references():
        path=DATA/files[n]
        series=list(score(n,path,p,t,1,blind))
        results.extend(series)
        summary.append(dict(number=n,published=published,predicted=len(series),
                            eligible=sum(r["eligible"] for r in series),
                            matched=sum(r["matched"] for r in series),
                            matched_eligible=sum(r["matched"] and r["eligible"] for r in series),
                            supported=sum(r.get("support")=="True" for r in series)))
        if n==3342467:
            # Kruse & Agol, supplement. The occultation is 0.827 d later than half a period.
            results.extend(score(n,path,p,t+p/2+.827,-1,blind))
    assert len(summary)==5
    write(out/"controls.csv",summary)
    write(out/"windows.csv",results)
    print(*summary,sep="\n")
    print("Blind",digest(out/"peaks.csv"))


if __name__=="__main__":
    run()
