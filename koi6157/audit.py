"""Cross-check local fits, sign enumeration and propagation to the orbit."""
import json
import numpy as np
from slb.archive import rows, save
from .data import OUT, JOINT, WORK, C, KIC, box, series


def run():
    errors = []
    for r in rows(OUT/"events.csv"):
        if r["clock"]!="KOI" or r["band"]!="PDCSAP_FLUX":
            continue
        n = int(r["cycle"])
        t,y = series(n+2)
        k = abs(t-C[n])<.5
        x = t[k]-C[n]
        if n==5:
            assert not r["depth_ppm"] and not box(t[k]-C[n]).any()
            continue
        # Direct regression with the box as the fourth design column.
        a = np.c_[x**0,x,x*x,-box(x)]
        errors.append(abs(np.linalg.lstsq(a,y[k],rcond=None)[0][3]-float(r["depth_ppm"])))
    assert len(errors)==14 and max(errors)<1e-7

    # Independent matrix multiplication over all sign patterns, with one
    # common bound for both durations and no branch or subset enumeration.
    r = list(rows(OUT/"randomization.csv"))
    limit = float(r[-1]["local_max"])
    pool = np.vstack([np.load(WORK/f"bound_{u['hours']}.npy") for u in r[:2]])
    pool = pool[np.sum(abs(pool), axis=1)>=limit-1e-7]
    count = 0
    for k in range(0,2**18,1024):
        signs = 1.-2.*((np.arange(k,k+1024)[:,None]>>np.arange(18))&1)
        count += int(np.sum((signs@pool.T).max(axis=1)>=limit-1e-7))
    assert count==int(r[-1]["exceed"])

    base,cut = rows(OUT/"mask.csv")
    prior, = [v for v in rows(JOINT/"rear_checks.csv")
              if v["number"]==str(KIC) and v["variant"]=="base"]
    assert abs(float(base["log_ratio"])-float(prior["log_eclipse"]))<1e-8
    assert int(base["exposures"])-int(cut["exposures"])==124
    orbit = json.loads((OUT/"orbit.json").read_text())
    assert orbit["both_rear"]==orbit["masked_front_points"]==0
    result = dict(max_regression_difference_ppm=max(errors),tested_clocks=len(pool),
                  sign_patterns=2**18, dense_exceed=count, original_log_ratio=float(base["log_ratio"]),
                  absolute_period_change_s=86400*abs(float(base["period_d"])-float(cut["period_d"])))
    save(OUT/"verification.json",result)
    print(result)


if __name__=="__main__":
    run()
