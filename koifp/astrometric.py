"""Free-phase circular astrometric screen at the photometric candidate periods."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
from slb.archive import rows, write
from slb.astrometry import transit_means
from .gaia import solve
from .inputs import OUT


def candidates():
    tests = defaultdict(list)
    for r in rows(OUT/"periodic.csv"):
        k, P = int(r["kic"]), float(r["period"])
        if (not r["eb_period"] and P >= 15 and float(r["shape_duration"]) < .04*P
                and int(r["clear"]) >= 2 and all(abs(p-P)>.0001*P for p in tests[k])):
            tests[k].append(P)
    for r in rows(OUT/"isolated.csv"):
        if r["pixel_ok"] == "True" and r["sample"] in ("primary","history"):
            tests[int(r["kic"])]
    for k, P in ((9449320, 88.91318664), (10389280, 358.8042023), (2161250, 1222.),
                 (5019567, 62.407), (3958301, 387.56519), (8821936, 371.51852),
                 (9328641, 33.3239576), (4634135, 63.9005941),
                 (8381693, 21.5702917), (7622059, 10.4032399)):
        tests[k].append(P)
    return tests


def check(k, sid, periods):
    t, y, e, X, n = transit_means(sid)
    b, base, cov = solve(X, y, e)
    noise = np.sqrt(base/(len(y)-5))
    info = dict(kic=k, source_id=sid, visits=len(t), observations=n, scale=noise,
                five_parameter_px=b[-1], px_error=np.sqrt(cov[-1,-1])*max(1., noise))
    tests = []
    for P in periods:
        phase = 2*np.pi*(t-t.mean())/P
        A = np.column_stack([X, X[:, :2]*np.sin(phase[:, None]), X[:, :2]*np.cos(phase[:, None])])
        c, chi, C = solve(A, y, e)
        sigma = max(1., np.sqrt(chi/(len(y)-9)))
        px_err = np.sqrt(C[4,4])*sigma
        major, minor = np.linalg.svd(c[-4:].reshape(2,2), compute_uv=False)
        se = np.sqrt(np.linalg.eigvalsh(C[-4:, -4:]).max())*sigma
        # This benchmark only applies to a dark companion and a modest-mass primary.
        ref = .2*(P/365.25)**(2/3)/(1.5+.2)**(2/3)*max(0., c[4]-3*px_err-.05)
        tests.append(dict(kic=k, period=P, parallax=c[4], px_error=px_err, major=major,
                          minor=minor, max_axis_se=se, benchmark=ref,
                          deficit=(ref-major)/se, gain=(base-chi)/sigma**2))
    return info, tests


def run():
    x = {int(r["kic"]):r for r in rows(OUT/"counterparts.csv")}
    tests = candidates()
    screen, stars = [], []
    with ThreadPoolExecutor(3) as pool:
        tasks = {}
        for k, pp in tests.items():
            r = x[k]
            if float(r["distance_arcsec"] or 100)>1 or not abs(float(r["kp_minus_g"] or 100))<1:
                stars.append(dict(kic=k, status="uncertain_match"))
            else:
                tasks[pool.submit(check, k, r["source_id"], pp)] = k
        for i, future in enumerate(as_completed(tasks), 1):
            k = tasks[future]
            try:
                star, lines = future.result()
            except Exception as err:
                print("Missing", k, type(err).__name__, str(err)[:150], flush=True)
                stars.append(dict(kic=k, status="unavailable"))
            else:
                stars.append(dict(star, status="fit"))
                screen.extend(lines)
            print(i, "/", len(tasks), k, flush=True)
    write(OUT/"positions.csv", sorted(stars, key=lambda x:x["kic"]))
    write(OUT/"circular.csv", sorted(screen, key=lambda x:(x["kic"], x["period"])))


if __name__ == "__main__":
    run()
