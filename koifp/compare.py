"""Stress test the short local baselines around repeating dimming events."""
import numpy as np

from slb.archive import rows, write
from .inputs import OUT, sample
from .light import CAD, curve
from .gaia import solve, source, velocity


def folded(k, period, c, d, half):
    t, p, s, n, q = curve(k)
    cycle = np.rint((t-c)/period)
    x = t-c-cycle*period
    y = np.full_like(t, np.nan)
    excess = []
    for u in np.unique(cycle):
        b = (cycle==u) & (abs(x)<half)
        if min((b & (x<-.6*half)).sum(), (b & (x>.6*half)).sum())<5 or np.ptp(q[b]):
            continue
        out = b & (abs(x)>.6*half)
        y[b] = p[b]-np.polyval(np.polyfit(x[out], p[out], 2), x[b])
        if (b & (abs(x)<d/2)).sum()>=.6*d/CAD:
            excess.append(y[b & (abs(x)<d/2)].mean())
    sl = np.isfinite(y)
    grid = np.arange(-half, half, .04)
    med = np.array([np.median(y[a]) if (a:=sl & (abs(x-u)<.02)).any() else np.nan for u in grid])
    r = dict(kic=k, period=period, center=c, duration=d, half=half, visits=len(excess),
             center_ppm=np.median(excess), positive=sum(v>0 for v in excess),
             peak_ppm=np.nanmax(med), minimum_ppm=np.nanmin(med), minimum_d=grid[np.nanargmin(med)])
    return r, grid, med


def benchmark(k, sid, P, c):
    s = source(sid)
    t, v, e = velocity(sid)
    g = float(s["logg"])
    # A deliberately generous WD estimate at r=2a, ignoring occultation.
    # Evaluate it at a specified primary mass. Stellar parameters are uncertain.
    m1, m2 = 1., 1.4
    radius = np.sqrt(m1*27400/10**g)
    a = ((m1+m2)*(P/365.25)**2)**(1/3)
    upper = 1e6 * 8*1.476625*m2*(2*a*149597870.7)/(695700*radius)**2
    r = dict(kic=k, source_id=sid, period=P, bkjd=c, gravity=g, radius_at_1msun=radius,
             max_uniform_ppm=upper, valid=len(t))
    if len(t)>=6:
        f = -np.sin(2*np.pi*(t-c)/P)
        b, chi, cov = solve(np.c_[np.ones(len(t)), f], v, e)
        r.update(K=b[1], K_err=np.sqrt(cov[1,1]*max(1., chi/(len(t)-2))),
                 gamma=b[0], scatter=np.std(v), chi=chi)
    return r


def run():
    ids = {int(r["kic"]):r["source_id"] for r in rows(OUT/"counterparts.csv")}
    signals, tests = [], []
    for k in (4634135, 9328641, 8374741, 8743244, 6600492, 10467815, 4856592, 3558803):
        koi = next(r for r in sample() if int(r["kepid"])==k)
        if k in (4856592,3558803):
            P,c = {4856592:(33.591,288.266),3558803:(46.664,229.856)}[k]
        elif k == 10467815:
            c, P = float(koi["koi_time0bk"]), float(koi["koi_period"])
        else:
            x = next(r for r in rows(OUT/"repeats.csv") if int(r["kic"])==k)
            P, c, d = [float(x[key]) for key in ("period", "epoch", "days")]
        if k in (4634135,9328641):
            P = float(koi["koi_period"])
            for half in (1.2, 2.7, 5.3):
                tests.append(folded(k, P, c, d, half)[0])
        signals.append(benchmark(k, ids[k], P, c))
    write(OUT/"baseline.csv", tests)
    write(OUT/"stellar.csv", signals)


if __name__=="__main__":
    run()
