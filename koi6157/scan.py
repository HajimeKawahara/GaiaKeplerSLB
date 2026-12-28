"""Compare the selected ephemerides with many other clocks on this star."""
import numpy as np
from .data import C, FRONT, KOI, SECOND, OUT, WORK, write, series
from .photometry import depths

STEP, START = .001, 120.


def bank(hours):
    # Score each local fit with the off-event rms for that quarter.
    tgrid = START+STEP*np.arange(1_472_000)
    single = np.zeros(len(tgrid), dtype=np.float32)
    quarter = np.zeros(len(tgrid), dtype=np.int8)
    block = np.zeros(len(tgrid), dtype=bool)
    ref = []
    for q in range(18):
        t, y = series(q)
        left, right = np.searchsorted(tgrid, [t.min(), t.max()])
        g = tgrid[left:right]
        amp = np.concatenate([depths(t, y, a, hours/24)[0] for a in np.array_split(g, 64)])
        for c in FRONT:
            amp[abs(g-c)<2] = np.nan
        if 2 <= q <= 16:
            block[left:right] = abs(g-C[q-2])<.55
        rms = np.nanstd(amp[~block[left:right]])
        ok = np.isfinite(amp)
        single[left:right][ok] = np.clip(amp[ok]/rms, -3, 3)
        quarter[left:right][ok] = q+1
        if 2 <= q <= 16:
            epoch, period, _ = KOI if hours == KOI[2] else SECOND
            z = depths(t, y, np.array([epoch+(q-2)*period]), hours/24)[0][0]/rms
            if np.isfinite(z):
                ref.append(np.clip(z, -3, 3))
    assert len(ref)==14
    pad = (0,2_000_000-len(single))
    return np.pad(single,pad), np.pad(quarter,pad), np.pad(block,pad), sum(ref)/np.sqrt(len(ref))


def randomization(a, threshold):
    # Exact one-sided test over all sign choices, one per observing quarter.
    # Triangle inequality eliminates clocks that can never reach the threshold.
    # For each retained clock, only flips of sufficiently small contributions
    # can keep its sum above threshold.
    hit = np.zeros(2**18, bool)
    for row in a:
        margin = (abs(row).sum()-threshold+1e-7)/2
        if margin<0:
            continue
        opt = sum(1<<i for i in np.flatnonzero(row<0))
        masks, cost = np.array([opt]), np.array([0.])
        for i in np.flatnonzero(abs(row)<=margin):
            v = cost+abs(row[i])
            use = v<=margin
            masks = np.r_[masks,masks[use]^(1<<i)]
            cost = np.r_[cost,v[use]]
        hit[masks] = True
    return hit


def scan(hours):
    single, quarter, block, ref = bank(hours)
    clean = (quarter>0)&~block
    masked = single*clean
    print("hours, selected score", hours, ref, flush=True)
    records, pool = [], []
    # Sample every 0.001 d in period and 0.005 d in initial epoch.
    for lo in range(90000, 106000, 100):
        periods = np.arange(lo, lo+100)[:, None]
        phase = np.arange(0, lo+100, 5)[None, :]
        s = np.zeros((len(periods),phase.size), np.float32)
        upper = np.zeros_like(s)
        count = np.zeros_like(s, dtype=np.int8)
        all_count = np.zeros_like(count)
        for k in range(17):
            index = k*periods+phase
            s += masked[index]
            count += clean[index]
            upper += abs(single[index])
            all_count += quarter[index]>0
        valid = (phase<periods) & (count>=12)
        s = np.where(valid, s/np.sqrt(count.astype(float).clip(min=1)), 0.)
        for sign in (1, -1):
            score = s*sign
            i,j = np.unravel_index(score.argmax(), s.shape)
            records.append(dict(hours=hours, sign=sign, lower_period_d=lo*STEP, trials=valid.sum(),
                                reference=ref, max_score=score[i,j], p_d=periods[i,0]*STEP,
                                bkjd=START+phase[0,j]*STEP, events=count[i,j],
                                max_ge14=score[count>=14].max(initial=0.),
                                exceeds=int(score[i,j]>=ref)))
        # Retain the KOI windows for the randomization. Each sign pattern
        # searches the same data, gaps, weights and grid as the observed one.
        i,j = np.where((phase<periods)&(all_count>=12)&(upper >= (ref-1e-5)*np.sqrt(all_count.astype(float))))
        if len(i):
            p, t = periods[i,0], phase[0,j]
            idx = p[:,None]*np.arange(17)+t[:,None]
            a = np.zeros((len(i),19))
            np.add.at(a, (np.arange(len(i))[:,None],quarter[idx]),single[idx])
            pool.append(np.c_[p,t,a[:,1:]/np.sqrt(all_count[i,j,None].astype(float))])
    a = np.vstack(pool)
    np.save(WORK/f"bound_{hours}.npy", a[:,2:])
    score = a[:,2:].sum(axis=1)
    sel = (abs(a[:,0]-98102)<32)&(abs(a[:,1]-50330)<170)
    best = np.argmax(np.where(sel,score,-np.inf))
    peak = score[best]
    assert peak>ref
    print("survivors", len(a), "peak", peak, "at", a[best,:2], "max", score.max(),flush=True)
    meta = dict(hours=hours,fixed=ref,local_max=peak,local_period_d=a[best,0]*STEP,
                local_bkjd=START+a[best,1]*STEP,global_max=score.max(),grid_after_bound=len(a))
    return records, meta, a[:,2:]


if __name__ == "__main__":
    res = [scan(h) for h in (KOI[2],SECOND[2])]
    write(OUT/"search.csv", res[0][0]+res[1][0])
    maximum = max(item[1]["local_max"] for item in res)
    joint = np.zeros(2**18,bool)
    tests = []
    for _,meta,a in res:
        sig = randomization(a,meta["local_max"])
        assert sig[0]
        joint |= sig if meta["local_max"]==maximum else randomization(a,maximum)
        tests.append(dict(**meta,exceed=int(sig.sum()),patterns=len(sig),fraction=sig.mean()))
        print(tests[-1],flush=True)
    tests.append(dict(hours="both",local_max=maximum,exceed=int(joint.sum()),patterns=len(joint),
                      fraction=joint.mean()))
    print(tests[-1])
    write(OUT/"randomization.csv",tests)
