"""Targeted checks after the blind search. Reference times are never passed to the detector."""
import numpy as np
from .archive import DATA, RESULTS, kepler_tars, rows, write, save
from .pulse import clean, light, sections
from .pixels import CAD, ROLLING, check, motion_slices, read, shape

OUT = RESULTS/"pilot"
# Approximate centers from Kawahara et al. (2018), Figs. 2, 4 and A2.
# For KOI-54 use 12 cycles from Welsh et al. (2011), Table 2.
FP = {8622134: [(5,505.55,1.2),(9,880.3,1.2),(13,1254.78,1.2)],
      6522276: [(9,809.19,.8),(17,1577.74,.8)],
      1429653: [(9,872.247,1.2)], 8112039: [(8,270.549+12*41.805,1.2)]}
FP[8557406] = FP[8622134]


def raw(n, files):
    for name,sha,src in sections(DATA/files[n],n):
        d,info = light.extract(src,dict(mission="Kepler",number=n),0)
        d["time"] += 2167.
        info.update(number=n,mission="Kepler",product=name)
        yield info,d


def rv_null():
    """Illustrative edge-on circular prediction, no fitted RV parameters except the offset."""
    # Kawahara et al. Table 2. Only derived differences are retained in the report.
    p,c = 768.55,809.19
    t = np.array([2457909.8662,2457936.8072,2458020.7883])-2454833
    v,sigma = np.array([.17,0,.02]),np.array([.1,.15,.15])
    def residual(x):
        return np.sum(((x-np.average(x,weights=1./sigma**2))/sigma)**2)
    models = []
    for m2 in (.2,.6):
        k = (m2**3/(1+m2)**2/(1.036149e-7*p))**(1/3)
        rv = -k*np.sin((t-c)*2*np.pi/p)
        models.append(dict(companion_mass=m2,primary_mass=1.,k_kms=k,span_kms=np.ptp(rv),
                           chi2=residual(v-rv)))
    return dict(period=p,assumed_bkjd=c,observed_span_kms=np.ptp(v),
                null_chi2=residual(v),dof=2,circular=models)


def heartbeat(files,blind):
    """Compare a fixed periastron tide proxy with the best of six lens templates."""
    p,epoch,e = 41.8050,270.549,.8335
    pieces = []
    for info,d in raw(8112039,files):
        use = light.which(d)
        if not use.any():
            continue
        t = d["time"][use]
        f = d["pdc"][use]
        dt = t-epoch-np.rint((t-epoch)/p)*p
        pieces.append(np.column_stack((dt,(f/np.median(f)-1.)*1.e6)))
    dt,y = np.vstack(pieces).T
    def fit(x):
        m = abs(dt)<3
        z = np.column_stack((np.ones_like(dt),dt,dt**2,x))
        pars = np.linalg.lstsq(z[m],y[m],rcond=None)[0]
        return np.sqrt(np.mean((y[m]-z[m]@pars)**2)),pars
    mean = dt*2*np.pi/p
    anomaly = mean.copy()
    for _ in range(12):
        anomaly -= (anomaly-e*np.sin(anomaly)-mean)/(1-e*np.cos(anomaly))
    tide = ((1-e)/(1-e*np.cos(anomaly)))**3
    rms,coeff = fit(tide)
    loss = []
    for w in (.12,.2,.32,.5,.8,1.2):
        for c in np.arange(-.25,.251,.02):
            loss.append((fit(shape(dt,c,w))[0],w,c))
    lens,width,delay = min(loss)
    # Full-orbit residual amplitude at the two reported stellar oscillation frequencies.
    outer = abs(dt)>2.
    def harmonic(k):
        x = mean[outer]*k
        a,b,_ = np.linalg.lstsq(np.column_stack((np.cos(x),np.sin(x),np.ones_like(x))),
                                y[outer],rcond=None)[0]
        return np.hypot(a,b)
    hits = [r for r in blind if r["number"]=="8112039" and r["sign"]=="1"
            and abs((float(r["bkjd"])-epoch+p/2)%p-p/2)<=float(r["duration_days"])/2]
    return dict(period=p,periastron_bkjd=epoch,eccentricity=e,inclination_deg=5.50,
                blind_events=len(hits),tide_rms_ppm=rms,tide_ppm=coeff[-1],
                lens_rms_ppm=lens,lens_width=width,lens_delay=delay,
                harmonic_90_ppm=harmonic(90),harmonic_91_ppm=harmonic(91))


def main():
    files = kepler_tars()
    blind = list(rows(OUT/"peaks.csv"))
    selected = dict(FP)
    for q in rows(OUT/"windows.csv"):
        n = int(q["number"])
        if q["sign"]=="1" and q["section"] and (n!=3342467 or q["matched"]=="True"):
            width = .2 if n==3342467 else .8
            selected.setdefault(n,[]).append((int(q["section"]),float(q["expected_bkjd"]),width))
    records,track = [],[]
    for n,visits in selected.items():
        for info,d in raw(n,files):
            sec = info["section"]
            for s,c,w in visits:
                if s!=sec:
                    continue
                admit = ROLLING if n in (8622134,8557406) else 16 if (n,s)==(8145411,12) else 0
                selected_pixels = light.which(d,False) & ((d["flags"] & ~admit)==0)
                v = read(info,admit,d["cadence"][selected_pixels])
                dt = abs(d["time"]-c)<w/2
                a = d["flags"][dt]
                row,image = check(v,c,w)
                peaks = [r["event"] for r in blind if int(r["number"])==n and r["sign"]=="1"
                         and abs(float(r["bkjd"])-c)<=float(r["duration_days"])/2]
                result = dict(number=n,section=s,bkjd=c,width=w,blind=" ".join(peaks),
                      channel=info["channel"],window=len(a),flagged=np.sum(a!=0),
                      rolling=np.sum((a&ROLLING)!=0),allowed=admit,**row)
                records.append(result)
                if n==1429653:
                    track = motion_slices(v,c,w,7)
                print(n,s,peaks,row["status"],round(row.get("sum_z",0.),1),flush=True)
    assert len(records)==sum(map(len,selected.values()))
    write(OUT/"pixels.csv",records)
    write(OUT/"comet.csv",track)
    result = clean(dict(kic6522276=rv_null(),kic8112039=heartbeat(files,blind)))
    save(OUT/"comparisons.json",result)
    print(result)


if __name__=="__main__":
    main()
