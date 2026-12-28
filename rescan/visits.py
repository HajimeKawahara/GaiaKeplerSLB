"""Check predicted passages in TESS and Gaia G photometry."""
import io
import json
import shutil
import zipfile

from astropy.io import fits
from astropy.wcs import WCS
import numpy as np

from joint import inputs, visits
from slb.archive import DATA, ROOT, TESS, digest, get, rows, write
from slb.other_epochs import tic, fit
from koifp.light import mad
from .lens import KIC, configure
from .search import OUT


def fixed():
    """Compare exact Kepler or K2 repeat times with independent TESS photometry."""
    tests = {"249234732-P1": ("tars", [11, 38, 91]), "12254688-P1": ("qlp", [41, 56]),
             "7190639-P1": ("qlp", [14])}
    ids = {r["clock"]: r["source_id"] for r in rows(OUT/"locked.csv")}
    tics = {(r["source_id"], r["number"]): int(r["tic_id"])
            for r in rows(TESS/"catalogs/selection6/kepler_targets.csv") if r["matched"] == "True"}
    for r in rows(OUT/"periodic.csv"):
        key = r["clock"]
        if key not in tests:
            continue
        tic_id = tics[ids[key], r["number"]]
        c, p, w = (float(r[x]) for x in ("shape_center", "period", "shape_duration"))
        tag, sectors = tests[key]
        for sector in sectors:
            name = f"hlsp_{tag}_tess_ffi_s{sector:04d}-{tic_id:016d}_tess_v01_"
            file = TESS/"data/raw/lightcurves"/(name+("lc.fits" if tag == "tars" else "llc.fits"))
            with fits.open(file) as hd:
                d = hd[1].data
                assert hd[0].header["TICID"] == tic_id and hd[1].header["BJDREFI"] == 2457000
                column = next(k for k in ("KSPSAP_FLUX", "DET_FLUX", "FLUX") if k in d.names)
                y = d[column].astype(float)
                use = np.isfinite(d["TIME"]+y)
                if "QUALITY" in d.names:
                    use &= d["QUALITY"] == 0
                t, y = d["TIME"][use]+2167., (y[use]-1.)*1e6
            mid = c+p*round((np.median(t)-c)/p)
            a = np.searchsorted(t, np.r_[t, mid][:, None]+w*np.arange(-1.5, 2., 1.))
            n = np.diff(a, axis=1)
            f = np.diff(np.r_[0., np.cumsum(y)][a], axis=1)/n.clip(min=1)
            excess = f[:, 1]-.5*(f[:, 0]+f[:, 2])
            ok = n.min(axis=1)*np.median(np.diff(t)) >= .7*w
            others = ok[:-1] & (abs(t-mid) > 2*w)
            rec = dict(clock=key, tic=tic_id, sector=sector, product=file.name, column=column, sha256=digest(file),
                       bkjd=mid, days=w, nearest=np.min(abs(t-mid)), samples=n[-1, 1], covered=ok[-1])
            if ok[-1]:
                ref = excess[:-1][others]
                rec.update(ppm=excess[-1], scatter=mad(ref), controls=len(ref), percentile=np.mean(ref<excess[-1]))
            yield rec


def calibration(h, col, row):
    visits.tess.ROOT, visits.tess.RAW = ROOT, inputs.RAW
    name = f'cam{h["CAMERA"]}_ccd{h["CCD"]}'
    src, dst = TESS/"data/raw/prf", inputs.RAW/"prf"
    shutil.copytree(src/"start_s0004"/name, dst/"start_s0004"/name, dirs_exist_ok=True)
    shutil.copy(src/f"start_s0004_{name}.html", dst)
    return visits.tess.get_prf(h["CAMERA"], h["CCD"], h["SECTOR"], col, row)[:2]


def check(q, width, peak):
    source = inputs.STARS[KIC]
    folder = DATA/"targets"/source["source_id"]
    x, y = [round(float(source[k]), 6) for k in ("ra", "dec")]
    target, mag = tic(folder, x, y)
    base = "https://mast.stsci.edu/tesscut/api/v0.1/"
    params = f"ra={x:.6f}&dec={y:.6f}"
    catalog = get(base+"sector?"+params, folder/"tess.json")
    sectors = sorted({int(v["sector"]) for v in json.loads(catalog.read_text())["results"]})
    union = np.zeros(len(q), bool)
    for s in sectors:
        url = base+f"astrocut?{params}&x=11&y=11&units=px&sector={s}"
        file = get(url, folder/f"s{s}.zip", timeout=240)
        with zipfile.ZipFile(file) as z, fits.open(io.BytesIO(z.read(z.namelist()[0]))) as hd:
            d, h = hd[1].data, hd[1].header
            assert h["SECTOR"] == s and h["BJDREFI"] == 2457000 and h["TIMESYS"] == "TDB"
            xy = WCS(hd[2].header, naxis=2).all_world2pix([[x, y]], 0)[0]
            col, row = [h["1CRV4P"], h["2CRV4P"]]+xy
            rec = dict(number=KIC, tic=target, tmag=mag, sector=s, col=col, row=row, sha256=digest(file))
            if not (45 <= col <= 2092 and 1 <= row <= 2048):
                yield dict(rec, status="off_silicon")
                continue
            ok = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
            ok &= (np.isfinite(d["FLUX"]+d["FLUX_ERR"]) & (d["FLUX_ERR"] > 0)).all(axis=(1, 2))
            t, cad = d["TIME"][ok]+2167., h["TIMEDEL"]
            assert np.all(np.diff(t) > 0)
            centers = q[:, 1]+q[:, 0]*np.rint((np.median(t)-q[:, 1])/q[:, 0])
            n = np.searchsorted(t, centers+width/2)-np.searchsorted(t, centers-width/2)
            covered = (n*cad >= .7*width)
            union |= covered
            prf, refs = calibration(h, col, row)
            scale = 10.**(.4*(20.44-mag))*1.e-6*peak
            result = fit(t, d["FLUX"][ok], d["FLUX_ERR"][ok], prf.locate(*xy, (11, 11)), cad, width, scale)
            yield dict(rec, status="searched", first=t.min(), last=t.max(), samples=len(t), width=width,
                       probability=covered.mean(), peak_ppm=peak, **result,
                       prf_hashes=" ".join(r["sha256"] for r in refs))
    yield dict(number=KIC, tic=target, status="union", probability=union.mean())


def projected(d, h, xy, mag):
    col, row = [h["1CRV4P"], h["2CRV4P"]]+xy
    assert 45 <= col <= 2092 and 1 <= row <= 2048
    ok = (d["QUALITY"] == 0) & np.isfinite(d["TIME"])
    ok &= (np.isfinite(d["FLUX"]+d["FLUX_ERR"]) & (d["FLUX_ERR"] > 0)).all(axis=(1,2))
    prf, refs = calibration(h, col, row)
    f = d["FLUX"][ok].astype(float)
    err = np.median(d["FLUX_ERR"][ok], axis=0).ravel()
    p = prf.locate(*xy, (11,11)).ravel()/err
    ref = np.median(f, axis=0)
    dy, dx = np.gradient(ref)
    i, j = np.indices(ref.shape)
    design = np.stack([np.ones_like(ref), i, j, dx, dy]).reshape(5,-1).T/err[:,None]
    u = p-design@np.linalg.lstsq(design, p, rcond=None)[0]
    flux = (f-ref).reshape(len(f),-1)@(u/(u@p)/err)
    scale = 1.e6/10**(.4*(20.44-mag))
    return (d["TIME"][ok].astype(float)+2167., flux*scale, scale/np.linalg.norm(u),
            " ".join(v["sha256"] for v in refs))


def inverted_visits():
    """Fixed-time check of the inverted candidate outside the orbit census."""
    from slb.catalog import targets
    from scripts.pixels.tic52869343 import contrast
    k = 9632829
    stars = targets()
    ra, dec = [stars[key][stars.number == k].item() for key in ("ra", "dec")]
    clocks = [r for r in rows(OUT/"invpc_gaia.csv") if r["event"] in ("009632829-01", "9632829-F5")]
    width = float(next(r for r in rows(OUT/"invpc_periods.csv") if r["clock"] == "9632829-F2")["width"])
    sid = clocks[0]["source_id"]
    gaia = visits.epochs(sid, "EPOCH_PHOTOMETRY")
    g = [r for r in rows(gaia) if r["g_obs_time"] and r["g_flux"] and float(r["g_flux_error"]) > 0]
    times = visits.bk(np.array([float(r["g_obs_time"]) for r in g]))
    for r in clocks:
        c, p = float(r["bkjd"]), float(r["period"])
        dt = (times-c+.5*p)%p-.5*p
        j = abs(dt).argmin()
        yield dict(number=k, status="Gaia G", event=r["event"], days=width, sha256=digest(gaia),
                   samples=len(g), core=sum(abs(dt)<width/2), nearest=dt[j],
                   error_ppm=1.e6*float(g[j]["g_flux_error"])/float(g[j]["g_flux"]))
    folder = DATA/"targets"/sid
    x, y = round(ra, 6), round(dec, 6)
    target, mag = tic(folder, x, y)
    base = "https://mast.stsci.edu/tesscut/api/v0.1/"
    params = f"ra={x:.6f}&dec={y:.6f}"
    catalog = get(base+"sector?"+params, folder/"tess.json")
    for s in sorted({int(v["sector"]) for v in json.loads(catalog.read_text())["results"]}):
        url = base+f"astrocut?{params}&x=11&y=11&units=px&sector={s}"
        file = get(url, folder/f"s{s}.zip", timeout=240)
        with zipfile.ZipFile(file) as z, fits.open(io.BytesIO(z.read(z.namelist()[0]))) as hd:
            d, h = hd[1].data, hd[1].header
            assert h["SECTOR"] == s and h["BJDREFI"] == 2457000 and h["TIMESYS"] == "TDB"
            xy = WCS(hd[2].header, naxis=2).all_world2pix([[x,y]], 0)[0]
            col, row = [h["1CRV4P"], h["2CRV4P"]]+xy
            info = dict(number=k, tic=target, tmag=mag, sector=s, col=col, row=row, sha256=digest(file))
            if not (45 <= col <= 2092 and 1 <= row <= 2048):
                yield dict(info, status="off_silicon")
                continue
            t, yflux, err, refs = projected(d, h, xy, mag)
            cad = h["TIMEDEL"]
        for r in clocks:
            c, p = float(r["bkjd"]), float(r["period"])
            for half in (.62, .9, 1.5):
                control = []
                for mid in np.arange(t[0], t[-1], .055):
                    if abs((mid-c+.5*p)%p-.5*p) > 2*width:
                        m, _ = contrast(t, mid, cad, width, half, 2)
                        if m is not None:
                            control.append(m.w@yflux[m.sl])
                for n in range(int(np.ceil((t[0]-c)/p)), int(np.floor((t[-1]-c)/p))+1):
                    mid = c+n*p
                    m, cnt = contrast(t, mid, cad, width, half, 2)
                    rec = dict(info, event=r["event"], cycle=n, bkjd=mid, half=half, samples=len(t),
                               core=cnt["core"], days=width, controls=len(control), prf_hashes=refs)
                    if m is None:
                        yield dict(rec, status="sparse")
                    else:
                        yield dict(rec, status="TESS", ppm=m.w@yflux[m.sl], error_ppm=err*m.norm,
                                   scatter=mad(np.array(control)))


def sector75():
    """Test two conditional Kepler ephemerides at an observed TESS epoch."""
    from slb.other_epochs import contrast
    from .review import load
    candidates = {r["clock"]: r for r in load("periodic")}
    r = candidates["9654385-P2"]
    a = next(v for v in load("extra_sb1") if v["event"]=="R8677016-3-n+7")
    b = next(v for v in load("rolling_events") if v["event"]==a["event"])
    tests = [(r["clock"], r["shape_center"], r["period"], 5, r["shape_duration"]),
             (a["event"], b["bkjd"], a["locked_P"], 15, b["days"])]
    stars = {v["number"]:v for v in rows(inputs.CAT/"matches.csv")}
    for event, epoch, period, cycles, days in tests:
        k = int(event.lstrip("R").split("-")[0])
        star = stars[str(k)]
        folder = DATA/"targets"/star["source_id"]
        folder.mkdir(parents=True, exist_ok=True)
        x,y = (round(float(star[q]),6) for q in ("ra","dec"))
        target, mag = tic(folder,x,y)
        c, w = float(epoch)+cycles*float(period), float(days)
        rec = dict(event=event, number=k, tic=target, sector=75, bkjd=c, period=period, cycle=cycles, days=w)

        def measure(t, y, label, file, **metadata):
            half = 2.5*w
            cad = np.median(np.diff(t))
            def value(mid):
                trial,_ = contrast(t,mid,cad,w,half,2)
                return trial.w@y[trial.sl] if trial else np.nan
            ref = [value(u) for u in np.arange(t.min()+half,t.max()-half,.05) if abs(u-c)>2*w]
            ref = np.array(ref)[np.isfinite(ref)]
            return dict(rec, method=label, product=file.name, sha256=digest(file), samples=len(t),
                        ppm=value(c), scatter=mad(ref), controls=len(ref), **metadata)

        digits = str(target).zfill(16)
        name = f"hlsp_qlp_tess_ffi_s0075-{digits}_tess_v02_llc.fits"
        base = "https://archive.stsci.edu/hlsps/qlp/s0075/"+"/".join(digits[i:i+4] for i in range(0,16,4))
        files = [get(base+"/"+name, folder/name)]
        if k==8677016:
            files.append(TESS/"data/raw/lightcurves"/f"hlsp_tars_tess_ffi_s0075-{digits}_tess_v01_lc.fits")
        for file in files:
            with fits.open(file) as hd:
                assert hd[0].header["TICID"]==target and hd[1].header["BJDREFI"]==2457000
                d = hd[1].data
                for col in ("FLUX", "DET_FLUX", "DET_FLUX_SML", "DET_FLUX_LAG", "SAP_FLUX"):
                    if col in d.names:
                        use = np.isfinite(d["TIME"]+d[col])
                        if "QUALITY" in d.names:
                            use &= d["QUALITY"]==0
                        yield measure(d["TIME"][use]+2167., (d[col][use].astype(float)-1)*1e6, col, file)

        url = f"https://mast.stsci.edu/tesscut/api/v0.1/astrocut?ra={x:.6f}&dec={y:.6f}&x=11&y=11&units=px&sector=75"
        file = get(url,folder/"s75.zip",timeout=240)
        with zipfile.ZipFile(file) as z, fits.open(io.BytesIO(z.read(z.namelist()[0]))) as hd:
            d, h = hd[1].data, hd[1].header
            assert h["SECTOR"]==75 and h["BJDREFI"]==2457000 and h["TIMESYS"]=="TDB"
            xy = WCS(hd[2].header,naxis=2).all_world2pix([[x,y]],0)[0]
            t, flux, _, refs = projected(d, h, xy, mag)
            yield measure(t, flux, "PRF", file, prf_hashes=refs)


if __name__ == "__main__":
    configure()
    visits.OUT = OUT
    write(OUT/"repeat_tess.csv", list(fixed()))
    write(OUT/"sector75.csv", list(sector75()))
    write(OUT/"invpc_visits.csv", list(inverted_visits()))
    write(OUT/"lens_gaia_g.csv", list(visits.gaia(KIC)))
    with np.load(OUT/f"{KIC}.npz") as posterior:
        q = posterior["q"]
    values = {r["parameter"]: float(r["p50"]) for r in inputs.rows(OUT/"lens_posterior.csv")}
    write(OUT/"lens_tess.csv", list(check(q, values["lens_duration_h"]/24, values["net_ppm"])))
