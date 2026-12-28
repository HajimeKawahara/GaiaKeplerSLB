"""Extra, conditional tests for the single Q8 pulse on KIC 2161250."""
import sys
from urllib.parse import urlencode

import numpy as np

from joint import al, ancillary, physical, primary, rv_checks, uv
from joint.combine import quantile, weights
from rescan.lens import KIC, configure, inputs, model
from rescan.search import OUT as SURVEY
from slb.archive import CACHE, DATA, RESULTS, digest, get, rows, write

configure()
STAR = inputs.STARS[KIC]
SID = STAR["source_id"]
NEIGHBOR = "2051797656462542336"
RAW = inputs.RAW/str(KIC)
OUT = RESULTS/str(KIC)
WORK = CACHE/"kic2161250"
WORK.mkdir(exist_ok=True)
POST = {r["parameter"]: float(r["p50"]) for r in rows(SURVEY/"lens_posterior.csv")}
CENTER = POST["front_bkjd"]


def draws():
    with np.load(SURVEY/"2161250.npz") as f:
        return f["q"], f["z"]


def orbit():
    """CCD-only orbit fits and a delete-one-group check at the Q8 clock."""
    q, z = draws()
    st = q[primary.representative(q, z)].copy()
    st[1] = CENTER
    data = model.Model(KIC).al
    data = data[data[:, 0].argsort()]
    groups = al.sc.groups(data[:, 0])
    for omit in range(-2, groups.max()+1):
        d = data[groups != omit]
        floor = .1 if omit == -2 else 0.
        kinds = ["free", "timed"] if omit >= 0 else ["free", "edge", "timed", "linear", "skydex", "median"]
        for label in kinds:
            start = st.copy()
            if label in ("skydex", "median"):
                start[0] = 1222. if label == "skydex" else POST["period_d"]
            kind = "clock" if label in ("skydex", "median") else label
            x, nll, ok = al.optimize(KIC, d, start, kind, floor)
            assert ok
            if kind == "free":
                base = nll
            p, t, h, k, ci, node, mass, px, w, f = x
            info = dict(case=label, floor_mas=floor, omitted=max(-1, omit),
                        transits=len(set(d[:, -1])), ccd=len(d), nll=nll, cost=2*(nll-base),
                        parallax_mas=px, ccd_mas=np.sqrt(w), field_mas=np.sqrt(f+floor**2))
            if kind != "linear":
                info.update(period_d=p, front_bkjd=t, h=h, k=k, e=np.hypot(h,k),
                            i_deg=np.degrees(np.arccos(-ci)), node_deg=np.degrees(node),
                            mass_proxy=mass, primary_fixed=st[6])
            yield info


def dynamics():
    write(OUT/"astrometry.csv", list(orbit()))
    print("Completed CCD fits", flush=True)
    tests, bins = rv_checks.run(KIC)
    write(OUT/"ca_tests.csv", [r for r in tests if r["sample"] != "no_valid_rv"])
    write(OUT/"ca_bins.csv", bins)
    physical.OUT = SURVEY
    tests, rear = physical.run(KIC)
    write(OUT/"two_image.csv", tests)
    write(OUT/"eclipse_accuracy.csv", rear)


def pixels():
    """Fit two signed amplitudes. Either source can vary freely in each null test."""
    from joint import centroid, masks
    from slb.inventory import paths

    paths()
    centroid.neighbors = lambda n: DATA/"targets"/SID/"neighbors.csv"
    event = next(r for r in rows(SURVEY/"events.csv") if r["event"] == "2161250-8-n+1")
    c, w = map(float, (event["bkjd"], event["days"]))
    info = inputs.contents(KIC)[0][8][0]
    st = centroid.read(info)
    noise = np.median(st.errors, axis=0)
    real, valid = masks.aligned(st, c, w, 8)
    block = np.floor((np.array([t for t, seg in valid])-st.time[0])/(3*w)).astype(int)
    q = draws()[0][::8]
    x = np.linspace(-1.6, 1.6, 1601)
    y = np.median(model.predict(q, c+x, 1, 1).sum(axis=2)/q[:, 14, None], axis=0)

    def image(t, seg, degree):
        j = np.concatenate(seg)
        dt = st.time[j]-t
        h = np.interp(dt, x, y)/y.max()
        p = st.pos[j]
        p = np.where(np.isfinite(p), p, np.nanmedian(p, axis=0))
        a = np.c_[np.vander(dt, degree+1), p-p.mean(axis=0)]
        u = h-a@np.linalg.lstsq(a, h, rcond=None)[0]
        return u@st.matrix[j]/(u@h)

    stamps = {d: np.array([image(t, m, d) for t, m in [(c, real), *valid]]) for d in (1, 2)}
    results = []
    cases = ["linear", "inverse", "no_plane", "quadratic", "toward", "away"]
    for case in cases+[f"omit_{i}" for i in range(len(noise))]:
        if case in ("linear", "inverse", "no_plane"):
            prf, wcs, path = centroid.detector(info, st, "inverse" if case == "inverse" else "linear")
            xy, light, ids = centroid.field(KIC, wcs, c)
            fit, pos, _, _ = centroid.scene(st, c, w, prf, xy, light)
        j, = np.flatnonzero(ids == NEIGHBOR)
        coords = pos[[0, j]]
        sep = np.linalg.norm(coords[1]-coords[0])
        coords += {"toward": .03, "away": -.03}.get(case, 0.)*(coords[1]-coords[0])/sep
        h = prf(coords)
        aperture = h[st.body].sum(axis=0)
        h /= aperture
        nominal = y.max()*fit["target_fraction"]
        # Keep the registration fixed while omitting one difference pixel.
        sigma = noise.copy()
        ox, oy = "", ""
        if case.startswith("omit_"):
            omit = int(case.split("_")[1])
            ox, oy = st.xy[omit]
            sigma[omit] *= 1e10
        plane = centroid.Fitter(st.xy, prf, sigma, plane=case != "no_plane").proj
        coeff = np.linalg.pinv(plane@h)@plane
        np.testing.assert_allclose(coeff@h, np.eye(2), atol=1e-8)
        images = stamps[2 if case == "quadratic" else 1]
        amps = images@coeff.T
        amps -= np.median(amps[1:], axis=0)
        lo, hi = np.quantile(amps[1:], [.025, .975], axis=0)
        # A nonzero target coefficient rejects a pure neighbor at any brightness.
        exceed = amps[1:, 0] >= amps[0, 0]
        drop = [(exceed[block != g].sum()+1)/((block != g).sum()+1) for g in np.unique(block)]
        if case == "linear":
            write(OUT/"pixel_controls.csv", [dict(block=g, target_ppm=a, neighbor_ppm=b)
                                            for g, (a, b) in zip(block, amps[1:])])
            write(OUT/"difference.csv", [dict(col=i, row=j0, aperture=int(use), excess_ppm=r,
                  target_ppm=t, neighbor_ppm=b, leverage=cc, target_x=coords[0, 0], target_y=coords[0, 1],
                  neighbor_x=coords[1, 0], neighbor_y=coords[1, 1])
                  for (i, j0), use, r, (t, b), cc in zip(st.xy, st.body, images[0], nominal*h, coeff[0]*noise)])
        ratio = light[j]*aperture[1]/aperture[0]
        results.append(dict(case=case, sep_px=sep, nearest=str(ids[j]), flux_ratio=ratio,
              required_pct=y.max()*1e-4/ratio, nominal_ppm=nominal, aperture_ppm=images[0, st.body].sum(),
              target_ppm=amps[0, 0], target_lo=amps[0, 0]-hi[0], target_hi=amps[0, 0]-lo[0],
              neighbor_ppm=amps[0, 1], neighbor_lo=amps[0, 1]-hi[1], neighbor_hi=amps[0, 1]-lo[1],
              windows=len(valid), blocks=len(np.unique(block)), exceed=exceed.sum(),
              rank=(exceed.sum()+1)/len(amps), drop_lo=min(drop), drop_hi=max(drop),
              omit_x=ox, omit_y=oy, tpf_sha256=st.sha256, prf_sha256=digest(path)))
    write(OUT/"two_sources.csv", results)


def spectra():
    """Compare the signed-amplitude and fixed-amplitude phase profiles."""
    from scipy.special import logsumexp
    from joint import spectra as sp

    seed = np.load(inputs.WORK/f"{KIC}_base_0.npz")["chain"]
    q, z, _ = model.Model(KIC).terms(np.median(seed, axis=(0, 1)))
    k = z[0, 8]
    t, flux, error, ids = sp.selected(KIC)
    clean = np.isin(ids, sp.selected(KIC, True)[-1])
    amp = np.arange(-100., 100.1, .25)
    phase = np.arange(-128, 128)/256.
    profile, phase_test, checks = [], [], []
    for key, choose in (("all", clean | ~clean), ("strict", clean), ("excluded", ~clean)):
        u = t[choose]
        lines, _, _ = sp.sc.prepare(flux[choose], error[choose])
        off = sp.sc.strength(lines.sum(axis=1))[:, abs(sp.sc.V) > 350]
        scale = max(1., np.mean(off**2))
        ab = lines.sum(axis=1)/scale
        vel = model.predict(q, (u+phase[:, None]*q[0, 0]).ravel()).reshape(len(phase), -1)

        def score(shifts):
            return logsumexp(sp.grid_likelihood(shifts, ab, 0., 0.)[0], axis=1)

        v = vel[phase == 0][0]
        ll = score(amp[:, None]*v/k)
        flat = ll[amp == 0][0]
        ll -= flat
        lp = score(vel)-flat
        actual = lp[phase == 0][0]
        profile += [dict(sample=key, k_kms=a, log_vs_zero=b) for a, b in zip(amp, ll)]
        phase_test += [dict(sample=key, shift_cycles=a, log_vs_zero=b) for a, b in zip(phase, lp)]
        for limit in (35, 50, 100):
            take = abs(amp) <= limit
            w = weights(ll[take])
            low, med, high = quantile(amp[take], w)
            checks.append(dict(sample=key, n=len(u), groups=1+sp.sc.groups(u).max(), scale=scale,
                half_width=limit, k16=low, k50=med, k84=high, k_ref=k, log_pred_constant=actual,
                best_cycle=phase[lp.argmax()], best_log=lp.max(), matching=(lp >= actual).sum(),
                shifts=len(phase)))
    write(OUT/"signed_amplitude.csv", profile)
    write(OUT/"phase.csv", phase_test)
    write(OUT/"spectral_checks.csv", checks)


def catalogs():
    """Acquire public catalogs and record association tests without bundling the inputs."""
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    from astropy_healpix import HEALPix
    from scripts.search.selection6 import external_visits as ev

    ancillary.catalog(KIC)
    inputs.ec.DATA = ev.DATA = RAW
    counts = []
    for mode in ("combined", "med_combined"):
        path, data = inputs.ec.catalog([dict(STAR, tic_id="")], mode, True)
        counts.append(dict(table="dr12_"+mode, radius=8, rows=len(data), sha256=digest(path)))
    ev.retrieve([dict(STAR, tic_id=str(KIC))], 1)
    path = RAW/(SID+".tsv")
    for name, data in ev.parse(path.read_bytes()).items():
        counts.append(dict(table=name, radius=ev.RADIUS, rows=len(data), sha256=digest(path)))
    coord = f"{float(STAR['ra']):.10f},{float(STAR['dec']):.10f}"
    target = SkyCoord(*map(float, coord.split(",")), unit="deg")
    sql = (f"SELECT TOP 500 t.target_pk, t.ra, t.dec FROM mos_target t JOIN "
           f"dbo.fGetNearbyMosTargetEq({coord},4.) n ON n.target_pk=t.target_pk")
    url = "https://skyserver.sdss.org/dr19/SkyServerWS/SearchTools/SqlSearch?"
    path = get(url+urlencode(dict(cmd=sql, format="csv")), RAW/"sdss_mos.csv")
    ra, dec = np.loadtxt(path, skiprows=2, delimiter=",", usecols=(1, 2), unpack=True)
    offset = target.separation(SkyCoord(ra, dec, unit="deg")).arcsec
    assert 0 < len(ra) < 500 and max(offset) < 240.01
    counts.append(dict(table="SDSS DR19 MOS targets", radius=8, rows=(offset < 8).sum(),
                       closest_arcsec=offset.min(), sha256=digest(path)))
    path = get("https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/tilepix.fits",
               RAW/"desi_tilepix.fits")
    hp = HEALPix(nside=64, order="nested")
    pix, = hp.cone_search_lonlat(target.ra, target.dec, 8*u.arcsec)
    counts.append(dict(table="DESI DR1 tile overlaps", radius=8, healpix=pix,
                       rows=(fits.getdata(path)["HEALPIX"] == pix).sum(), sha256=digest(path)))
    write(OUT/"ground.csv", counts)

    query = f"SELECT * FROM gaiadr4.gaia_source WHERE source_id IN ({SID},{NEIGHBOR},2051797652166035840)"
    args = dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
    sources = get(inputs.TAP+"?"+urlencode(args), RAW/"sources.csv")
    masses = inputs.tap("SELECT source_id,combination_method,m1_ref,m1,m1_lower,m1_upper,m2,m2_lower,"
                        "m2_upper,fluxratio FROM gaiadr4.nss_masses WHERE source_id="+SID, RAW/"nss_masses.csv")
    field = {r["source_id"]: r for r in rows(sources)}
    def sky(s):
        r = field[s]
        return SkyCoord(float(r["ra"]), float(r["dec"]), unit="deg")
    parent, other = field[SID], field[NEIGHBOR]
    nss = next(rows(masses))
    record = dict(sep_arcsec=sky(SID).separation(sky(NEIGHBOR)).arcsec,
                  delta_g=float(other["phot_g_mean_mag"])-float(parent["phot_g_mean_mag"]),
                  neighbor_plx_sn=float(other["parallax"])/float(other["parallax_error"]),
                  nss_has_m2=bool(nss["m2"]), nss_width_msun=float(nss["m2_upper"])-float(nss["m2_lower"]),
                  sources_sha256=digest(sources), nss_sha256=digest(masses),
                  infrared_sha256=digest(RAW/"ancillary.tsv"), xp_sha256=digest(RAW/"ap_xp.csv"),
                  rvs_sha256=digest(RAW/"all_source_rvs.csv"))
    write(OUT/"association.csv", [record])

    args = {"-c": f"{float(STAR['ra']):.10f} {float(STAR['dec']):+.10f}", "-c.rs": "15",
            "-out.max": "100", "-out.add": "_r", "-sort": "_r", "-oc.form": "dec",
            "-source": "J/ApJ/813/100", "-out.all": "1"}
    get(ev.URL+"?"+urlencode(args), RAW/"gck.tsv")
    get("https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=GALEX/GALEX.NUV", inputs.RAW/"NUV.xml")
    ultraviolet()


def ultraviolet():
    # Give the lens the whole unresolved NUV flux plus three flux errors.
    lines = (RAW/"gck.tsv").read_text().splitlines()
    i = next(i for i, x in enumerate(lines) if x.startswith("_r\t") and "NUVsn" in x)
    row = dict(zip(lines[i].split("\t"), lines[i+3].split("\t"), strict=True))
    assert not row["KIC"].strip() and int(row["Flag"]) == 0 and not lines[i+4].strip()
    bright = float(row["NUVmag"])-2.5*np.log10(1+3/float(row["NUVsn"]))
    a0 = float(next(rows(RAW/"ap_xp.csv"))["azero_gspphot"])
    q, z = draws()
    mode = abs(q[:, 1]+z[:, 14]-1324.10) < .3
    result = []
    for av in (0., a0, 2*a0):
        ok = uv.magnitude(q[:, 9], np.exp(q[:, 10]), q[:, 11], av) >= bright
        result.append(dict(av=av, gck=row["GCK"].strip(), match_arcsec=float(row["_r"]), assigned=False,
            limit_ab=bright, draws=len(q), too_bright=(~ok).sum(), fraction=(~ok).mean(),
            mode_kept=ok[mode].mean(), sha256=digest(RAW/"gck.tsv")))
    write(OUT/"ultraviolet.csv", result)


def compare():
    """Compare like pulse-height definitions on the existing conditional draws."""
    from joint.posterior import stats

    sample = []
    for k in (5015667, KIC, 7190639, 4751561):
        folder = SURVEY if k == KIC else RESULTS/"joint"
        table = folder/("lens_posterior.csv" if k == KIC else "posterior.csv")
        p = {r["parameter"]: float(r["p50"]) for r in rows(table) if r["number"] == str(k)}
        with np.load(folder/f"{k}.npz") as f:
            q, z = f["q"], f["z"]
        re2 = .0018256252122985349*q[:, 9]*z[:, 13]
        disk = 1e6*(2*re2-q[:, 22]**2)/q[:, 7]**2
        sample.append(dict(kic=k, period_d=p["period_d"], front_bkjd=p["front_bkjd"],
            peak_ppm=p["net_ppm"], m2=p["mass_wd_msun"], k_kms=p["rv_k_kms"],
            **{"disk_ppm_"+key:v for key, v in stats(disk).items()}))
    write(OUT/"comparison.csv", sample)


if __name__ == "__main__":
    for task in sys.argv[1:]:
        dict(catalogs=catalogs, dynamics=dynamics, pixels=pixels, spectra=spectra, compare=compare)[task]()
