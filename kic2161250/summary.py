"""Posterior checks, dark companion comparison and conditional forecasts."""
from unittest.mock import patch

import numpy as np
from astropy.time import Time
from scipy.special import logsumexp

from .followup import OUT, KIC, WORK, inputs, model, write
from .stellar import MIST, DARK, KEYS, AK, KS, SIGMA_K, Dark, interpolate
from joint import diagnostics, spectra, physical
from joint.combine import relative_rv, weights
from joint.posterior import resample, stats, date
from joint.measurements import wd


def chain(folder):
    return np.stack([np.load(folder/f"{KIC}_long_{j}.npz")["chain"] for j in range(4)])


def mixing(folder, name):
    keys = KEYS.copy()
    if name == "dark":
        keys[10] = "free_radius"
    with patch.multiple(diagnostics, WORK=folder, KEYS=keys):
        write(OUT/f"{name}_mixing.csv", list(diagnostics.mixing(KIC, "long")))


def dark_fit():
    mixing(DARK, "dark")
    x = chain(DARK)
    m = Dark(KIC, threads=5)
    a = [m.terms(v)[:2] for v in np.array_split(x.reshape(-1, 20), 32)]
    q, z = [np.concatenate(t) for t in zip(*a)]
    assert np.all(q[:, 10] == q[:, 22]) and not q[:, 23:].any()
    rv = relative_rv(KIC, q)
    return dict(q=q, z=z, group=np.arange(len(q)), w=weights(rv), shape=x.shape[:3])


def models(name, a):
    q, z, g = a["q"], a["z"], a["group"]
    yield name, a["w"]
    if name == "dark":
        yield "dark_area", weights(np.log(a["w"])+np.log(q[:, 22]))
        return
    pre = a["base"]+a["rv"]-a["proposal"]
    yield name+"_no_eclipse", weights(pre)
    if name == "survey":
        mode = abs(q[:, 1]+z[:, 14]-1324.1) < .3
        for case, keep in (("q14", mode), ("other_rear", ~mode)):
            yield case, a["w"]*keep/a["w"][keep].sum()
        return
    # Retain the association between the isochrone point and all proposals derived from it.
    seed = chain(MIST).reshape(-1, 20)
    stellar = interpolate(seed[:, 6:9], ["star_mass", "radius", "teff", "kmag", "jmag", "hmag", "feh_photosphere"])
    np.testing.assert_allclose(q[::100, 6:9], stellar[g[::100], :3])
    mod = 10.-5.*np.log10(seed[:, 11])
    ak = AK*(np.array([2.16, 1.235, 1.662])/2.16)**(-1.61)
    kh = stellar[:, 3:6]+mod[:, None]+ak
    delta = kh[:, 0]-KS
    b = np.bincount(g, weights=a["w"])
    i = resample(b, 131072, KIC+16)
    age = 10**(seed[i, 6]-9)
    cooling = wd(seed[i, 9], np.exp(seed[i, 10]), stellar[i, 1], stellar[i, 2])[-1]
    params = dict(age_gyr=age, initial_feh=seed[i, 7], eep=seed[i, 8], surface_feh=stellar[i, 6],
                  ks=kh[i, 0], j=kh[i, 1], h=kh[i, 2], age_minus_cooling_gyr=age-cooling)
    write(OUT/"stellar.csv", [dict(parameter=k, **stats(v)) for k, v in params.items()])
    for shift, label in [(-.10, "brighter"), (.10, "fainter")]:
        adjust = (shift*delta-.5*shift**2)/SIGMA_K**2
        yield "ks_"+label, weights(a["logw"]+adjust[g])
    # Chronology is a sensitivity test. A binary interaction could reset the apparent age.
    ages = 10**(seed[:, 6]-9)
    older = ages >= wd(seed[:, 9], np.exp(seed[:, 10]), stellar[:, 1], stellar[:, 2])[-1]
    yield "age_cut", a["w"]*older[g]/b[older].sum()


def describe(key, a, w, compact):
    group = np.bincount(a["group"], weights=w)
    i = resample(w, 131072, KIC+391)
    q, z = a["q"][i], a["z"][i]
    t = q[:, 1]+5*q[:, 0]
    u = q[:, 1]+z[:, 14]
    when = ["2027-05-01", "2027-10-01", "2028-05-01", "2028-09-01"]
    v = model.predict(q, Time(when, scale="tdb").jd-2454833.)
    delta = v[:, 3]-v[:, 0]
    info = dict(case=key, kish=1/(group@group), max_group=group.max(),
                below_04=np.mean(q[:, 9] < .4), q14=np.mean(abs(u-1324.1) < .3),
                rv_below_minus8=np.mean(delta < -8), rv_below_zero=np.mean(delta < 0))
    if key in ("mist", "survey"):
        pre = a["base"]+a["rv"]-a["proposal"]
        info["log_rear"] = logsumexp(a["logw"])-logsumexp(pre)
    ensembles = group.reshape(4, -1).sum(axis=1)
    info.update(min_share=ensembles.min(), max_share=ensembles.max())
    j = resample(w, 8192, KIC+283)
    qs, zs = a["q"][j], a["z"][j]
    if key in ("mist", "dark"):
        qs[:, 20] = spectra.draw_gamma(KIC, qs, KIC+8)
        np.savez_compressed(OUT/f"{key}.npz", q=qs, z=zs)
    if key in ("survey", "survey_no_eclipse", "q14", "other_rear", "mist", "mist_no_eclipse", "dark"):
        compact[key] = qs
    peak = np.concatenate([model.predict(b, b[:, 1], 1)[np.arange(len(b)), np.arange(len(b))]
                           for b in np.array_split(qs, 64)])
    einstein = np.sqrt(.0018256252122985349*q[:, 9]*z[:, 13])
    duration = 48*np.sqrt(np.maximum(0, (1+einstein/q[:, 7])**2-z[:, 11]**2))/z[:, 12]
    values = dict(period_d=q[:, 0], front_bkjd=q[:, 1], rear_bkjd=u, eccentricity=z[:, 5],
                  m1=q[:, 6], r1=q[:, 7], teff=q[:, 8], parallax=q[:, 11], m2=q[:, 9],
                  r2=q[:, 22], k_kms=z[:, 8], impact=z[:, 11], duration_h=duration, einstein_rsun=einstein,
                  peak_ppm=peak.sum(axis=1), occultation_ppm=peak[:, 1], front5=t,
                  rv_oct27=v[:, 1]-v[:, 0], rv_may28=v[:, 2]-v[:, 0], rv_sep28=delta)
    if not key.startswith("dark"):
        values.update(wd_K=np.exp(q[:, 10]), eclipse_ppm=1e6*q[:, 23]/(1+q[:, 23]))
    records = [dict(case=key, parameter=k, **stats(x)) for k, x in values.items()]
    return info, records, dict(case=key, **{k:date(x) for k, x in stats(t).items()})


def integrals():
    """Check whether the free-radius upper tail depends on the small-lens approximation."""
    records = []
    m = model.Model(KIC)
    for key in ("mist", "dark"):
        with np.load(OUT/f"{key}.npz") as f:
            q, z = f["q"], f["z"]
        for i in np.random.default_rng(KIC).choice(len(q), 2048, replace=False):
            approx = model.predict(q[i], m.phot[:, 0], 1)[0].sum(axis=1)
            full = physical.actual(m, q[i], z[i])
            delta = physical.dense_phot(m.phot, q[i], full)-physical.dense_phot(m.phot, q[i], approx)
            records.append(dict(case=key, draw=i, mass=q[i, 9], radius=q[i, 22], log_ratio=delta))
    write(OUT/"integrals.csv", records)


def summary():
    compact, methods, parameters, windows = {}, [], [], []
    for name, folder in (("survey", inputs.WORK), ("mist", MIST), ("dark", DARK)):
        a = dark_fit() if name == "dark" else dict(np.load(folder/f"{KIC}_refined_joint.npz"))
        if name == "mist":
            mixing(folder, name)
            write(OUT/"mist_precision.csv", list(diagnostics.precision(KIC, a)))
        for key, w in models(name, a):
            info, records, dates = describe(key, a, w, compact)
            methods.append(info)
            parameters.extend(records)
            windows.append(dates)
            print(key, round(info["kish"]), dates["p50"], flush=True)
        del a
    write(OUT/"methods.csv", methods)
    write(OUT/"parameters.csv", parameters)
    write(OUT/"windows.csv", windows)
    np.savez_compressed(WORK/"predictions.npz", **compact)


if __name__ == "__main__":
    summary()
    integrals()
