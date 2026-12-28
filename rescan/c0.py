"""Recover the unlisted K2 false-positive host in a different target's C0 stamp."""
import json
from types import SimpleNamespace

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from scipy.optimize import least_squares
from scipy.spatial import cKDTree

from koifp.profile import profile
from slb.archive import DATA, digest, mast, rows, write
from slb.field import regions, subset
from slb.motion import detrend
from slb.scene import detector
from . import archive, folds, search
from .search import OUT, WORK

K, HOST = 207517400, 202136151


def field(x, y):
    path = WORK/"k2fp"/"c0-gaia.csv"
    if not path.exists():
        stars = []
        for spec in regions(np.rec.fromarrays([[x],[y]], names="ra,dec")):
            table, _ = subset(*spec)
            dist = 3600*np.hypot((table["ra"].to_numpy()-x)*np.cos(np.radians(y)), table["dec"].to_numpy()-y)
            for r, d in zip(table.filter(dist<50).to_pylist(), dist[dist<50]):
                if r["phot_g_mean_mag"] is not None:
                    stars.append(dict(r, arcsec=d))
        write(path, sorted(stars, key=lambda r: r["arcsec"]))
    return path, [r for r in rows(path) if float(r["phot_g_mean_mag"])<19.5 and float(r["arcsec"])<18]


def spatial(t, shifts):
    # A position-only neighbor search covers more of C0's short stable segment.
    dist, ix = cKDTree(shifts).query(shifts, k=300)
    use = (abs(t[ix]-t[:,None]) > 2.65) & (dist < .12)
    j = np.argsort(~use, axis=1, kind="stable")[:,:48]
    ix = np.take_along_axis(ix, j, axis=1)
    weight = np.take_along_axis(use/(.01+(dist/.12)**2), j, axis=1)
    live = (weight > 0).sum(axis=1) >= 10
    coords = np.c_[shifts/.04, t/20]
    basis = np.concatenate([np.ones((*ix.shape,1)), coords[ix]-coords[:,None,:]], axis=2)
    return np.flatnonzero(live), ix[live], basis[live], weight[live]


def locate(file, center, coords, pixels, reg, shifts, phase, width, ra, dec):
    ref, stars = field(ra, dec)
    stamp = SimpleNamespace(ax=center, xy=coords.reshape(-1,2))
    prf, wcs, path = detector(dict(number=HOST, mission="K2", section=0, product=file.name), stamp, "linear")
    pos = wcs.all_world2pix([[float(r["ra"]),float(r["dec"])] for r in stars],0)
    assert np.linalg.norm(pos[0]-center)<.01 and len(pos)==5
    mask = np.linalg.norm(coords-center-np.median(shifts,axis=0),axis=2)<4.4
    phot = pixels[:,mask]
    med = np.median(phot,axis=0)
    def loss(z):
        return (prf(pos+z[:2])[mask.ravel()]@z[2:]-med)/(10+.04*abs(med))
    guess = 7000*10**(-.4*(np.array([float(r["phot_g_mean_mag"]) for r in stars])-15.7))
    scene = least_squares(loss, np.r_[np.median(shifts,axis=0), guess])
    shift = scene.x[:2]-np.median(shifts,axis=0)
    i, ix, basis, weight = reg
    left = basis.transpose(0,2,1)*weight[:,None,:]
    weights = np.linalg.solve(left@basis+np.diag([0,.002,.002,.002]),left)[:,0]
    rem = phot[i]-np.einsum("ij,ijk->ik", weights, phot[ix])
    inside, outside = abs(phase)<.5*width, (.65*width<abs(phase)) & (abs(phase)<1.5*width)
    image = rem[outside].mean(axis=0)-rem[inside].mean(axis=0)
    err = 1.4826*np.median(abs(rem-np.median(rem,axis=0)),axis=0)/np.sqrt(inside.sum())
    def residual(z):
        template = prf(z[:2]+shift+shifts[i][inside])[mask.ravel()].mean(axis=1)
        return (template*z[2]-image)/err
    fit = least_squares(residual, np.r_[pos[0], 150.])
    assert scene.success and fit.success
    return dict(gaia=stars[0]["source_id"], field_sha=digest(ref), prf_sha=digest(path), dip_samples=inside.sum(),
                primary_px=np.linalg.norm(fit.x[:2]-pos[0]), neighbor_px=np.linalg.norm(fit.x[:2]-pos[1]),
                host_px=np.linalg.norm(fit.x[:2]-pos[-1]), loss_e_s=fit.x[2])


def run():
    r = next(r for r in rows(DATA/"external/k2pc.csv") if r["epic_hostname"]==f"EPIC {K}")
    x,y = float(r["ra"]), float(r["dec"])
    c,p,w = float(r["pl_tranmid"])-2454833, float(r["pl_orbper"]), float(r["pl_trandur"])/24
    prefix = "k2/target_pixel_files/"
    manifest = mast(prefix+"ktwo_targetpixel_manifest_c0.sha256").read_text().splitlines()
    sha, name = next(line.split() for line in manifest if line.endswith(f"ktwo{HOST}-c00_lpd-targ.fits.gz"))
    file = mast(prefix+name,sha)
    with fits.open(file) as hd:
        assert hd[0].header["KEPLERID"]==HOST and hd[0].header["CAMPAIGN"]==0
        assert hd[1].header["TIMESYS"]=="TDB" and hd[1].header["BJDREFI"]==2454833
        center = WCS(hd[2].header,naxis=2).all_world2pix([[x,y]],0)[0]
        d = hd[1].data
        ok = (d["QUALITY"]==0) & np.isfinite(d["TIME"]+d["POS_CORR1"]+d["POS_CORR2"])
        ok &= np.isfinite(d["FLUX"]).all(axis=(1,2))
        t,n = d["TIME"][ok].astype(float), d["CADENCENO"][ok].astype(int)
        pixels = d["FLUX"][ok].astype(float)
        shifts = np.c_[d["POS_CORR1"][ok],d["POS_CORR2"][ok]]
    med = np.median(pixels, axis=0)
    pixels -= np.median(pixels[:,med<np.median(med)], axis=1)[:,None,None]
    coords = np.moveaxis(np.indices(med.shape),0,-1)[:,:,::-1]
    distance = np.linalg.norm(coords-center-np.median(shifts,axis=0), axis=2)
    apertures = [pixels[:,distance<b].sum(axis=1) for b in (2.,1.3)]
    reg = spatial(t,shifts)
    phase = (t[reg[0]]-c+p/2)%p-p/2
    scene = locate(file, center, coords, pixels, reg, shifts, phase, w, x, y)
    summaries, visits, trials = [], [], []
    basic = search.correction(dict(time=t, dx=shifts[:,0], dy=shifts[:,1]))
    for label, recipe in (("standard", basic), ("spatial", reg)):
        search.WORK = folds.WORK = WORK/"c0"/label
        i = recipe[0]
        a,b = (detrend(f,recipe)*1e6 for f in apertures)
        data = (t[i],a,b,n[i],np.zeros(len(i),int))
        search.scan(K, [file], {"native":[data]})
        record = search.record(K)
        clocks = archive.scan((K,[("k2pandc",r["epic_candname"],p,c,w)],"native"))
        for sign, folder in ((1,"folds"),(-1,"inverted_folds")):
            folds.scan((K,[],sign))
            blind = json.loads((search.WORK/folder/f"{K}.json").read_text())
            fits_at_period = [v for v in clocks if v["sign"]==sign]
            trials.extend(dict(z, number=K, correction=label, sign=sign) for z in fits_at_period+blind["folds"])
            summaries.append(dict(number=K, host=HOST, product=file.name, sha256=sha, x=center[0], y=center[1],
                        correction=label, sign=sign, samples=len(t), kept=len(i), valid=record["native"]["valid"],
                        isolated=sum(v["sign"]==sign and v.get("isolated",False) for v in record["peaks"]),
                        archive=sum(v["selected"] for v in fits_at_period), blind=blind["blind"],
                        passed=sum(v["selected"] for v in blind["folds"]), **scene))
        for j in range(int(np.ceil((t[0]-c)/p)),int(np.floor((t[-1]-c)/p))+1):
            time = c+j*p
            fit = profile(t[i],a,b,time,w,3*w)
            visits.append(dict(number=K, correction=label, cycle=j, period=p, bkjd=time, days=w,
                     kept=sum(abs(t[i]-time)<.5*w), measured=bool(fit), **(fit or {})))
    for name, table in (("search",summaries), ("visits",visits), ("periods",trials)):
        write(OUT/("c0_"+name+".csv"),table)


if __name__ == "__main__":
    run()
