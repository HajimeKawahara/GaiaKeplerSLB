"""Combine fixed-clock pixel contrasts across spacecraft rolls in sky coordinates."""
import numpy as np
from joint.centroid import read, contents, detector, scene, field, sky_matrix, Fitter
from slb.archive import digest, save, write
from .data import C, KIC, OUT, WORK
from .photometry import controls, weights


def run():
    grid = np.linspace(-8, 8, 81)
    sky = np.stack(np.meshgrid(grid, grid), axis=-1).reshape(-1, 2)
    center = len(sky)//2
    draws = 1023
    rng = np.random.default_rng(KIC)
    # One amplitude common to all quarters. Evaluate the same sky offsets and
    # the four Gaia field hypotheses in every quarter.
    design, data, checks = [], [], []
    for n, c in enumerate(C):
        q = n+2
        info = contents(KIC)[0][q][0]
        st = read(info)
        shifts = controls(st.time, c, .5)
        pos = st.pos-np.nanmedian(st.pos,axis=0)
        idx, u, cov, ok = weights(st.time, np.r_[c,shifts], pos=np.nan_to_num(pos))
        if not ok[0]:
            assert q == 7
            continue
        take = np.r_[0, rng.choice(np.flatnonzero(ok[1:])+1, draws)]
        v = u[take]
        norm = np.linalg.norm(v, axis=1)
        img = np.einsum("ij,ijk->ik", v, st.matrix[idx[take]])
        prf, wcs, file = detector(info, st, "linear")
        xy, light, ids = field(KIC, wcs, c)
        fit, p, _, _ = scene(st, c, .2, prf, xy, light)
        jac = sky_matrix(wcs, p[0])
        if not checks:
            stars, sep = ids, np.linalg.norm((p-p[0])@jac.T, axis=1)
        assert np.array_equal(stars, ids)
        # Project out a different background plane for each roll.
        proj = Fitter(st.xy, prf, np.median(st.errors, axis=0)).proj
        coord = np.vstack((p[0]+sky@np.linalg.inv(jac).T, p[1:]))
        basis = proj@prf(coord)*fit["estimated_flux"]/st.raw[st.body].sum()/norm[0]
        contrast = (img@proj.T)/norm[:,None]
        design.append(basis)
        data.append(contrast)
        checks.append(dict(quarter=q, bkjd=c, coverage=cov[0], tpf=st.file,
                           sha256=st.sha256, prf=file.name, prf_sha256=digest(file),
                           samples=len(st.time), aperture_ppm=img[0,st.body].sum(),
                           pointing_adjusted_norm=norm[0], pixels=len(st.raw),
                           prf_ppm=contrast[0]@basis[:,center]/sum(basis[:,center]**2)))
    b = np.vstack(design)
    y = np.hstack(data)
    norm = np.linalg.norm(b, axis=0)
    # Centroid precision conditional on injecting the measured target depth.
    score = y@(b/norm)
    amp = score[:,center]/norm[center]
    score[1:] += amp[0]*(b[:,center]@(b/norm))
    i = np.argmax(score[:,:len(sky)], axis=1)
    shift = sky[i]
    radius = np.linalg.norm(shift, axis=1)
    stats = dict(epochs=len(checks), step_arcsec=.2, extent_arcsec=8.,
                 depth_ppm=amp[0], noise_ppm=amp[1:].std(ddof=1),
                 east_arcsec=shift[0,0], north_arcsec=shift[0,1], offset_arcsec=radius[0],
                 injections=draws, q95_arcsec=np.percentile(radius[1:],95),
                 edge=int(sum(abs(shift[1:]).max(axis=1)==8)),
                 tail=(1+int(sum(radius[1:]>=radius[0])))/(1+draws))
    fixed = score[0,[center]+list(range(len(sky),score.shape[1]))]
    write(OUT/"locations.csv", [dict(source_id=k, distance_arcsec=d, projected_score=z)
                                for k,d,z in zip(stars, sep, fixed)])
    write(OUT/"pixels.csv", checks)
    save(OUT/"position.json", stats)
    np.savez(WORK/"position.npz", grid=grid, score=score[0,:len(sky)].reshape(len(grid),-1),
             shift=shift)
    print(stats, stars, fixed)


if __name__ == "__main__":
    run()
