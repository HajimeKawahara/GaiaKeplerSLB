"""Replace the Gaussian primary mass and radius priors with a MIST grid and 2MASS Ks."""
from functools import lru_cache
import sys
from unittest.mock import patch

import numpy as np
from scipy.ndimage import map_coordinates

from joint import refine, sample
from slb.archive import TESS
from .followup import KIC, RAW, WORK, digest, inputs, model, rows

GRID = TESS/"isochrone/tic272090787/inputs/mistgrid_iso.npz"
MIST = WORK/"mist_long"
DARK = WORK/"dark"
KEYS = model.KEYS.copy()
KEYS[6:9] = ["logage", "initial_feh", "eep"]
KS, SIGMA_K = 13.871, .09
XP = next(rows(RAW/"ap_xp.csv"))
AK = (.574-.527/3.1)*2.16**(-1.61)*float(XP["azero_gspphot"])
MH = float(XP["mh_gspphot"])


@lru_cache(None)
def grid():
    assert digest(GRID) == "2bceddb5fec02ff5a77a1cc1bbdfae014b61b001f3ff6ae032148f43d0f9297c"
    with np.load(GRID) as f:
        for k, start, step in (("logagrid", 6.95, .05), ("fgrid", -1.25, .25), ("eepgrid", 201, 1)):
            np.testing.assert_allclose(f[k], start+step*np.arange(len(f[k])))
        return {k: f[k] for k in ("mass", "dmdeep", "star_mass", "radius", "teff", "feh_photosphere",
                                  "kmag", "jmag", "hmag")}


def interpolate(x, names):
    pos = ((x-[6.95, -1.25, 201])/[.05, .25, 1]).T
    return np.column_stack([map_coordinates(grid()[k], pos, order=1, cval=np.nan) for k in names])


class Stellar(model.Model):
    def __init__(self, n, **kwargs):
        super().__init__(n, **kwargs)
        self.start[6:9] = [9.65, .2, 419.]
        self.width[6:9] = [.095, .08, 21.]
        self.lower[6:9] = [7., -1.25, 202.]
        self.upper[6:9] = [np.log10(13.8e9), .5, 600.]
        self.sigma[:2] = np.inf

    def terms(self, x):
        # Integrate distance with exactly the same parallax as the orbit.
        v = np.atleast_2d(x).copy()
        age = v[:, 6].copy()
        m, jac, mass, radius, teff, mh, k = interpolate(
            v[:, 6:9], ("mass", "dmdeep", "star_mass", "radius", "teff", "feh_photosphere", "kmag")).T
        ok = ((jac > 0) & np.isfinite(m+jac+mass+radius+teff+mh+k) &
              (mass > .4) & (mass < 3) & (radius > .45) & (radius < 4) & (teff > 3600) & (teff < 8800))
        v[:, 6:9] = np.where(ok[:, None], np.c_[mass, radius, teff], self.stellar)
        q, z, lp = super().terms(v)
        # Uniform linear age, flat initial metallicity and a Salpeter mass density per unit mass.
        lp[~ok] = -np.inf
        lp[ok] += age[ok]*np.log(10.)+np.log(jac[ok])-2.35*np.log(m[ok])
        lp[ok] -= .5*((mh[ok]-MH)/.25)**2
        lp[ok] -= .5*((k[ok]+10-5*np.log10(v[ok, 11])+AK-KS)/SIGMA_K)**2
        return q, z, lp


class Dark(Stellar):
    """Test compactness without a WD atmosphere, cooling track or mass floor."""
    def __init__(self, n, **kwargs):
        super().__init__(n, **kwargs)
        self.start[10], self.width[10] = .015, .008
        self.lower[9:11], self.upper[9:11] = [.05, 0.], [2., .12]

    def parameters(self, x):
        # Column 10 is now radius. Both flux ratios vanish. A constant
        # in-range value disables the unused atmosphere-grid validity cut.
        v = np.atleast_2d(x)
        zero = np.zeros((len(v), 2))
        return np.c_[v, zero, v[:, 10], zero], np.full(len(v), 8.), None


def run(stage, dark=False):
    folder = DARK if dark else MIST
    folder.mkdir(exist_ok=True)
    for name in ("bands.npz", f"{KIC}_precision.npz"):
        path = folder/name
        try:
            path.symlink_to(inputs.WORK/name)
        except FileExistsError:
            pass
        assert path.samefile(inputs.WORK/name)
    if stage == "refine":
        assert not dark
        refine.BASE[KIC] = (-.09, .10)
        refine.KNOTS[KIC] = [(t, None) for t in (1324.10, 1399.57, 1394.71, 1246.95, 1259.80, 1302.27)]
        with patch.multiple(refine, Model=Stellar, WORK=MIST):
            refine.refine(KIC, reps=11)
    else:
        keys = KEYS.copy()
        if dark:
            keys[10] = "free_radius"
        with patch.multiple(sample, Model=Dark if dark else Stellar, WORK=folder, KEYS=keys):
            sample.sample(KIC, tag="long", first=int(stage), ensembles=1, threads=2,
                          burn=16000, draws=264000, thin=264)


if __name__ == "__main__":
    run(sys.argv[1], "--dark" in sys.argv)
