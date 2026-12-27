# Reproducing the three joint fits

This is a follow-up to the [frozen Kepler and K2 survey](../../mceg/release.json).
The [protocol](../../joint/README.md) identifies the three objects and the
selection history. Keep a fresh working copy for a complete rerun. The
survey's products, sources and numerical dependencies are described in its
[replication guide](../reproduce.md). The survey release is left intact.

## Inputs and environment

Run the commands at the GaiaKeplerSLB root, with the survey environment and
the same `GAIATESS` sibling checkout. The survey provides the verified
long-cadence packages, calendars, matches, Kepler PRFs, prior TPFs,
LAMOST selection and the empirical comparison sample on each detector.
Use [provenance.json](provenance.json) for hashes of the additional sources
and sibling code. The raw package identities in [products.csv.gz](../products.csv.gz)
cover the target and comparison light curves. The new Kepler stamps and
responses are identified in [pixels.csv](pixels.csv),
[dilution.csv](dilution.csv) and [dip_pixels.csv](dip_pixels.csv).

* The Gaia queries use `gaiadr4.gaia_source`, `all_source_rvs`, `ap_xp` and
  the Gaia DR4 epoch products by source ID. The TAP and DataLink requests are
  in [inputs.py](../../joint/inputs.py), [ancillary.py](../../joint/ancillary.py)
  and [astrometry.py](../../slb/astrometry.py).
* [MAST](https://archive.stsci.edu/missions-and-data/kepler) supplies
  calibrated Kepler stamps, the five-position PRF for each output, TESSCut
  and QLP photometry. The [TESS check](../../joint/visits.py) reuses the
  sibling's S14 QLP light curve, S81 TESSCut and camera 2 CCD 3 PRF library.
  [IRSA](https://irsa.ipac.caltech.edu/ibe/) supplies the 2MASS J Atlas
  tiles. VizieR returns the GCK identifications and photometry.
* Use the sibling's `data/raw/wd_model` thick-H CO-core cooling sequences and
  Gaia G response, `data/raw/slc6_wd_extension` sequences and Warwick
  `data/raw/slb5_refit_20261208/grid_ir.tar`. The two additional transmission
  curves are the [SVO Kepler filter](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=Kepler/Kepler.K)
  and [GALEX NUV](https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=GALEX/GALEX.NUV).
  The sibling's `.venv` supplies its JAX validation dependencies.
* Place retrievable observations and calibration files under `data/` and
  numerical work files under `cache/`. The MCEG study references code,
  derived results and provenance. It excludes these two trees.

```bash
source .venv/bin/activate
export GAIATESS="$PWD/../GaiaTessSLB"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
python -m pip install emcee==3.1.6 pybind11==3.1.0
mkdir -p cache/joint
for file in orbit weights; do
    g++ -shared -std=c++17 -O3 -fPIC -fopenmp $(python -m pybind11 --includes) \
        "joint/$file.cpp" -o "cache/joint/_$file.so"
done
python -m joint.inputs
python -m joint.measurements
python -m joint.centroid
python -m joint.ancillary
python -m joint.masks
python -m joint.eclipse
python -m joint.channel
python -m joint.dips
python -m joint.alternate short sap flags quiet
```

## Inference and checks

The sampler fixes each ensemble seed to `20261227 + 31*KIC + ensemble`.
Runs use the same seed across variants. An ensemble is independent of the
other ensembles of that variant. A given run can be split over processes
with `--first j --ensembles 1` for each index `j`. The pilot and the longer
run use the same initial streams and are never pooled.

```bash
for n in 5015667 4751561 7190639; do
    python -m joint.sample "$n"
    python -m joint.sample "$n" --tag long --burn 12000 --draws 180000 --thin 180 --threads 2
    for tag in other narrow flags; do
        python -m joint.sample "$n" --tag "$tag" --ensembles 2 --burn 3000 --draws 6000 --threads 3
    done
done
python -m joint.sample 7190639 --tag no15 --ensembles 2 --burn 3000 --draws 6000 --threads 3
python -m joint.spectra
python -m joint.rv_checks
python -m joint.al
python -m joint.verify
for tag in base other narrow flags; do
    python -m joint.combine --tag "$tag"
done
python -m joint.combine --tag no15 --number 7190639
for n in 5015667 4751561 7190639; do
    python -m joint.refine "$n"
done
python -m joint.alternate
python -m joint.alternate forecast
for j in 0 1 2 3; do
    python -m joint.alternate header "$j"
done
python -m joint.alternate crowding
python -m joint.posterior
python -m joint.masks fitted
python -m joint.diagnostics
python -m joint.primary
python -m joint.physical
python -m joint.uv
python -m joint.visits
python -m joint.figures
python -m joint.audit
```

`other` swaps between SAP and PDCSAP for the primary windows, `narrow`
uses a 1.75-day half window, `flags` admits bits 128 and 8192, and `no15`
removes Q15. The main fit uses a 2.5-day half window, SAP in Q9 of
KIC 4751561 and PDCSAP otherwise. The shorter runs in
[sensitivity.csv](sensitivity.csv) compare common likelihood factors
before the rear eclipse update. The posterior summaries and eclipse
sensitivity results use the long runs.

The direct Q9 header-prior check adds 100 to each seed and uses 8,000
burn-in and 60,000 production steps with thinning by 60. The comparison
in [crowding.csv](crowding.csv) includes the spectrum and ground RV
factor before the eclipse test for both priors. The particle-screened
forecasts use 65,536 draws after the alternative eclipse update.
The supplementary pixel calibration uses every eighth compact draw to
calculate the median undiluted profile on a grid anchored at each survey
epoch. It retains the original observed and injection cadence masks.

## Reading the posterior

The three KIC-named NPZ files each contain 8,192 stratified draws. They are
correlated posterior samples for prediction. They do not measure the number
of independent draws. `keys` names the columns in `q`, and `extra` names the
columns in `z`. Period and epoch are TDB days and BKJD. The elements `h,k` are
the primary star's `e cos ω,e sin ω`. Angles in `q,z` are radians. Masses and
radii are solar, velocities are km/s, temperatures are K and parallax and
astrometric jitter are mas. `fraction` multiplies the observed primary
signal. The two final ratios are WD flux divided by primary flux before
aperture dilution. Logs of parameters are natural. The CCD coordinate code
uses east, north, away. `inc` gives degrees in the paper's north, east,
away convention, with `cos(inc) = -sign * z[:,7]`. Both signs enter the
likelihood. `gamma` for the two single-pulse objects is a nuisance draw
from the template model. `log_rvj` is inactive for those two. The entries
`log_rv` and `chi_rv` in `z` refer only to the direct-RV part of the sampler.

```python
import numpy as np
from joint.model import predict
d = np.load("results/joint/7190639.npz")
t = np.array([d["q"][0,1], 6916.33])
orbital_rv = predict(d["q"], t)
absolute_rv = orbital_rv + d["q"][:,20,None]
lens_and_transit_ppm = predict(d["q"], t, kind=1)
print(np.percentile(absolute_rv, [16, 50, 84], axis=0))
```

The primary prediction folds at the sampled period. The rear eclipse
uses its own conjunction time, exposure integral and dilution. Use
[windows.csv](windows.csv) for timing uncertainty and
[rv_forecast.csv](rv_forecast.csv) for paired changes calculated on the
same draws. All calendar times there are expressed in TDB at the
barycentre.

## Verify the scientific record

The installed release at analysis time was MCEG 0.3.1. A status of
`unknown` preserves an open scientific interpretation. Artifact checks
only verify identity.

```bash
reader=.venv-mceg/bin/mceg
"$reader" state mceg/studies/joint.yaml --verify mceg/joint-release.json
"$reader" audit mceg/joint-release.json --root . --map /files
for a in position_review fit_review confirmation_review; do
    "$reader" check mceg/contracts/joint.yaml --root . --assessment "$a" --plain
done
"$reader" state mceg/studies/pulses.yaml --verify mceg/release.json
"$reader" audit mceg/release.json --root . --map /files
```
