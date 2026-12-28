# GaiaKeplerSLB

[![Zenodo DOI for v0.0.1](https://zenodo.org/badge/DOI/10.5281/zenodo.25684807.svg)](https://doi.org/10.5281/zenodo.25684807)

**Self-lensing candidates in Kepler and K2 with Gaia DR4 and OpenOrbit**

We searched for brightening pulses in Kepler and K2 long-cadence
photometry and tested them against Gaia DR4 NSS and OpenOrbit orbits.
The original survey and the updated search each recovered all five
known Kepler controls.

## Search update · 28 December 2026

The [updated search](../results/rescan/README.md) covers 15,596 Kepler
and 24,451 K2 stars. The standard light curves cover 24,305 K2 stars
across both methods. The remaining 146 require supplemental searches
with different sensitivity. The search recovers **KIC 2161250**,
the Q8 single pulse reported by [Michael Sychev](https://doi.org/10.5281/zenodo.25673438).
The [original threshold](../results/2161250/README.md) missed it.
Our [Q8 mid-pulse time](../results/rescan/README.md#kic-2161250-in-detail)
agrees with the [SkyDex catalog](https://github.com/macrogrants/skydex/blob/a2890e8f9e26535dd69980490b1697148a6330c4/findings/code/kic-9632829-self-lensing-binaries/catalog.csv#L4)
to 4.44 minutes.
This brings the Kepler follow-up list to four unconfirmed candidates.
No K2 system reached comparable priority.

The [KIC 2161250 follow-up](../results/2161250/analysis.md) compares the
four systems with v0.0.1, separates the Q8 target from its neighbor and
tests the companion radius without a white dwarf mass–radius relation.
[Diagnostic plots](../results/2161250/diagnostics.pdf) ·
[Monthly RV predictions](../results/2161250/schedule.csv) ·
[Follow-up study](../mceg/studies/kic2161250.yaml)

A separate [inverted Kepler search](../results/rescan/README.md#outside-the-orbit-census)
recovers Sychev's **KIC 9632829** at 20.7666 d. This target lies outside
the Gaia orbit census. Its stacked Kepler images, Gaia epoch astrometry
and Ca II spectra support further follow-up. The [mass estimate](../results/rescan/README.md#companion-mass-scale-for-kic-9632829)
depends on the primary radius and the assumption of a circular orbit.

[Object decisions](../results/rescan/cases.csv) ·
[Injection recovery](../results/rescan/recovery.png) ·
[Transit and eclipse checks](../results/rescan/README.md#separating-a-pulse-from-a-catalog-dip) ·
[K2 checks](../results/rescan/k2.png) ·
[KOI false positives](../results/koifp/README.md) ·
[Updated protocol](../rescan/README.md) ·
[MCEG study](../mceg/studies/rescan.yaml)

## Kepler self-lensing candidates (SLCs)

| KIC | Gaia DR4 source ID | Kepler pulses | Period (d) | Peak (ppm) | WD mass (M☉) | Selection and follow-up |
| --- | --- | --- | ---: | ---: | ---: | --- |
| [5015667](../results/joint/5015667.png) | `2053253616018994304` | Q8 | 1030.8 | 4957 | 0.559 | Primary search. Best agreement with the Gaia orbit. Prioritize radial velocities. |
| [4751561](../results/joint/4751561.png) | `2053227910631778816` | Q9 | 1172.3 | 4519 | 0.645 | Relaxed search. Previously reported brightening. Crowding and orbital inclination lower its priority. |
| [7190639](../results/joint/7190639.png) | `2102713566044336896` | Q2, Q8, Q15 | 611.5856 | 798 | 0.564 | Previously discussed candidate recovered in the repeat search. Best target for a timed recurrence. |
| [2161250](../results/rescan/lens.png) | `2051797656466491520` | Q8 | 1239.2 | 1812 | 0.506 | External candidate recovered by the new search. An RV change can test the predicted orbit. |

**All four remain unconfirmed.** The first three rows give the
[v0.0.1 fits](../results/joint/posterior.csv). The fourth uses the
[new fit](../results/rescan/lens_posterior.csv). The medians are
conditional on a white dwarf (WD) and the selected orbital solution.
Peak is the net brightening in the fitted light curve, including dilution.
The three single pulses have no valid Gaia epoch velocities. For KIC 7190639
the astrometry alone favours a longer period. No secure secondary eclipse
was found.

The next predicted pulse of **KIC 7190639** is centred on **9 December
2027 at 20:05 TDB** at the Solar System barycentre. Its estimated duration
is 27 hours. The 68% interval for the centre is 18:34–21:28. Omitting the
partially observed Q15 event moves the centre about three hours later.

[Joint analysis](../results/joint/README.md) · [Nine-page PDF](../results/joint/joint.pdf) · [Pulse and eclipse windows](../results/joint/windows.csv) · [Predicted RV changes](../results/joint/rv_forecast.csv)

![Kepler pulse profiles, Gaia along-scan astrometry and radial velocities for the three candidates](../results/joint/overview.png)

## Try a prediction offline

The [KIC 7190639 posterior](../results/joint/7190639.npz) contains 8,192
draws. To predict the primary star's velocity change from 1 July 2027
to 5 May 2028, run the following from the repository root on Linux with
Python, NumPy, pybind11 and a C++17 compiler with OpenMP.

```bash
mkdir -p cache/joint
g++ -shared -std=c++17 -O3 -fPIC -fopenmp $(python -m pybind11 --includes) \
    joint/orbit.cpp -o cache/joint/_orbit.so
PYTHONPATH=cache/joint python - <<'PY'
import numpy as np
import _orbit

q = np.load("results/joint/7190639.npz")["q"]
t = np.array([6754.5, 7063.5])  # BJD(TDB) - 2454833 at midnight on the two dates
v = _orbit.predict(q, t, 0, 1)[:, :, 0]
print(np.percentile(v[:, 1] - v[:, 0], [16, 50, 84]))
PY
```

The expected change is **−16.15 km/s** with a 68% interval of
−16.87 to −15.46 km/s. The subtraction cancels the systemic velocity.
This example requires only the released files and the build dependencies.

## Explore the survey

- [Search results](../results/README.md) and [ranked review](../results/review.csv) give the selection history, including the [published Q9 event](../results/pilot/README.md#rechecking-the-moving-object-label) and the [earlier discussion of KIC 7190639](https://skydex.org/tess-gaia-dr4-double-self-lensing-candidates).
- [Controls](../results/pilot/README.md), [injection recovery](../results/injections.pdf) and [pixel localization](../results/joint/localization.png) document the detection and false-positive checks.
- [Search protocol](../README.md) and [follow-up protocol](../joint/README.md) describe the two original MCEG studies.

## Reproduce and verify

For a full rerun, start with the [survey instructions](../results/reproduce.md) and the
[joint-fit instructions](../results/joint/reproduce.md). The archive
contains the code, derived tables, figures and posterior samples.
Reacquire the original observations, catalogs and calibrations separately.

Use a full checkout of [GaiaTessSLB v1.1.2](https://github.com/HajimeKawahara/GaiaTessSLB/tree/v1.1.2)
for the sibling code and its accompanying results. All 114 distinct files listed in the two software
inventories match that public tag. The local checkout during the analysis
had additional files outside its recorded HEAD. The earlier sample table
can be regenerated from the [Selection 6 archive instructions](https://github.com/HajimeKawahara/GaiaTessSLB/blob/v1.1.2/scripts/search/selection6/ARCHIVE.md#execution-order).
All 1,236 prior target pairs and their section counts are also present in
the `prior_sections` column of [targets](../results/targets.csv) and
[excluded pairs](../results/excluded.csv).

To check all six studies offline, run the following from the repository
root with MCEG 0.3.2 installed.

```sh
python3 -m rescan.checks
python3 -m kic2161250.checks
mceg state mceg/studies/pulses.yaml --verify mceg/release.json
mceg audit mceg/release.json --root . --map /files
mceg state mceg/studies/joint.yaml --verify mceg/joint-release.json
mceg audit mceg/joint-release.json --root . --map /files
mceg state mceg/studies/koi6157.yaml --verify mceg/koi6157-release.json
mceg audit mceg/koi6157-release.json --root . --map /files
mceg state mceg/studies/koifp.yaml --verify mceg/koifp-release.json
mceg audit mceg/koifp-release.json --root . --map /files
mceg state mceg/studies/rescan.yaml --verify mceg/rescan-release.json
mceg audit mceg/rescan-release.json --root . --map /files
mceg state mceg/studies/kic2161250.yaml --verify mceg/kic2161250-release.json
mceg audit mceg/kic2161250-release.json --root . --map /files
```

These checks verify the recorded files. The scientific assessment of
each candidate remains open.

## Citation and data credits

Please cite the [software](../CITATION.cff) and the data products used
in your analysis. The search uses ESA [Gaia](https://gea.esac.esa.int/archive/)
DR4 products processed by the Gaia Data Processing and Analysis Consortium
and the [OpenOrbit v2.4 catalog](https://arxiv.org/abs/2612.30798) of
El-Badry et al. NASA's Kepler, K2 and TESS observations were obtained
from [MAST at STScI](https://archive.stsci.edu/publishing/mission-acknowledgements).
The NASA Science Mission Directorate funded the Kepler mission. The
pixel analysis adapts the [SLB5 and SLB6 procedure](https://arxiv.org/abs/2612.16695)
to Kepler's cadence gaps and pixel masks.
