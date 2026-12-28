# KIC 7190639 and KOI-6157.01

This is a targeted reanalysis after inspecting the catalogue, the original
Kepler data validation summaries and the individual events. It reuses the
photometry that selected this KOI. There is no independent Kepler epoch
in Q17. Keep the two Q1–16 detections separate throughout.

* Measure the catalogue ephemeris and duration without retuning them.
  Fit an exposure-integrated box and a local quadratic over ±0.5 d. Use
  zero-quality PDCSAP as the reference. Check SAP, longer and shorter
  windows, alternative quality cuts, and the original validation input.
* Compare the fixed clock with displaced times and with a search over
  unrelated periods and phases in the same data. Examine individual
  events, detector coordinates, and registered pixel differences.
* Test for overlap with the published joint solution and check the
  interpretation of the other, much longer-period, Kepler detection.
  Treat the white dwarf and its occultation as conditional predictions.
* Record derived products and the identity of retrievable inputs separately.
  Leave the survey, joint fit and released files intact.

## Method and reproduction

The [analysis](../results/koi6157/README.md) separates conditional
measurement, post-selection checks and physical interpretation. The
period scan, sign reversals and sensitivity tests were refined after
inspection. This protocol documents those decisions retrospectively.

Run at the repository root after preparing the [joint analysis](../results/joint/reproduce.md)
with its survey dependencies, PRFs, Gaia epoch products, sibling checkout
and compiled extensions. Retain the original precision and refined joint
arrays for KIC 7190639 under `cache/joint`. The [source list](../results/koi6157/inputs.csv)
identifies the new NASA downloads. [Pixel](../results/koi6157/pixels.csv)
and [TESS](../results/koi6157/tess.csv) tables identify the MAST products by
filename and digest. Use the nine listed QLP files for TIC 158795331 under
`$GAIATESS/data/raw/lightcurves`. The channel controls come from the
[released inventory](../results/products.csv.gz). The reference run used
NumPy 2.5.5, SciPy 1.18.1, Matplotlib 3.11.2 and Astropy 8.0.3.

```bash
source .venv/bin/activate
export GAIATESS="$PWD/../GaiaTessSLB"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
for step in data photometry scan pixels channel checks orbit figures audit
do
    python -m "koi6157.$step" || exit 1
done
```

* For each window project the exposure-integrated dip template off a
  constant, slope and quadratic. Require over 60% template coverage and
  usable points on both sides. Keep the measured sign. Combine the
  off-event rms values in quadrature and divide by the number of events.
  The original validation inputs retain their own gaps.
* Scan 90 to below 106 d in 0.001 d steps, and one period of epochs
  starting at BKJD 120 in 0.005 d steps. Require 12 usable events.
  Exclude centres within 2 d of the three pulses. Divide each depth by
  its quarter rms and clip at ±3, then divide the sum by the square root
  of the count. For the other-period plot, also exclude centres within
  0.55 d of the KOI epochs. For the sign test, retain these centres.
  Refine near the KOI within 0.032 d of 98.102 d and 0.17 d of BKJD
  170.33. Use the larger tuned peak across 1.225 h and 1.952 h.
* Bound each signed score by the sum of absolute contributions. For
  surviving trials enumerate sign assignments that still reach the
  threshold. Check that count by dense matrix multiplication for all
  262,144 patterns. This assumes symmetric quarter noise. Keep real
  times, quarter boundaries, uncertainties and depth magnitudes fixed.
* Apply the same box and quadratic to each pixel with two extra pointing
  terms. Fit one depth in registered sky coordinates after projecting
  out a background plane per visit. Inject the measured target depth at
  displaced times with noise normalized for the local template weights.
  The best position is estimated on a 0.2 arcsec grid. Evaluate known
  Gaia neighbours separately. Test other targets at the same detector
  cadences using the median of their individual standardized depths.
* The phase check uses penalized second differences, leaving the
  predicted dip windows out of the smoother. An independent test
  excludes ±1.8 d around each pulse before smoothing. These filters are
  approximations to the alternative detrending. The 611 d check uses the
  original DV model series and a representative joint pulse shape,
  local quadratics and the representative correlated noise parameters.
* For the rear test, remove the KOI rows by a Schur complement of the
  cached precision blocks. Re-evaluate the occultation likelihood on
  the same proposals. The conditional RV and along-scan tests hold the
  long-period orbit shape and noise terms fixed.

The MCEG 0.3.1 checks below run offline on the stored, derived products.

```bash
reader=.venv-mceg/bin/mceg
"$reader" state mceg/studies/koi6157.yaml --verify mceg/koi6157-release.json
"$reader" audit mceg/koi6157-release.json --root . --map /files
for review in signal_review orbit_review origin_review
do
    "$reader" check mceg/contracts/koi6157.yaml --root . --assessment "$review" --plain
done
```
