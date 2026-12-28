# Kepler KOI false-positive host search

This retrospective extension runs without changing the original survey.
[Results](../results/koifp/README.md) · [KIC 2161250](../results/2161250/README.md) ·
[MCEG record](../mceg/studies/koifp.yaml)

## Run

Start in the repository root. Use the Python environment, `GAIATESS` sibling,
`cache/local_snr.so` and Gaia survey products from the
[original reproduction instructions](../results/reproduce.md). The complete
run uses the original survey through the blind, orbit, image and auxiliary
timing analyses. The light-curve pass on KOI stars needs the environment,
the Kepler inventory and checksum list. It has no Gaia selection requirement.

```bash
source .venv/bin/activate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p cache/koifp
g++ -std=c++17 -O3 -march=native -fPIC -shared koifp/ffa.cpp -o cache/koifp/ffa.so
python -m koifp.inputs
python -m koifp.scan
python -m koifp.vet
python -m koifp.morph
python -m koifp.blind
python -m koifp.rescue
python -m koifp.contacts
python -m koifp.pixels
python -m koifp.review
python -m koifp.ledger
python -m koifp.origin
python -m koifp.astrometric
python -m koifp.repeat
python -m koifp.detector
python -m koifp.trials
python -m koifp.compare
python -m koifp.heartbeat
python -m koifp.long
python -m koifp.audit
python -m koifp.inject
python -m koifp.gaia
python -m koifp.figures
python -m koifp.checks
```

Run with fresh checkpoints when changing code or catalogues. A repeated run
can reuse per-star cache files even if settings have changed. The
[decision table](../results/koifp/review.csv) records the interpretation
after inspection. It is maintained separately from the scripts.

Public inputs and transient products stay under ignored `data/` and `cache/`.
The scripts record the selection queries, file digests and derived measurements.
Tables from NASA can change. Compare [input hashes](../results/koifp/inputs.csv)
before comparing the results. The [Zenodo note](https://doi.org/10.5281/zenodo.25673438)
defines the external epoch for the replay and forced-window checks.

## Samples and search

* [inputs.py](inputs.py) queries the NASA Exoplanet Archive TAP service.
  The primary sample uses `cumulative.koi_disposition = 'FALSE POSITIVE'`.
  The supplement includes additional stars with either disposition field
  set to FP in Q1–6, Q1–8, Q1–12, Q1–16, DR24, DR25 or the DR25 supplement.
  The 607 historical entries include duplicates across releases. Keep every
  matching host's ordinary TCEs from Q1–12, Q1–16, DR24 and DR25. Parse all
  19,536 input IDs in the pinned NASA inverted run and verify them against its
  output before selecting hosts. The survey counts only `search=all` records
  in [scores.csv.gz](../results/koifp/scores.csv.gz). Additional `near` rows
  store distinct positive maxima within 2.5 d of a non-inverted epoch.
* [light.py](light.py) uses the original usable-quarter and zero-quality
  masks. All times are BKJD (TDB), durations are days unless labeled hours
  or cadences, flux differences are ppm. At each center [scan.py](scan.py)
  subtracts the mean of two adjacent equal-width windows. Widths in long
  cadences are 3, 5, 7, 11, 17, 25, 37, 53, 75, 99 and 123. The score uses the
  greater of a white-noise floor and a robust quarter scatter. For singles
  we also score the weaker of the two slope-corrected edges. Require a
  positive SAP excess, retain at most 50 peaks per width above a score of
  four and merge to 80 per star. Archive folds use clipped contrasts and
  at least two contributing cycles.
* [blind.py](blind.py) and [ffa.cpp](ffa.cpp) fast-fold time-binned
  contrasts without ephemerides. Widths of 7, 11, 25 and 53 cadences use
  2, 4, 8 and 17 cadence bins respectively. Periods start at eight widths
  or one day, whichever is longer. The upper bounds are 110, 235, 465
  and 760 d, also limited to half the baseline. Keep up to five separated
  peaks per width above 5.5 with at least three contributing cycles.
  The search is incomplete for short pulses on long orbits and for two
  or fewer events.
* [profile.py](profile.py), [vet.py](vet.py) and [morph.py](morph.py)
  test SAP agreement, both adjacent windows, influence of one point
  or cycle and quarter boundaries. Fit a positive limb-darkened template
  against smooth, triangular and flare profiles with a local quadratic.
  The advantage is the difference in squared matched amplitudes divided by
  residual variance. These are ranking diagnostics. [review.py](review.py)
  requires positive advantage, fitted S/N ≥ 5, edge > 0.55, SAP height above
  a quarter of the fitted height, a shallow outer trough and width between
  0.09 and 2.6 d below 10% of the period. The independent-period shortlist
  also requires score ≥ 7, at least three cycles and duty fraction < 0.032.
  `wide_visits` and `clear` use a separate local baseline extending to three
  durations or 0.4 d. A clear visit has PDCSAP and SAP S/N of at least 3 and
  2, with linear and two-sided contrasts above 30% of the quadratic excess.
* [contacts.py](contacts.py) tests single peaks for two sharp contacts,
  a quiet extended baseline, six samples, fitted and wider S/N ≥ 8,
  SAP S/N ≥ 3 and shape advantage ≥ −1. [rescue.py](rescue.py) extends only
  this branch to original Kepler solutions with measured inclination,
  P ≥ 35 d and |i − 90°| ≤ 3σ + 0.3°. For the loose draw comparison in
  [isolated.csv](../results/koifp/isolated.csv), match predicted amplitude
  and width within a factor of two and time within one duration. The row
  describes the nearest qualifying solution. A match is a prompt to check
  the other predicted events.
* [pixels.py](pixels.py) uses the original pixel regression, with and without
  motion terms and 161 comparison centers. `pixel_ok` requires motion-corrected
  aperture and profile scores above 4, full-stamp score above 2, offset within
  the empirical 95% injection radius, and a brightest pixel within 1.7 pixels
  of the KIC location. PRF fits of the external event use its reported window.
  [repeat.py](repeat.py) takes the highest-ranked eligible period per host
  outside the cached EB list, P ≥ 15 d, duty < 0.04 and at least two clear
  visits. Test up to six images favoring distinct seasons and high paired
  S/N. The four extra probes use their stated fixed clocks. The image
  selection favors strong visits.
* [detector.py](detector.py) uses spacecraft cadence numbers, same-channel
  peers, rolling-band diagnostics and a known inverted EB. [ledger.py](ledger.py)
  masks ±0.65 KOI durations around all cumulative events on inverted PC
  hosts. It uses a wider quadratic baseline and reports scatter errors over
  the retained events. [trials.py](trials.py) uses seed 9449320 to compare
  the fixed 88.913 d statistic with 128 blocks of 8,192 random ephemerides
  per period range, excluding overlap with the original events. Trials share
  the same photometry. None of these diagnostics yields a global p-value.

## Follow-up

[origin.py](origin.py) matches DR4 sources after propagation to epoch 2000.
[astrometric.py](astrometric.py) profiles the usual five astrometric terms and
four projected sine and cosine coefficients at selected periods. The scale
factor uses residual scatter. The circular benchmark uses a dark 0.2 solar
mass companion, 1.5 solar mass primary and a reduced parallax. This estimate
is sensitive to stellar properties, eccentricity and the annual parallax
degeneracy. [long.py](long.py) separately scans 6 to 10,000 d for stars with
passing isolated images, excluding the known inverted EB. It compares free
phase with central foreground conjunction. The joint KIC 9008125 diagnostic
ties the RV amplitude to the dark astrometric orbit, allows 500–15,000 d,
and repeats with noise floors of 0.03 mas and 1 km/s. Report local model
comparisons only.

[compare.py](compare.py) varies the baseline around two eclipse-related
aliases and gives stellar benchmarks and phase-fixed RV checks. For KIC
4856592 and 3558803 the RV probes use exploratory astrometric periods
near 33.6 and 46.7 d. [heartbeat.py](heartbeat.py) compares a pulse with
an [eccentric tidal model](https://www.astrouw.edu.pl/ogle/ogle4/OCVS/lmc/hb/paper1.pdf)
plus a term proportional to orbital velocity. It fits 160 phase bins from
Q0–8 and tests Q9–17. The period and initial window were selected on all
quarters. The RV comparison allows either sign of the velocity coefficient.

[audit.py](audit.py) replays Q8 directly from verified data and the original
Kepler detector. [inject.py](inject.py) uses seed 2161250 plus quarter,
a minimum of 80% coverage in the central and two neighboring windows,
and a center tolerance of a quarter duration. It compares the old maximum
grid score with inclusion among the new per-width first-pass peaks, before
merging or downstream checks. [gaia.py](gaia.py) fits Gaia positions, tests
the forced epoch and checks the spectra. The eccentric comparison for
KIC 9449320 uses e = 0–0.95 in 0.05 steps and argument of periastron every
5°. Its cost bound assumes edge-on orbits, a dark companion and the
catalogue parallax. The spectroscopic stacks are diagnostics only.

## Clean replay

We recompiled the folding kernel and rebuilt the curves, windows, profiles,
shape fits and contact checks from the Kepler packages in a fresh directory.
The replay included the union of the comparison stars and all KICs in
`isolated.csv`, `periodic.csv`, `review.csv` and `positions.csv`, plus 50
other stars sampled from the sorted archive-period host IDs with
`random.Random(2161250)`. The light-curve arrays agreed exactly for 471
stars. All four stage files per star and the 344 independent-period files
had identical SHA-256 digests. This checks the photometric selection before
the image and Gaia fits.

## Offline verification

The evidence reader is MCEG 0.3.1. From the repository root run

```bash
python3 -m koifp.checks
reader=.venv-mceg/bin/mceg
"$reader" state mceg/studies/koifp.yaml --verify mceg/koifp-release.json
"$reader" audit mceg/koifp-release.json --root . --map /files
for name in search_review recovery_review origin_review
do
    "$reader" check mceg/contracts/koifp.yaml --root . --assessment "$name" --plain
done
```
