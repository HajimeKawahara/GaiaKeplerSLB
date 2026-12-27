# Reproduce the Kepler and K2 search

Read the [protocol](../README.md) for the initial design and the
[results](README.md) for the subsequent decisions. The commands below start
at the project root. A clean rerun needs access to the public archives.
This snapshot used about 106 GiB of input files and 25 GiB of cache.
Keep a separate working directory for a revised run. A checkpoint can reuse
an earlier result even after code changes.

## Dependencies

`GAIATESS` defaults to `../GaiaTessSLB`. This run used the sibling working
tree at Git HEAD `29c82790f55baf06913ce2782c82efc014ea5394`. Some modules
were outside that commit. [software.json](software.json) gives the hashes
of the loaded sibling modules, four C++ kernels and Python versions.
The [survey contract](../mceg/contracts/survey.yaml) pins the local modules.
The sibling supplies the search kernels, `catalogs/selection6/kepler_stars.csv.gz`
for the earlier sample, TESS PRFs and
`data/raw/openorbit_20261223/OpenOrbit_v2.4.fits` and the accompanying
`covariance_precision.csv` from the
[OpenOrbit release](https://caltech.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3).
The search reused 987 K2 light curves from
`results/selection6_search_20261223/kepler_light/archive` under that root
after checking the MAST hashes. It can fetch them from MAST if absent.
It also reuses the sibling's cached MAST images when present.

```bash
export GAIATESS="$PWD/../GaiaTessSLB"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install numpy==2.5.5 scipy==1.18.1 astropy==8.0.3 astropy-healpix==2.0.1 \
    fitsio==1.4.2 pyarrow==27.0.0 matplotlib==3.11.2 requests==2.34.2 tess-prf==0.1.3
mkdir -p cache/catalog results/pilot
g++ -std=c++17 -O3 -shared -fPIC "$GAIATESS/scripts/search/selection6/local_snr.cpp" -o cache/local_snr.so
```

The original environment used Python 3.12.3, g++ 13.3 and the sibling
virtual environment for `PRF`. The analysis loads the sibling package
directly. The evidence reader has a separate environment.

## Execution order

```bash
python -m slb.archive lists
python -m slb.archive pilot
python -m slb.pulse
python -m slb.controls
python -m slb.examples
python -m slb.catalog Kepler K2
python -m slb.sample prepare enrich join
python -m slb.inventory index
python -m slb.field
python -m slb.inventory roster association
python -m slb.ephemeris
python -m slb.orbits
python -m slb.survey matches --workers 4 --processes 5 --log verified
python -m slb.inventory snapshot
python -m slb.timing
python -m slb.visits
python -m slb.motion
python -m slb.pairs
python -c 'from slb.pairs import reference; reference()'
python -m slb.stack
python -m slb.sensitivity
python -m slb.motion --inject
python -m slb.motion --phases
python -m slb.figures
python -m slb.screen --final
python -m slb.broader --final
python -m slb.follow times --final
python -m slb.follow pixels --final
python -m slb.follow combine --final
python -m slb.repeats --final
python -m slb.shapes --final
python -m slb.reductions --final
```

The next commands replay the selected follow-up and recorded judgments.
The two lead IDs, initial fits, extra comparison stars and review notes were
chosen after inspecting the search. These steps apply to this sample.

```bash
python -m slb.scene
python -m slb.lead
python -m slb.stability
python -m slb.velocities
python -m slb.xtalk
python -m slb.other_epochs
python -m slb.movers
python -m slb.drift
python -m slb.checks --final
python -m slb.candidate_figure
python -m slb.ledger
python -m slb.disposition --final
```

## Read the ledgers

- [Sources](sources.json) retains input names, digests, TAP queries and Gaia
  file ranges. [Products](products.csv.gz) uses one row per target and
  section. Kepler members passed the archive MD5 list and K2 files passed
  SHA-256. The separate [control inventory](comparison_files.csv) includes
  the comparison apertures. [Kepler](Kepler_sections.csv) and
  [K2](K2_sections.csv) use the mission roster, including requests without a
  standard light curve. K2 split parts retain their archive identifiers.
- [Targets](targets.csv) gives the mutual orbit match and the full-field
  check. Positions propagate from Gaia 2017.5 to J2000. The 2 arcsec and
  two-magnitude cuts precede a search for other Gaia stars in the field.
  A second star within 2 arcsec flags an ambiguous field. The
  [exclusions](excluded.csv) describe rejected pairs within 2 arcsec.
  Treat Gaia IDs as strings or 64-bit integers. BKJD means BJD(TDB) − 2454833.
  Periods, epochs and widths are in days. Positive flux amplitudes are in ppm.
- [Orbits](orbits.csv) describes 70,362 predictions. Use `solution` and
  `node` in [timing.csv.gz](timing.csv.gz) to recover the per-event counts.
  Each solution starts with 4,096 correlated samples before physical cuts.
  The random seeds combine the Gaia ID with 20261227 for NSS and 20261223
  for OpenOrbit. The catalogs reuse Gaia observations. Pure astrometric
  solutions permit both nodes. An SB1 alone assumes a central crossing.
  Stellar draws use FLAME with a 15% uncertainty floor and flagged
  solar defaults where missing. An astrometric mass assumes a dark secondary.
  The draw index spans the concatenated branches.
- The [primary screen](screen.csv) requires a supported rise within half
  its detected width of a predicted center on a detached crossing. Width
  ratios span 0.4–2.5 and height ratios 0.1–3. The two scales use a
  0.3–1.4 M☉ white dwarf or a 1.2–100 M☉ point lens. A repeat requires
  distinct cycles on a common supported draw. For K2 singles a supplementary
  SAP test fits a local response in detector position and time using up to
  24 neighbors over 1.21 d away. These events have `route=motion`.
- The [relaxed screen](broader.csv) tests stars with nominal P ≥ 35 d
  and an inclination within 3σ + 0.3° of edge-on or a conditional SB1.
  It considers at most four strong stable rises per star, with score ≥7
  and either score ≥12 or at most eight qualifying rises. It requires
  four detached draws within max(0.02 P, 1.5 D) at broadly compatible
  scale, allowing a miss of the stellar disk. Its selected draws can have
  large impact parameters. They are starting points for review.
- [Supplementary fits](secondary.csv.gz) include both signs. One search
  uses a bank of compact-lens predictions without requiring an individual
  peak. The other fits phase from paired peaks within three catalog period
  errors, limited to 0.5–1.5 times the period. Seeds use 883792 and 518251,
  respectively, with source ID. Each has 31 section rolls. From
  [4,639 maxima](secondary_screen.csv), 95 clocks enter follow-up with
  score `z` ≥5.5, roll rank ≤0.0625, height ratio between 0.05 and 3
  and width below 2.5 central durations. [Additional tests](repeat_checks.csv)
  use 1,023 rolls for 83 selected stars and remove five sinusoidal components
  learned outside the events. Ranks for correlated choices are descriptive.
- [Clocks](clocks.csv) and [visits](visits.csv) join on `test` and `name`.
  `input` uses the selected prediction. `anchored` keeps its period and uses
  the detected epoch and width. `alias` separately tests the cycle count
  selected from the peak separation. Each measurement uses the nearest of
  six widths in log space. `drop1` omits the highest score. `other_z`
  excludes the initiating event. A missing measurement is distinct from
  a null result.
- [Pixels](pixels.csv), [slices](drift.csv), [flags](flags.csv) and
  [shapes](shapes.csv) join by test, section and time. The supplemental
  clocks inspect up to three strongest visits. The review summarizes the
  strongest one. `margin` is the pulse advantage over a step, flare or
  smooth profile in local noise units squared. Correlated noise and the
  template search limit its interpretation. The heuristic warnings order
  unresolved cases. `individual` denotes an explicit event or system note.
- The [injection panel](injection_stars.csv) uses seed 20261227 and
  alternating periods of 387.263 or 845.821 d in Kepler and 32.267 or
  394.177 d in K2. Each star has one random phase anchored to a usable
  part. Eleven subexposures average the pulse before multiplication
  into both fluxes and quality filtering. The detector scans all six
  widths again. In [injections.csv](injections.csv), use either the
  `cycles=all` totals or the individual cycle groups. Eligibility tests
  the exact center and injected width. Counts include pre-existing peaks.
  The experiment starts from delivered fluxes and excludes pipeline
  processing, orbit selection, pixel tests and human interpretation.
- The 15 phase shifts add multiples of 1/16 of each draw's period.
  [Native comparisons](phases.csv) include unique non-control stars
  with listed products, including zero-window stars. [K2 comparisons](motion_phases.csv)
  use searchable unique stars and count a hit with either SAP check.
  Stars without windows add no hits. Only primary-screen hits enter
  these counts. The same sign and phase controls do not calibrate the
  relaxed search or the final ranking.

## Numerical cross-checks

The release check reread all 256,560 light curves and verified the archive
checksums and the individual product digests. A fresh build of the detector
repeated the blind search without detection checkpoints on the union of
the review list, injection panel, nine pilot systems and KIC 8557406.
All 1,012 stars, 11,167 light curves and 15,513 signed peaks reproduced
the stored file metadata, noise scales and peak records.
Rerunning the 15,300 injections on these fresh detections reproduced the
per-trial results, the summary tables and the K2 motion test exactly.

For all 773 stars in the review, a fresh set of predictions from the
1,493 catalog solutions reproduced every stored draw array and all 49,955
event, solution and node links, including the phase comparisons.
The audit checked each of the 310,162 signed events against the available
solution and node counts, all 935,209 timing records, and the selected
draws for the 627 primary events. It verified 24,459 visits against 2,325
clocks and reconstructed the zero-shift counts for both signs. A separate
output directory reproduced all 90 derived tables, fit records and figures
using the archive files and intermediate checkpoints. This was a partial
rerun of the calculations. It did not download a second copy of the survey.

## Evidence and verification

The joint fits use Kepler and Gaia epoch astrometry once. They project out
position, motion, parallax and a local quadratic flux baseline. They assume
a cold white dwarf radius, linear limb darkening of 0.6 and FLAME
constraints, and test both signs of the transit chord. In each target
directory `joint.csv` includes alternative windows, flags, dilution and
stellar assumptions. `local_fit.json` stores the covariance. In
`rv_forecast.csv`, subtract the velocity on 2027-05-01 from each modeled
velocity to obtain `delta_kms`. Propagate the difference of both velocity
gradients through that covariance to obtain `delta_formal_kms`. The sky
positions in the summary use Gaia proper motions from epoch 2017.5 to
2027-05-01, ignoring the small parallax and orbital offsets. The two
`crosstalk.csv` files retain a failed legacy FITS checksum flag. Each
selected image extension was checked byte for byte against a second
archive endpoint. The model uses a reference image before the event.

The project stores retrieved measurements under ignored `data/` and
working arrays under ignored `cache/`. MCEG holds metadata and hashes.
The following commands check the recorded version offline after setup.

```bash
python3.12 -m venv .venv-mceg
.venv-mceg/bin/python -m pip install mceg==0.3.1
reader=.venv-mceg/bin/mceg
"$reader" state mceg/studies/pulses.yaml --verify mceg/release.json
"$reader" audit mceg/release.json --root . --map /files
"$reader" check mceg/contracts/pilot.yaml --root . --assessment recovery_review
"$reader" check mceg/contracts/pilot.yaml --root . --assessment alternatives_review
"$reader" check mceg/contracts/survey.yaml --root . --assessment coverage_review
"$reader" check mceg/contracts/survey.yaml --root . --assessment candidates_review
"$reader" check mceg/contracts/survey.yaml --root . --assessment sensitivity_review
```

The fourth literature comparison remains scientifically unresolved. An
unknown assessment there preserves the conflict. File checks verify recorded
identities. Numerical reproduction requires the archive inputs and tools above.
