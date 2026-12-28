# Kepler and K2 pulse search update

[Results](../results/rescan/README.md) · [Original survey](../README.md) ·
[KOI false-positive search](../koifp/README.md) · [MCEG study](../mceg/studies/rescan.yaml)

The [KIC 2161250 audit](../results/2161250/README.md) motivated two changes.
Look for sharp contacts before imposing a quarter-wide significance cut.
Check the measured pulse time by fitting Gaia epoch data even when the
finite orbit sample misses conjunction. Keep the original detections.
This is a retrospective extension of the original DR4 NSS and OpenOrbit
v2.4 sample, including ambiguous counterparts. A KOI label, period or
transit time plays no part in selecting the census or the individual peaks.
Archive periods enter a separate repeat test.

## Selection

* Read the original long-cadence packages and compare the SHA-256 of
  every member with the published [product inventory](../results/products.csv.gz)
  and [pilot inventory](../results/pilot/files.csv). Use the same quality
  masks and retained times. Compare counts before any further selection.
  Include all nine pilot stars. Six are outside the census.
  In tables, `number` is KIC or EPIC, `section` is quarter or campaign
  including split labels, times are BKJD = BJD(TDB) − 2454833, lengths
  are days and relative fluxes are ppm. Keep Gaia identifiers as integers
  or strings.
* In each section, divide SAP and PDCSAP by their respective medians.
  For K2 also repeat the test on a subset with SAP corrected for motion
  using [position neighbors](../slb/motion.py). Zero the weights of
  neighbors within 2.65 d. Require ten remaining neighbors per cadence
  and at least 80 such cadences. Use the PDCSAP values at the same times.
  The two reductions share photons.
* Run [the contrast search](../koifp/scan.py) on both signs using 3, 5,
  7, 11, 17, 25, 37, 53, 75, 99 and 123 cadences at 0.0204335982 d.
  Compare the central mean to the average of the two adjacent equal-width
  means. Require 68% central coverage, 55% on each flank and room for all
  three windows in the section. Divide by the larger of the white-noise
  estimate and the robust scatter for that width and section when
  estimable. For seven or more cadences, also score the weaker of the two
  slope-corrected contact steps. Rank by
  `max(z, min(sharp / 2, 2.5 * z))`. This differs from the original score.
  Require a score of at least four and a matching SAP sign. Retain up to
  50 local maxima per width and 80 separated peaks per target, sign and
  reduction. These limits apply across sections.
* Check a [two-sided profile](../koifp/vet.py) with PDCSAP and SAP scores
  of at least six and three, robustness to removal of a sample, and positive
  contrast above both flanks. Refit center and duration with a
  [pulse, smooth maximum, triangle and fast rise](../koifp/morph.py).
  [The isolated cut](../koifp/contacts.py) requires two positive steps,
  quiet flanks, at least six in-pulse samples, fitted and wide-baseline
  scores of at least eight, a wide SAP score of at least three and pulse
  advantage of at least −1. The baseline extends to ±max(0.4 d, 3 widths).
  Merge detections of the same sign and section within half the larger
  width, taking the native detection first. Apply the same time tolerance
  to identify old signed triggers. Record the nearest old trigger and
  separately flag overlap with any trigger passing the old support test.
  The prior KOI search is cross-referenced
  only after selection.
* At the [pilot windows](../results/pilot/windows.csv), compare each
  original detection with both the new peak and isolated tests, regardless
  of whether Gaia lists an orbit. Repeat on seven published comparison
  windows on four stars from the [pilot image table](../results/pilot/pixels.csv).
  Use half the detected width around each reference time.
* Test all phases at each modeled Gaia period between 1 d and the observed
  time span. Independently run [fast folding](../koifp/blind.py) using
  widths of 7, 11, 25 and 53 cadences from max(1 d, 8 widths) to the
  smaller of half the span and 110, 235, 465 and 760 d respectively.
  Retain up to five peaks per width. Both searches propose trials from
  native photometry and evaluate both reductions where available.
  Also pair positive-advantage peaks of fitted S/N ≥5 and duration
  0.09–2.65 d in each reduction. Require a period at least ten times
  the mean width.
  For the nearest integer cycle count, require similar heights and widths
  within a factor of two and separation consistent with three catalog
  period errors per cycle plus half a width. Keep up to three pairs per
  solution and reduction. Relabel split campaigns consecutively for
  the phase fits and preserve the original labels in the tables.
* As a separate Kepler comparison, scan all phases at
  [KOI FP and TCE periods](../koifp/inputs.py) on these same hosts.
  Include all four ordinary TCE deliveries and the
  [NASA DR25 inverted run](https://github.com/nasa/kepler-robovetter/tree/0266fad7a1ce50be01ff8e08d805c098b53fcd82),
  including stars that never had a KOI. For each inverted record, also
  start a profile fit at the supplied epoch and duration. The shape
  fit can adjust both. For K2, test every usable period from the NASA
  [K2 Planets and Candidates table](https://exoplanetarchive.ipac.caltech.edu/docs/API_k2pandc_columns.html)
  in each available reduction, including false positives and refuted planets.
  Deliveries can duplicate a signal. All routes use the
  [coherence](../koifp/vet.py) and [shape](../koifp/review.py) cuts.
  The blind folds also require at least three cycles, score ≥7 and duty
  fraction below 0.032. Repeat all routes with inverted flux.
* Measure each covered visit in a single section. A clear visit has
  PDCSAP score ≥3, SAP score ≥2 and excess above each flank and the
  linear trend greater than 30% of the fitted mean. Flag a possible
  missing pulse when the score is below two and the fitted peak would
  exceed five local errors. Gaps do not count. Several profiles can
  describe the same visits. A `P` or `D` suffix labels a proposed
  brightening or dimming ephemeris. The signed integer after a slash
  labels the cycle relative to the fitted reference time.
* Separately enumerate all K2 hosts with a `FALSE POSITIVE` or `REFUTED`
  disposition outside the Gaia orbit census. Download the listed
  long-cadence files with [manifest checks](../slb/survey.py).
  Repeat the isolated, blind and archive tests at both signs, including
  any other ephemerides on the same host. Test the images of all positive
  singles and up to six clear visits per positive repeat with at least two
  such visits. The `k2fp_*` tables keep this supplement separate.
* For a Kepler comparison, take all 95 stars with a DR25 inverted event
  marked `PC`. This label refers to a transit candidate after sign reversal.
  Apply the same tests outside the census to all inverted TCEs on these
  hosts, including other signals with an FP label. The `invpc_*` tables
  record this targeted comparison. The full set of inverted events was
  tested on the original orbit sample only.

### Additional coverage

Keep the main masks and injection sample fixed. In a [separate search](rolling.py)
include sections where the clean sample contains fewer than half the
finite cadences, plus all listed sections of stars without an original
or updated search window. Allow only
[rolling-band bits 18 and 19](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/KSCI-19116-002.pdf#page=37)
in addition to the original quality-zero data. Keep other sections at
the original mask. Repeat both signs of the individual, all-phase Gaia
and blind searches on all sections of each affected star. Keep isolated
events containing an added cadence and repeat profiles with at least
one such visit. Prefix their identifiers with R. A profile can include
previously selected visits. For the two reductions the flag count uses
all additional native samples within the measured interval.

Apply the image checks with the same expanded mask to each new positive
window and to the flagged clear visits of positive folds with at least
two clear visits. Check the same channel using expanded curves for
available targets and original curves for the others. Repeat the NASA
period test at both signs on the two FP hosts with listed files and
no usable standard section, EPIC 228729473 in the census and 204760247
in the supplement.

The remaining off-census host, EPIC 207517400, has no dedicated light
curve in the manifest. Use the [Campaign 0 extraction](c0.py) at the
NASA position on the stamp of EPIC 202136151. Project the coordinates
on the WCS, add the median pointing correction, and sum radii of 2
and 1.3 pixels after subtracting the median of the fainter half of
the pixels. Use quality-zero cadences with finite measurements. Run
both the standard position correction and a second version using up
to 48 of the 300 closest positions within 0.12 pixel and more than
2.65 days away. Require ten comparisons. For the latter, the linear
fit uses shifts in units of 0.04 pixel and time in units of 20 days
with weights `1 / (0.01 + (distance / 0.12)^2)`. Run both signs of
the blind, isolated, free-phase and fixed-epoch searches.

For the spatial correction, also predict the local flux in each pixel
with the first linear step and subtract the in-dip residuals from the
off-dip residuals 0.65 to 1.5 durations away. Register the median scene
within 4.4 pixels using the five Gaia sources brighter than G = 19.5
within 18 arcsec. Compare the best-fit position of a PRF averaged over
the in-dip pointings to those sources. The offsets are diagnostics
without a localization confidence region. The `amp` and `sap` columns
in [these visits](../results/rescan/c0_visits.csv) use the larger and
smaller aperture respectively.

For [EPIC 205288564](../results/rescan/alternate_search.csv), PDCSAP
has a nonpositive median even after including rolling-band cadences.
Keep the same expanded mask on SAP and use the common cadence numbers
with EVEREST, then K2SFF BESTAPER, in place of PDCSAP. Require finite
corrected fluxes and times differing by less than 0.01 d. Exclude
K2SFF moving points. Repeat both signs of the same three searches.
The [K2 extension](extension.py) accounts for each star without a
standard morphology window. For EPIC 205288564 it lists the K2SFF
result. Count each target only once.

### K2 Campaign 9

[NASA released Type 1 pixel files](https://keplergo.github.io/KeplerScienceWebsite/k2-campaign-9-data-available.html)
for the two halves of this campaign. No standard light curves were
available. Use the [pixel extraction](c9.py) for all 28 census stars
with a Campaign 9 request. Check the two files per target against the
MAST manifests. On quality-zero cadences with finite pixels, use fixed
radii of 4.5 and 2.5 pixels around the WCS target. Extend both apertures
along columns within 2.5 pixels of the target for pixels with a median
above 60,000 electrons/s and their two neighbors above and below.
Use the faintest 60% of the remaining pixels as a background sample.
Subtract their median baseline and the median of their per-cadence
changes from that baseline. Estimate the position using the smaller
aperture's center of light. Apply the K2 motion correction to both sums
when enough cadences remain.

Search the wide and narrow apertures as a pair in place of PDCSAP
and SAP. Use both signs, the same isolated tests, the all-phase Gaia
test and blind folding. Check full-width timing and scale on isolated
events. Also measure all covered conjunctions of viable draws with
local quadratic baselines. For a repeat require two or more cycles of
one draw with wide and narrow scores above five and three, respectively,
height 0.1–3 times predicted and two-sided and linear contrasts above
30% of the measurement. These light curves are sensitive to aperture
losses, saturation, crowding and motion. Keep the results separate
from the survey rates. [C10a](https://keplergo.github.io/KeplerScienceWebsite/k2-data-release-notes.html)
has six days of offset pointing and is outside the pixel extraction.

For all positive singles from the rolling-band and Campaign 9 searches
and positive rolling-band periods with at least two clear visits,
also run the preferred Gaia epoch and SB1 fits described below. The
`extra_*` tables store these checks.

### Checks near the selection limits

[Revisit](margin.py) every positive and negative peak for which the
[wide profile](../koifp/contacts.py) was measured, before the isolated
cut. Check conjunction and scale on each usable Gaia draw as below.
Count the cuts missed among the two steps taken together, two separate
flank scatter criteria, central scatter, minimum fitted and wide score,
SAP score, advantage over other shapes and sample count. A single
failure defines the first group. Separately flag peaks on two or more
different cycles of one draw, irrespective of the number of cuts missed.
Count distinct targets by sign, mission and phase shift. Keep this audit
separate from the original selection and injection rates.

For every positive peak in either group, measure the image and fit the
epoch constraints as for individual pulses. Keep the two K2 reductions
separate. Also run the local correlated-noise fits for Kepler. For each
peak and catalog solution, take the draw with the most distinct matched
cycles, breaking ties by time residual. At the other predicted passages,
count clear visits and possible absences. An absence requires a score
below two where 80% of the measured excess exceeds five local errors.

## Orbital and instrumental tests

* Reuse the [survey draws](../slb/orbits.py) and [node tests](../slb/timing.py).
  Test half a duration in time, 0.4–2.5 times the predicted duration
  and 0.1–3 times the predicted excess of a viable lens. For a repeat,
  require the same draw at the first and last clear visits, preserving
  the cycle count. Compare 15 shifts of the predicted time in steps of
  1/16 period and the inverted search, excluding pilot stars. These
  dependent comparisons cannot calibrate a false-alarm probability.
* For isolated rises also check one full duration in time with amplitude
  and duration within a factor of two. A third route relaxes the impact
  parameter. Require four detached draws with companion mass in
  [0.25, 100) solar masses, time within max(0.02 period, 1.5 durations),
  width 0.18–3 times central duration and height 0.05–3 times predicted.
  Require inclination within three formal errors plus 0.3° of edge-on
  when available. SB1 alone assumes a crossing. The union of the three
  routes gives 66 events. These labels do not gate the image or epoch fits.
* Measure uncorrected and pointing-corrected difference images for every
  isolated rise. For every positive repeat profile with two or more clear
  visits, take up to six strongest clear visits. The corrected aperture
  and profile scores must both exceed four, the whole-stamp score must
  exceed two, and the offset must be within the 95th percentile of
  stationary injections. Require the brightest pixel within 1.7 pixels.
  Record sparse images separately. For all isolated Kepler census rises with
  measured corrections and profile score ≥3 in either image, fit the
  [calibrated PRF and neighboring sources](../slb/scene.py). Compare to
  injections at the primary location. In `prf.csv` the fitted point
  source scale `fixed_ppm` uses the total aperture flux as the reference.
  Multiply by `aperture_fraction` to predict the aperture contrast.
  Divide that product by `target_fraction` to estimate the undiluted
  contrast. The two loss columns compare a source fixed to the target
  with the best of the fixed neighboring positions. The image test can
  lose known lenses.
* On the same images, fit the PRF at the target and a separate
  [single-pixel model](../results/rescan/concentration.csv) on the most
  positive standardized pixel. Weight both by the same pixel errors
  and constrain the amplitudes to be nonnegative. Positive `delta`
  means a smaller weighted squared residual for the pixel model.
  Record the signed PRF score after removing that pixel (`others_z`).
  Repeat both fits and the pixel selection on each off-time image
  injected at the measured PRF amplitude. Report the fifth percentile
  of the reduced score and the 95th percentile of the difference in
  losses. These scores ignore pixel covariance. Comparisons share
  cadences and do not give independent probabilities.
* In a separate [combined image check](stack.py), measure every covered
  cycle of every positive repeat, including weak or absent visits and
  the two supplements. Exclude the expected pulses when building
  comparison images. For each of the aperture sum, empirical profile and
  whole stamp, compute an inverse variance weighted mean. Inflate errors
  by the square root of reduced χ² if it exceeds one. Also report the
  aperture score after removing the highest individual score with the
  same error inflation. Rotate aperture first moments into east and north
  in arcseconds using the pixel WCS. Compare the combined offset to
  1,024 stacks of random off-time images with the mean excess added at
  the empirical aperture profile. This approximation ignores cross-visit
  covariance and offsets between the aperture photocenter and primary.
  As an exploratory screen require at least two measurements, aperture
  and profile scores above four, a whole-stamp score above two, an
  aperture score of at least three after removing the strongest visit
  and an offset within the 95th percentile. Apply the alias and preferred
  Gaia tests to the 25 additional census periods in this subset. For
  the extra SB1 tests use the first and last measured image times.
* On every isolated rise and every selected K2 repeat visit,
  compare other targets on the channel at the
  same spacecraft cadence. For K2, measure fixed windows in the pipeline
  curves, EVEREST 2.0 and K2SFF v1, including all 21 apertures. Use
  BESTAPER for the primary K2SFF comparison. A missing fit is a gap.
  Measure the halo separately. For all signed isolated events and selected
  repeat visits, also count other isolated events within two cadences
  across channels. Test same-width extrema away from each positive event.
  Inspect shorter periods outside the selected windows and intermediate
  phases of period divisors 2–12.
* For every positive profile with at least three clear visits, including
  the inverted and K2 FP supplements, scan the same width for a dip.
  Use an even phase grid with four samples per width, rounded up to
  the next even count and capped at 4,096. At each phase take the
  median across cycles of the excess above the mean of the two
  adjacent windows. Require 60% central coverage and 55% in each
  flank, all in one section. Record phase zero, half a cycle and the
  deepest PDCSAP contrast at least two widths from phase zero with
  at least three visits and 70% as many as at phase zero. Report SAP
  at the same phases and PDCSAP for even and odd cycles separately.
  Count visits with the expected sign against both flanks in both flux
  series. Background and scatter are the median and 1.4826 times
  the median absolute deviation across eligible comparison phases.
  These correlated values give context for the selected extremum.
  Include all [Kepler Eclipsing Binary Catalog](https://keplerebs.villanova.edu/)
  periods on each target from the original ephemeris cache.
* Recheck every isolated rise and measured repeat visit with a
  [KOI](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html)
  or [K2](https://exoplanetarchive.ipac.caltech.edu/docs/API_k2pandc_columns.html)
  epoch and duration on its host. Use all dispositions. Mask the union
  of the published windows, extending to 0.6 durations plus half a
  cadence on either side. Use just the published epoch for a missing
  period. In each reduction, fit a quadratic outside 0.65 pulse widths
  in the same section. Use a half-window of 3.5 widths or 0.7 d,
  whichever is longer, capped at 42% of a repeat period. Require six
  remaining samples on each side and three within 0.45 widths.
  Average the central residuals before and after masking. Retain both
  tests, even when the mask removes central samples. Report paired
  medians only for visits measured both ways. Times are fixed.
  This is a baseline sensitivity check. It does not reclassify the
  catalog signal or remove hosts from the search.
* Fit **every isolated rise in the census**, including image failures and
  events with zero sampled crossings. For positive repeats with at least
  two clear visits, fit those within three period errors plus half a pulse
  width of a catalog period, or with at least one centered image.
  Fit Gaia along-scan transit means with and without a central
  foreground crossing at the measured time. Prefer the OpenOrbit seed
  when available and repeat the nominal test from every remaining
  astrometric catalog solution in `other_seeds.csv`. Let the period vary locally by up to
  min(0.06 P, max(6 σP, 0.0003 P)) for singles. Lock it for repeats.
  Try both node starts and a circular start. For singles also try
  periods connecting each Gaia node to the pulse over the nearest
  integer number of cycles. Expand the free inclination range if the
  original solver reaches its cosine bound. If a nested fit finds a
  lower minimum, restart the free solution there and record the restart.
  Retry a failed free solution with a three-point numerical Jacobian.
  If the constrained fit still fails after extending the limit to
  20,000 evaluations, allow 5,000 more with a dogbox step.
  Repeat single fits from the preferred seed with an added 0.08 mas
  noise floor. Record boundary and convergence
  flags. A fixed period outside the allowed free interval makes the fits
  non-nested. Differences in χ² are local diagnostics.
* Repeat the preferred single-event fit at the measured time and at
  15 shifts spaced by 1/16 of the catalog period from −7/16 to +8/16.
  Refit the orbit at each time. Use the lowest free χ² found across
  the 16 optimizations as the common reference for that event. Repeat
  for dips on those same stars. Exclude the pilot when counting unique
  stars with at least one interior constrained fit at Δχ² ≤1, 4 or
  20. Count all rises, rises with a passing simple image and the two
  signs on the subset showing both. The comparison holds the selection
  and observed image fixed. No photometry is required at shifted times.
  The phases are correlated and both signs can include real binaries.
* Read the seven required columns of the ESA DR4
  [single-transit velocity table](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html)
  from the public Parquet files. Select HEALPix regions from the source
  IDs, check the source ID range of each row group and require a stable
  ETag and exact byte count. Hash the byte ranges and selected rows.
  Check all transit IDs, validity decisions, valid velocities and times
  against individual DataLink downloads for the four Kepler candidates,
  KIC 12254688, EPIC 249234732 and any additional individual files
  already present. The `datalink_sha` column identifies this comparison
  sample. Require a true validity flag and
  invalid reason zero.
* With ≥5 valid Gaia velocities, fit a signed semi-amplitude and offset
  for the constrained astrometric orbit and repeat after omitting the
  largest standardized residual. A negative sign opposes this foreground
  interpretation. For these same targets with an SB1 or AstroSpectroSB1
  solution, compare a separate free RV fit with one allowing half a width
  around conjunction using ≥9 velocities. Prefer the SB1 seed when both
  exist. For repeats, use the first and last clear visits. Retry failed
  RV optimizations with up to 5,000 evaluations. For remaining failures
  restart with a dogbox step and a three-point numerical Jacobian in
  the final fit. Flag periods
  outside the free RV search interval, including aliases and other orbits.
  The expected velocity, companion mass and pulse scale assume a dark
  companion. EPIC 225330052 and 227420856 lack FLAME masses and radii.
  Retain their astrometric fits and predicted velocities and omit the
  derived masses and pulse scales. Also test the [two-orbit model](series.py) for stacked
  detections with at least two clear visits and a preferred astrometric
  period more than three times the pulse period, plus 8249933-P1.
  Allow the outer period
  to vary by 45%. Fit an additional circular, edge-on orbit at the
  photometric phase with free orientation and either free axis or
  a dark secondary of 0.2 or 0.4 solar masses. For the fixed masses
  use a primary 20% heavier than FLAME, reducing the expected motion.
  Given six or more valid velocities, fit a constant, a signed scale
  on the outer waveform from the single-orbit astrometric fit and a
  signed circular inner velocity at the pulse phase. Inflate its error
  for reduced χ² above one. These fits are kinematic checks.
* For each event with an interior AL fit with nominal Δχ² below 20 and for
  EPIC 211996306, shift Gaia epoch spectra with the predicted orbital
  velocity. Take the first qualifying fit in preferred then alternate
  seed order. Use the [Ca II triplet model](../joint/spectra.py).
  Marginalize over a common line strength and systemic velocity. Compare
  the predicted amplitude with zero and its negative. Use a uniform
  signed grid from −100 to +100 km/s in 0.5 km/s steps for descriptive
  quantiles. Omit one observing group at a time, splitting groups at
  2 d gaps. Check each line separately and repeat with at least two
  combined CCDs and zero deblended CCDs. For EPIC 249234732 also try
  128 evenly spaced phases. The spectra overlap the Gaia velocity data.
  The log contrasts are conditional template diagnostics.
* Where the only orbit seed is SB1, use the [epoch positions](../results/rescan/sb1_sky.csv)
  at both AL noise floors. First fix the RV elements for the trial
  crossing within half a width. Compare a five-parameter sky fit,
  a free projected ellipse with the period, eccentricity and time of
  periastron fixed, an edge-on photocenter orbit with the RV argument
  of periastron and a dark edge-on orbit. The last uses the RV axis
  times the bias-corrected fitted parallax. Optimize its direction from
  the best of 64 node angles. Here `delta` compares this model with
  the free-axis edge-on fit. Independently refit the period, shape
  and phase with Gaia positions and velocities together. Use the
  epoch solver with the SB1 seed and independent sky and signed RV
  amplitudes. Compare the free orientation to an edge-on crossing
  at the measured center, fixing the measured period for repeats.
  Report this second difference as `joint_delta`. A negative fitted
  velocity amplitude reverses the foreground interpretation.
  The [review table](../results/rescan/review.csv) flags a boundary
  in either joint fit and a period outside the free interval at the
  nominal noise floor. For the preferred astrometric and independent
  RV solutions, compute periastron in stellar radii from the locked
  period, eccentricity and masses. Flag RV windows at least one
  fitted period wide. They impose no phase selection.
* In a [post-selection check](../results/rescan/sb1_followup.csv)
  of the SB1-only singles take RV costs below 20, dark companion
  masses of 0.18–2.1 solar masses, heights of 0.1–3 times the
  point-lens estimate and widths of 0.18–3 times the central duration.
  Complete the Kepler PRF and pixel checks for these events. For other
  cycles use the same local contrast windows at 161 periods spanning
  ±3 catalog period errors around the locked RV period, at 11 times
  within half a width. Take the smaller of the two median contrasts
  for each trial with coverage and report its maximum across trials.
  Also report both medians at the nominal time and period.
* For Kepler take the windows with a centered image, a calibrated PRF
  check, nominal Δχ² below 20 in any AL or SB1 test or either KIC 9654385
  period. Include every imaged visit of each such repeat.
  [Profile the noise](rednoise.py) separately
  under a null, a pulse and alternative shapes at the measured time and
  width. Fit additive white noise and exponential covariance. Marginalize
  over a local quadratic. The half-window is three durations clipped to
  1–4 d. Use the same contact profile as the search. Compare to a smooth
  peak, triangle and fast rise. Positive `delta_null` and `delta_other`
  favor the pulse in twice log likelihood. For the extra comparison
  of each flank, allow gaps if each window retains at least three samples.
  For each visit compare all quarters on the same star, keeping each
  comparison within one quarter. Require off-time trials to match
  the event counts up to 80% coverage.
  None of these local scores corrects for selection.
* Check [seasonal effects](../results/rescan/seasons.csv) for every
  signed Kepler single including the inverted sample. Exclude two
  durations around the event. In each flux series rank rises and
  dips separately by the smaller contrast against the two flanks,
  with no slope correction. Keep up to 20 local maxima separated by
  at least a width. Count peaks on the event channel and compare with
  its share of usable comparison centers. These are correlated samples.
  A channel preference can result from aperture effects, photometric
  corrections or time variability. See the [Kepler validation tests](https://iopscience.iop.org/article/10.1088/1538-3873/aab694).
  For KIC 10547494 also compare the three strongest PDCSAP rises per
  quarter on the discovery channel, including the event. Fit the
  motion-corrected empirical aperture profile with 401 control times
  and repeat the score without the pixel of highest significance.
* When the single-event constraint adds less than 20 to χ², has a formal
  period error and avoids the fit boundary, inspect other cycles at 161
  normal quantiles of the fitted period at fixed pulse time. Require
  0.6–1.5 times the observed height, PDCSAP and SAP scores ≥3 and ≥2,
  and two-sided contrast above 30% for a similar return. Overlapping
  trials probe coverage and sensitivity. They are highly correlated.
  The [per-period table](../results/rescan/recurrence_periods.csv) keeps
  each trial fixed across all cycles. Trial 80 uses the fitted period.
  A measured visit counts as missing if its PDCSAP score is below two
  and 80% of the original height would exceed five local errors. The
  [per-cycle table](../results/rescan/recurrence.csv) sums the same
  measurements over periods.
* For both missions, revisit isolated rises with an interior preferred
  AL fit, Δχ² <20 and an inferred dark companion below 0.2 solar masses.
  Include KIC 2161250 and 5015667 for comparison. In the
  [mass test](../results/rescan/mass_bounds.csv) keep the observed time
  and edge-on geometry, use a primary 20% heavier than the FLAME value
  to reduce its reflex motion, and test dark masses of 0.2–1.4 and
  0.4–1.4 solar masses. Profile the five astrometric parameters at
  each step, tying the angular orbit to the bias-corrected parallax.
  Vary the node, period within the original interval, argument of
  periastron and eccentricity up to 0.97 with multiple starts. Compare
  each χ² to a fresh fit in the same range with both orbital coefficients
  free at the same time, using each of the two error floors. At each
  constrained optimum, compare the predicted RV curve to a constant
  after fitting one offset in each model if five velocities are available.
  Positive RV differences favor the constant. These local fits allow
  extreme eccentricity and even contact. Check periastron against the
  stellar radius. They test sensitivity to mass assumptions and provide
  no confidence limit on companion mass.
* For isolated Kepler rises, test whether a grazing pulse can produce
  the measured contrast in [three adjacent windows](physical.py).
  Use all interior nominal AL solutions with Δχ² <20, a cold white
  dwarf radius and adequate data in all three windows. Require the
  full interval to span ≤5 d and less than a period, and the foreground
  separation to exceed 1.3 stellar radii. Keep the fitted orbit, masses
  and event time fixed. Evaluate the [exposure model](../joint/model.py)
  at the actual times with no dilution. Vary the impact parameter from
  0 to 0.9 in steps of 0.01 and from 0.9 to 1.05 in steps of 0.0005.
  Use linear limb darkening 0.3, 0.6 and 0.85 with 0.85, 1.0 and 1.15
  times the FLAME radius. Subtract the average of the two flank means
  from the central mean. Record the maximum for the lens alone and
  with occultation. The nominal case uses 0.6 and the FLAME radius.
  The grid is a scale check. The small-lens approximation is less
  reliable near the limb and the fits have orbital uncertainties.
* To check whether a common physical pulse explains different visits,
  test the two KIC 9654385 periods against the leading KIC 12254688 and
  7190639 periods. Use the same foreground model and the constrained
  astrometric solution at the measured period. Integrate over exposures.
  Fit the [joint model's noise and baseline](../joint/orbit.cpp) under
  the null separately in the two flux series and at each visit. Use
  ±4 d and either all samples or the flanks beyond 0.85 central widths.
  Hold those noise parameters fixed and integrate out a local quadratic.
  Use the header target fraction for SAP and unity for PDCSAP.
  Test the three limb coefficients above, radius scales 0.9, 1 and 1.1,
  21 impact parameters from 0 to 1 and 81 common timing offsets within
  a quarter of the predicted central width. Use equal grid weights.
  [Passages](../results/rescan/passages.csv) gives natural log likelihood
  gains over zero signal. For each visit weight the templates by their
  likelihood in the other visits. The log of the resulting mean likelihood
  ratio is `predictive`. Also report the single best training template
  (`from_others`), its rank at other times, the best common template,
  the nominal central model and the best model for each visit separately.
  Keep the same template and noise at comparison times in the quarter,
  stepping by 0.1 width more than two widths away from the event and
  at least four days from the endpoints. Require 55% coverage in the
  central and two flanking windows. The ephemerides used all the data
  and the comparison times overlap. These are consistency checks.
* For seven high-interest windows, use the preceding Kepler full frame
  to estimate the largest inverted electronic crosstalk from a total
  eclipse of the reference donor flux. Vary alignment by ±2 pixels.
  Check the detector channel and WCS, and compare the byte ranges from
  MAST and the STScI S3 mirror. The legacy FITS checksum tests return
  zero. The matching mirror bytes support the calculation, without
  ruling out time-variable donors or other artifacts.
* For the [detector comparison](detector.py) divide the contrast in
  three adjacent windows by the robust scatter over that quarter.
  Use common spacecraft cadences and allow bits 128 and 8192. For the
  two Q9 events on adjacent channels inspect the nearest
  [wheel desaturation](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/archive_manual.pdf#page=19)
  and repeat the local quadratic fit within three widths, removing
  six cadences on either side. Match quality-zero SAP and PDCSAP by
  time. The separate 11284400 flag test uses paired timestamps with
  and without bit 128.
* On KIC 2161250, 9703584, 9881137 and 8085011 compare the early, middle and late
  difference images with stationary PRF injections using
  [the original drift test](../slb/drift.py). For K2 use a separate
  short-timescale diagnostic on each positive single and selected
  repeat visit, with comparisons 2.5 d earlier and later. For each
  good exposure within seven hours fit a local plane in position and
  time to 36 other exposures outside eight hours. Track the strongest
  standardized residual in each image after removing the pointing offset.
  Require at least seven points with score ≥8 within one pixel of a
  straight line, including at least three on each side beyond one hour.
  Flag tracks spanning ≥3 pixels and passing within two pixels of the
  target at the predicted center. This exploratory check was motivated
  by EPIC 246420312. Repeat at ±2.5 d. A failed track test cannot
  exclude slow motion.
* For the five K2 singles passing the image check, count central
  samples in the native and motion series. Measure the strongest
  Lomb–Scargle frequency at 0.05–8 cycles per day on PDCSAP in
  that campaign, excluding one width on either side of the event.
  Examine individual exposures within four hours for the two pulses
  shorter than 0.2 d and for events scoring ≥3 in SAP, PDCSAP, EVEREST
  and K2SFF BESTAPER with duration below 0.2 d or any score ≥25.
  Exclude 0.6 widths plus an hour on each side from the reference
  data. Fit a local plane to 36 neighbors with distance D in position
  and time scaled by 0.02 pixel and three days. Weight by 1/(0.2 + D²).
  Apply two rounds of downweighting by the largest absolute pixel
  residual in units of six robust dispersions, with a photon error
  floor. Use excesses above three dispersions for a flux-weighted
  centroid relative to the predicted position including pointing.
  Fit straight lines in east and north when three or more exposures
  inside the event have a peak above five dispersions. Report offsets
  in arcseconds and velocities in arcseconds per hour. Compare these
  fits separately with catalog positions and motions (`core_` columns).
  At the same exposures compare the root mean square separation
  from the target and from the nearest moving object propagated
  linearly from the center of the event.
  Bright-pixel selection and stamp truncation can bias this diagnostic.
* For the four Kepler drift checks, the five K2 image passes, the
  short and strong event sample above,
  the three EPIC 246420312 visits, both EPIC 249234732 visits and
  other K2 track detections, compute the exposure time by removing
  TIMECORR. Use the [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)
  geocentric spacecraft state and the [Small-Body Identification API](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html)
  with two passes in a ±0.2° by ±0.15° field. Check asteroids, plus
  comets for Kepler and for the remaining K2 track without a close
  asteroid match. Compare motion and displacement on the local WCS
  tangent plane. When historical searches time out, use the
  [SBDB filters](https://ssd-api.jpl.nasa.gov/doc/sbdb_filter.html)
  for numbered and unnumbered asteroids, subdividing the longitude of
  the ascending node if needed. Merge the disjoint sets, check for
  duplicates and retain the nearest object, counts and source digests.
  Treat catalog absence cautiously, especially for faint objects.

### Inverted Kepler comparison

[Match](inversion.py) the 95 targets to Gaia DR4 at the KIC epoch. Take
the closest source after proper motion correction when available. Require
a separation ≤1 arcsec and |Kp − G| <1 mag. Use the same RV selection
as in the census. Fit a circular, edge-on orbit at each inverted PC
period and epoch and at the extra positive blind folds. Profile the
two sky components of a sine about the pulse. Fit an independent
per-transit noise floor of 0–2 mas for each of the five-parameter
and orbital models. Report twice the gain in log likelihood and the
additional gain in χ² from a cosine at the orbital noise floor.
Correct the parallax using the tentative Gaia bias where available.
Use the largest principal component error of the two coefficients
as the axis uncertainty scale. Compare with a dark 0.2 solar mass
secondary around a primary 20% above the FLAME mass.

Compare the Ca II stack of KIC 9632829 and 10782875 with the circular
astrometric prediction at the inverted PC period. For KIC 9632829
also record the likelihood at 59 km/s from
[Sychev](https://doi.org/10.5281/zenodo.25673438). For the three
centered images outside the census, use the [KOI channel test](../koifp/detector.py),
the [circular period scan](../koifp/long.py) and the local correlated
noise fits. At the single Q10 rise on KIC 10547494, test 41 log-spaced
periods from 800 to 3,000 d with at least 0.08 mas added per transit.
Bound the χ² cost of the reference dark companion or a larger one
using the fitted axis deficit. Sum the maximum projected axis error
and the parallax error scaled by the reference orbital radius to bound
the error in that deficit for any node. This only tests the specified
circular orbits. To illustrate the limitation, [replay one eccentric
example](../results/rescan/invpc_example.csv) chosen after exploring
longer orbits on KIC 10547494. Use its fixed pulse center, a ±1 d
window, the same flux model described below and a cold WD. Profile
position, proper motion and corrected parallax with and without the
orbit. Compare radial velocities to a constant with 1 km/s added in
quadrature, with and without dropping velocities more than five
reported errors from the median. Fit a systemic offset in both cases.
This is a counterexample to a general exclusion, with no search
significance attached.

For KIC 9632829 [profile the companion mass](compact.py) at the fixed
inverted period and epoch. Assume a dark companion, zero eccentricity
and the FLAME primary mass and radius. Keep every ±0.62 d window with
at least three quality-zero samples within ±0.11 d and five beyond
0.18 d on each side. Use the existing [finite-exposure model](../joint/orbit.cpp)
with a quadratic baseline per visit and a linear limb coefficient of
0.6. Fit common white noise and exponential covariance under the null
and hold them fixed. Compare a point lens with a cold WD using the
radius prescription in the orbit screen. The large-source approximation
includes both lensing and occultation ([Agol 2003](https://arxiv.org/abs/astro-ph/0303457)).

Scan impact parameter 0–1 by 0.01 and mass 0.5–2.5 solar masses by
0.025, stopping at 1.4 for the WD. At each point add the log likelihood
ratios from Kepler, the Ca II grid interpolated at the implied velocity
and the Gaia field means. In the sky fit profile position, motion and
bias-corrected parallax with both inclination signs and 128 nodes at
uniform angles. Keep the orbital noise floor fixed for both models
here. The earlier free-axis test refits it under the null.
In [the profiles](../results/rescan/invpc_mass.csv), `flux_best` optimizes
the chord for Kepler alone. Other scores share the chord giving the
highest sum. The reported length uses the projected speed at conjunction.
Halve all three grid steps as a numerical check. Test SAP, rolling-band
flags, a ±1 d window, even and odd cycles, a 10% change in stellar
radius in either direction, a 10% lower stellar mass, limb coefficients
0.4 and 0.8, and 10% dilution separately. These are conditional fits
with no prior on companion type.

For the [odd and even pulse comparison](../results/rescan/invpc_parity.csv)
set cycle zero to BKJD 136.3371876 at the archived 20.76663205 d
period. Use the best joint cold WD shape on the fine grid. At half a
period and 0.52 d later use an exposure-integrated box of the same
duration to check [two proposed eclipse times](https://github.com/macrogrants/skydex/blob/a2890e8f9e26535dd69980490b1697148a6330c4/findings/followups/kic-9632829-self-lensing-binaries/joint-model-and-verdict.md#L83-L84).
Refit the null covariance for each time and reduction. Fit one signed
peak and an additive quadratic per visit by generalized least squares.
Take inverse variance means and the odd minus even difference. Estimate
errors by deleting one quarter at a time with fixed weights and multiplying
the population standard deviation by the square root of the number of
quarters minus one. The tests reuse the discovery data.

For off-census hosts passing the combined image screen, count sampled
and measurable visits at the original inverted PC ephemeris, including
where the selected period was a multiple. Repeat after allowing the
two rolling-band bits in every quarter. The fluxes in
[the coverage check](../results/rescan/invpc_coverage.csv) are simple
means of measured local contrasts in the two reductions.

At the KIC 9632829 catalog and blind ephemerides, also
[check](../results/rescan/invpc_visits.csv) Gaia G coverage and TESS
without adjusting either clock. Use the fixed catalog width 0.22094 d.
Test sectors returned by TESSCut at the KIC position. Project an
11 by 11 pixel PRF against a plane and the two image gradients as for
Sector 75 below. Use the FITS times and quality-zero exposures and
scale to the TIC magnitude. Fit the exposure-integrated central pulse
and a quadratic over ±0.62 d, repeating at ±0.9 and ±1.5 d. Require
70% core coverage and at least 0.2 d of data on each side. For each
visit take the larger of the propagated flux error and the robust
scatter of fits every 0.055 d beyond two widths from predicted times.
Combine visits by inverse variance. Inflate the standard error by
the square root of reduced χ² when it exceeds one. Different clocks
and windows reuse the same observations.

For KIC 3750091, 10782875 and 11719549 compare a positive pulse and
the leading equilibrium tide term, proportional to
`(1 − 3 sin² i sin²(f + ω)) / (r/a)³`. Fit 320 phase-bin medians in
Q0–8, with a constant and nonnegative scale in both models. Vary
the pulse center and duration, or the eccentricity, argument of
periastron, periastron phase and inclination. Compare RMS errors in
Q9–17 over all phases and within three catalog durations. The periods
were selected using the full mission. These are waveform checks.

## Single-pulse follow-up

Use the [joint model](../results/joint/README.md) for KIC 2161250.
Initialize near the local central AL solution at the recovered Q8 time.
Use the measured Kepler exposure times, an evolving finite white dwarf,
the net lensing and occultation profile, CCD astrometry with both
inclination branches, spectra and the likelihood of a rear eclipse.
The mass prior here covers 0.4–1.3 solar masses. Adopt PDCSAP with
quality zero over ±2.5 d, the shared FLAME priors and a target fraction
of 1 ± 0.03 truncated at unity. With no valid single-transit velocity,
the spectral likelihood supplies the velocity information once.

Run four 80-walker ensembles. Discard 12,000 steps and keep every
180th of 180,000 more per walker. For SAP, ±1.75 d and a relaxed quality
mask allowing bits 128 and 8192, use two shorter ensembles each.
Refine the eclipse integral with [conditional proposals](../joint/refine.py)
for e cos ω. Each original state receives 11 alternatives, including
a broad component and six knots found in the preliminary scan.
Normalize the proposal weights within each group. Report the grouped
Kish count and [block diagnostics](../joint/diagnostics.py) and check
16 draws with the [independent implementation](../joint/verify.py).
The distributed NPZ contains 8,192 posterior draws with column labels.
The `front_bkjd` summary uses 131,072 resampled draws. Compare the
16th–84th percentile interval and the ten sensitivity intervals
with the [SkyDex mid-pulse time](https://github.com/macrogrants/skydex/blob/a2890e8f9e26535dd69980490b1697148a6330c4/findings/code/kic-9632829-self-lensing-binaries/catalog.csv#L4)
after identifying the event and fitting it. The Q8 FITS time column
already uses TDB and a reference JD of 2454833. Subtract the reported
time from the fitted median and multiply the difference by 1440 for
the signed offset in minutes.

For a [Kepler-only timing check](../results/rescan/contact_times.csv)
use 294 quality-zero Q8 exposures in each of SAP and PDCSAP. Fix the
white and exponential noise terms from the [pulse comparison](rednoise.py).
Integrate out an additive quadratic and a positive amplitude with a
flat prior. Compare a box averaged over a long cadence to the rounded
profile in the noise test. Sum over 241 equally spaced durations from
0.7 to 1.3 times the measured width and scan ±0.25 d about the
recovered center at 0.001 d intervals. Neither fit uses a Gaia
constraint. The intervals condition on the template and noise model.
Halving both grid steps (481 widths and 1,001 centers) changed the
four medians by less than 0.2 s and the interval endpoints by less
than 3.4 s.

For the eclipse sensitivity tests change the noise intervals, quality
mask or flux series. Also remove the two days on both sides of every
gap longer than 0.35 d and at quarter edges. Withhold quantiles for a
run with fewer than 100 effective groups or a single group carrying
at least 5% of the weight. These diagnostics were chosen after seeing
the unstable SAP run. Refit three selected dips locally with the PDCSAP
quarter noise held fixed, and measure the corresponding difference images.
Check the primary against [registered injections](../joint/masks.py)
and fluxes on other targets at the same detector cadence.

Hold out Gaia G and TESS from this fit. Use the TESSCut sector list,
detector boundaries and actual retained exposures for each draw.
Separately measure TESS at three fixed repeat ephemerides, including
the known KIC 12254688. Compare the mean in the central window with
the average of the two flanks of equal width. Require 70% coverage
in each and estimate scatter from the same sector more than two
widths away. No timing error propagation enters the fixed-time test.

For KIC 9654385 and 8677016, test the two specific extrapolations
in [Sector 75](../results/rescan/sector75.csv). Use five periods of
9654385-P2 and fifteen of the pulse-constrained SB1 solution for
R8677016-3-n+7, anchored at the Kepler events. Measure
[QLP](https://archive.stsci.edu/hlsp/qlp) v02 detrended apertures and
SAP, TARS where available and a TESSCut PRF flux after projecting out
a background plane and spatial gradients of the median frame. Fit
local quadratic baselines over ±2.5 widths. Estimate scatter using
trials 0.05 d apart at least two widths from the prediction.

## Recovery experiment

Use the original [panel](../results/injection_stars.csv) and the exact
epochs, sections, eligibility flags and periods in the survey injection
cache. Each mission has 120 stars sampled from the unique, listed new
sample. The two periods are 387.263 and 845.821 d for Kepler and 32.267
and 394.177 d for K2. Inject by multiplying both retained flux series by
the same model, averaged over 11 subexposures. Use 0.12, 0.2, 0.32, 0.5,
0.8 and 1.2 d widths at 250, 500, 1,000, 2,000 and 4,000 ppm. Recompute
the K2 correction and peak competition across the star. Replay the
original detector and require identical detection and support bits on
every window.

A first-pass hit has its center within half the detected width of the
injection. The stricter comparison uses half the smaller width and
requires a width ratio of 0.5–2. Exclude windows with a matching positive
peak in either unmodified series under the first rule. Take the union of
the original and morphology hits for each injection. Estimate the
increment over the original on the same trials. Resample targets 5,000
times within each mission and period, retaining all widths and cycles
together. Use the 2.5th and 97.5th percentiles. These tests measure the
initial selection on the sampled light curves. The isolated count
additionally requires the refitted center to agree within half its
fitted duration. Image and orbit selection are outside this experiment.

For the initial matching rule also compare two later photometric cuts.
The [old support flag](../slb/pulse.py) requires SAP score ≥2, at least
70% of samples of the right sign, at least half the height after removing
one sample and positive contrast. Compare this flag on the strongest
matching old peak with its union with the isolated cut. Report the
target bootstrap interval on that increment. Also count the isolated
recoveries with no old trigger of any kind in `added_to_raw`.

For a separate comparison at equal candidate counts, exclude the
injection panel and take the remaining unique new targets with files.
Within each mission, find the morphology score retaining as many raw
positive triggers as the original search. Repeat the calibration on
negative triggers. Count native and motion proposals separately before
deduplication. Apply each fixed cut to the positive injections and
compare morphology alone with the original search. This measures the
effect of the larger pool of triggers. Real variables, transits and
shared exposures prevent either count from measuring the false alarm rate.

## Reproduction

Use the [original environment and execution order](../results/reproduce.md)
including the pilot, orbit draws and injection cache. The sibling
[GaiaTessSLB v1.1.2](https://github.com/HajimeKawahara/GaiaTessSLB/tree/v1.1.2)
provides the compiled search kernel and orbit solvers. Keep the earlier
[KOI isolated list](../results/koifp/isolated.csv) for the overlap check,
the [KOI archive inputs](../koifp/README.md) and the original
[K2 ephemeris query](../slb/ephemeris.py). Use the
[joint environment](../results/joint/reproduce.md) with the same WD
tables, passbands, dilution table and GaiaTessSLB PRF cache.
For the fixed TESS tests place the six QLP and TARS products named in
[repeat_tess.csv](../results/rescan/repeat_tess.csv) and
`hlsp_tars_tess_ffi_s0075-0000000158213488_tess_v01_lc.fits` under
the sibling's `data/raw/lightcurves` directory.
Run from the repository root. Start with a fresh `cache/rescan` when
changing selection or data. Per-star checkpoints otherwise resume prior
work. Parallelism can be reduced.

```bash
source .venv/bin/activate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
mkdir -p cache/koifp cache/joint
g++ -std=c++17 -O3 -march=native -fPIC -shared koifp/ffa.cpp -o cache/koifp/ffa.so
for f in orbit weights
do
    g++ -shared -std=c++17 -O3 -fPIC -fopenmp $(python -m pybind11 --includes) \
        "joint/$f.cpp" -o "cache/joint/_$f.so"
done
test -f cache/joint/bands.npz || python -m joint.measurements
python -m rescan.search --workers 15
python -m rescan.links
python -m rescan.images
python -m rescan.inject
python -m rescan.physical
python -m rescan.archive
python -m rescan.supplement k2fp
python -m rescan.c0
python -m rescan.supplement invpc
python -m rescan.c9
python -m rescan.rolling scan fp pixels peers
python -m rescan.extension --orbit
python -m rescan.inversion counterparts
python -m rescan.rvdata --invpc
python -m rescan.inversion gaia spectra centered single tides
python -m rescan.compact
python -m rescan.margin scan pixels returns noise orbit
for flag in '' '--inverted'
do
    python -m rescan.folds --workers 17 $flag
    python -m rescan.repeats --pairs $flag
    python -m rescan.repeats $flag
done
python -m rescan.series
python -m rescan.stack
python -m rescan.inversion coverage
python -m rescan.stack --orbit
python -m rescan.follow
python -m rescan.localize
python -m rescan.rvdata
python -m rescan.epoch
python -m rescan.epoch --phases
python -m rescan.series --additional
python -m rescan.sb1
python -m rescan.background
python -m rescan.physical --profiles
python -m rescan.aliases
python -m rescan.review
python -m rescan.rednoise
python -m rescan.rvs
python -m rescan.crosstalk
python -m rescan.track
python -m rescan.movers
for i in 0 1 2 3
do
    python -m rescan.lens base "$i"
done
for stage in other narrow flags eclipse combine refine report verify
do
    python -m rescan.lens "$stage"
done
python -m rescan.detector
python -m rescan.detector --pixels
python -m rescan.lens rear
python -m rescan.visits
python -m rescan.figures
python -m rescan.replay
python -m rescan.checks
```

The follow-up uses public MAST pixel files, calibration products, EVEREST,
K2SFF and Gaia DR4 epoch data. We also used the MAST download API to
prefetch HLSP files under the same paths in `data/hlsp` and to retry
server errors. A missing product (HTTP 404) gives `not_listed`. Use existing
Gaia neighbor cones where present. For missing fields, read the relevant
DR4 bulk columns within 0.008° of each source. Use 0.016° for KIC
9018004, which has no comparison source in the smaller cone. Fetch
missing Kepler PRF files once per channel via the MAST download API.
File order and updated catalogs can affect digests. The
[case notes](../results/rescan/cases.csv) are judgments keyed to this
run. Raw downloads, extracted fluxes, input orbit samples and checkpoints
stay outside the MCEG records. The joint posterior is a derived result.

The [replay](replay.py) checks every census and pilot star. It reads the
source packages again and compares the retained arrays, peak records
and both signed folding runs with the original checkpoints. Use Linux
with multiprocessing support.

For a table-only consistency check, run `python3 -m rescan.checks` with
a standard Python installation. With MCEG 0.3.1, verify the study offline.

```bash
mceg state mceg/studies/rescan.yaml --root . --verify mceg/rescan-release.json
mceg audit mceg/rescan-release.json --root . --map /files
```
