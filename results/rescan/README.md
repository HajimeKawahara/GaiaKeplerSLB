# Updated Kepler and K2 self-lensing search

**KIC 2161250 joins the three Kepler targets from v0.0.1.** Its Q8 pulse
ranks first on the star when the search uses both contact steps. The
Gaia epoch data permit a foreground crossing at the observed time.
All four systems remain candidates. **No K2 source reached comparable
priority.** A separate search outside the orbit catalogs recovers the
20.77 d signal on **KIC 9632829**. Both additions were reported
independently by [Michael Sychev](https://doi.org/10.5281/zenodo.25673438).
The recovery of KIC 2161250 was the motivation for this update.

[Object decisions](cases.csv) · [Review table](review.csv) ·
[Protocol and rerun](../../rescan/README.md) · [MCEG study](../../mceg/studies/rescan.yaml) ·
[Original survey](../README.md) · [KOI false-positive search](../koifp/README.md)

## Kepler follow-up

| KIC | Kepler data | Period in the joint fit (d) | Main evidence and limits |
| --- | --- | ---: | --- |
| [5015667](../joint/5015667.png) | Q8 | 1030.8 | Sharpest agreement with Gaia. Imposing the event adds 0.04 to χ². The calibrated image permits a target origin. |
| [2161250](lens.png) | Q8 | 1239.2 | The new single-pulse recovery. The corresponding cost is 0.77. Radial velocity monitoring can test the prediction. |
| [7190639](../joint/7190639.png) | Q2, Q8, Q15 | 611.5856 | The new search pairs peaks without a KOI period. Q15 is partial. Two individual images and the three-visit stack pass. |
| [4751561](../joint/4751561.png) | Q9 | 1172.3 | Lower priority. The calibrated scene allows a target origin. The simple image fails. Crowding affects the pulse height and the astrometric inclination is less favorable. |

Periods are conditional posterior medians from [the original joint fits](../joint/README.md)
and [the new one](lens_posterior.csv). They differ from the raw search
periods. The astrometric costs compare a locally refitted edge-on
crossing to a free orbit using field-of-view means. These fits share Gaia
data with the selection. There is no secure secondary eclipse.

The [paired search](periodic.csv) recovers KIC 7190639 at 611.573 d
even though the best compatible sampled orbit misses by 2.73 pulse
widths. The Q8 event also passes the single search. Its contrast
score of 5.05 increases to 12.62 when including the contact steps.
The stacked aperture excess is 822 ± 99 ppm at a displacement
of 0.107 arcsec, inside the 0.227 arcsec injection radius. The
[98.102 d KOI-6157.01 signal](../koi6157/README.md) is a separate dip
on the same star. See the [NASA validation report](https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/007/007190/007190639/dv/kplr007190639-20130815195353_dvr.pdf).
The best narrow observing window among these systems remains
[9 December 2027 for KIC 7190639](../joint/windows.csv).

![Pulse, image and alternative explanations in the Kepler and K2 searches](signals.png)

## What changed

1. Keep the original search. Run a second search that scores sharp rises
   **and** falls as well as local contrast, independently in both flux
   directions. Check raw and corrected aperture photometry. In K2 also
   use motion-corrected SAP.
2. Search all phases at Gaia periods, pair plausible peaks using the
   catalog uncertainties, and run a blind period scan. Add catalog
   periods from the KOI and K2 tables and ordinary and inverted Kepler
   threshold crossing events (TCEs). A false-positive label applies to
   the catalog signal. The same host may show another signal.
3. Fit the Gaia epoch data at measured pulse times, including single
   events with **zero** sampled crossings. Check individual and combined
   difference images, neighboring light curves, other periods and
   repeat coverage. Compare positive clocks to shifted ephemerides and
   to negative events.

### Coverage and yield

| Main search | Kepler | K2 |
| --- | ---: | ---: |
| Matched targets including ambiguous counterparts | 15,596 | 24,451 |
| Searched originally | 15,596 | 24,280 |
| Standard morphology windows | 15,596 | 24,303 |
| Either standard route | 15,596 | 24,305 |
| Long-cadence files checked | 227,757 | 28,803 |
| Retained cadences | 747,234,847 | 76,567,330 |
| Isolated rises / stars | 976 / 819 | 533 / 517 |
| Rises without a matching original trigger | 745 | 193 |
| Measurable images / image passes | 961 / 92 | 448 / 5 |
| Image passes without a matching original trigger | 40 | 2 |
| Isolated dips | 1,713 | 983 |
| Positive repeat profiles / stars | 1,093 / 726 | 271 / 218 |
| Negative repeat profiles | 1,959 | 742 |

[Coverage by target](coverage.csv) · [Signed events](events.csv) ·
[Images](pixels.csv) · [Physical scale](physical.csv) ·
[Period trials](folds.csv) · [Positive profiles](periodic.csv) ·
[Negative profiles](inverted_periodic.csv) · [Visit tests](cycles.csv)

The 256,560 standard light curves are the same products checked in the
original survey. All 182 prior isolated events on shared targets were
recovered. The pilot adds six stars outside the census, including three
positive events. The [independent replay](replay.csv) compares the
retained arrays, peaks, Gaia period tests and blind folds of both signs
against the saved checkpoints for all 40,053 stars. K2 contributes
316 rises found only in the native pair, 190 only in the motion
reduction and 27 in both. A peak can enter several repeat profiles.

**All 24,451 K2 targets now have a search window**, with different
sensitivity for the supplemental data. The [148 targets without
standard morphology windows](k2_extension.csv) include two with an
original detection window. Allowing two rolling-band bits covers 120,
Campaign 9 pixel extractions cover 27 more and combining K2SFF with SAP
covers EPIC 205288564. We keep these tests separate from the main
sample. [Expanded masks](rolling_files.csv) ·
[Campaign 9](c9_search.csv) · [Alternate reductions](alternate_search.csv)

### What the recovery rates measure

![Paired injection recovery and the effect of the number of triggers](recovery.png)

For each of 15,300 injected windows we replayed the original detector
and the new search on the same star and time. The original trigger and
support bits agree with the earlier experiment. Here are the results
for 1,000 ppm after excluding windows with a pre-existing positive
trigger in either unmodified series. Intervals are 95% target bootstrap
intervals. All increments are percentage points.

| Mission | Original first pass | Either first pass | Increment | Original support → support or isolated | Increment after these cuts |
| --- | ---: | ---: | ---: | ---: | ---: |
| Kepler | 913/1367 (66.8%) | 1117/1367 (81.7%) | +14.9 [10.8, 19.7] | 903 → 913 | +0.73 [0.23, 1.38] |
| K2 | 270/757 (35.7%) | 458/757 (60.5%) | +24.8 [19.2, 30.6] | 90 → 134 | +5.81 [3.52, 8.54] |

The gain comes with many more proposals. At a matched number of
positive triggers on separate targets, morphology alone recovers
55.5% in Kepler and 9.9% in K2. The tighter time and width criterion
gives first-pass increments of 11.0 and 16.1 points. The isolated cut
alone retains 533 and 99 injections at this height. Only seven and
eight of those lacked any initial trigger in the old search.
**These experiments stop before image and orbit selection.** They
cannot give an end-to-end completeness or a survey false-alarm rate.
[Injections](injections.csv) · [Paired windows](trials.csv) ·
[Bootstrap estimates](gain.csv) · [Trigger count comparison](thresholds.csv)

The first pass recovers **15 of 21** eligible known pulse windows,
including all ten original hits and all five control systems. The
isolated cut keeps six and loses every eligible KOI-3278 visit.
The paired search recovers KOI-3278 at 88.18 d with 13 clear visits.
The simple image cut loses the known KIC 6233093 pulse. Four of seven
comparison windows have an initial peak and none survives the isolated
cut. All 176 central cadences on KIC 8622134 have rolling-band flags.
KIC 1429653 still has an uncertain origin. The new fit favors a
smooth peak there. [Positive controls](controls.csv) ·
[Comparison windows](comparisons.csv) · [Pilot details](../pilot/README.md)

## Timing, position and repeatability

The [single-event timing test](timing.csv) checks both scale and time
within half a duration. The [repeat test](periodic.csv) requires one
draw to fit the first and last clear visits with the right cycle count.
Counts below are distinct census stars after excluding the pilot. The
comparison is the median and full range of 15 phase shifts.

| Test | Unshifted rises | Shifted rises | Unshifted dips |
| --- | ---: | ---: | ---: |
| Kepler single | 21 | 18 [15, 23] | 17 |
| K2 single | 2 | 3 [1, 9] | 6 |
| Kepler repeat | 1 | 1 [0, 3] | 0 |
| K2 repeat | 1 | 0 [0, 1] | 0 |

Neither a coincidence nor the absence of a matching draw settles a case.
The K2 repeat also matches six of the shifted phases. Only the known
KIC 12254688 has multiple isolated events supported by one draw in
the strict single search. Allowing one missed profile cut or multiple
visits before the isolated cut adds 134 windows for further checks.
None of the four signed comparisons in this [threshold audit](margin_shifts.csv)
shows a compelling excess. [Single shifts](shifts.csv) ·
[Repeat shifts](repeat_shifts.csv) · [Near misses](margin.csv) ·
[Images](margin_pixels.csv) · [Other cycles](margin_returns.csv)

The [individual repeat images](repeat_images.csv) cover up to six clear
visits per profile. Of 2,235 Kepler and 229 K2 visits, 171 and one pass.
The [combined images](stack.csv) include weak and missing visits and
the off-census samples. Of [9,133 covered visits](stack_visits.csv),
8,853 are measurable. A joint brightness, offset and removal test keeps
131 profiles on 92 stars. This includes 25 additional census profiles
on 23 stars. All preferred single-orbit astrometric fits for these
extra profiles cost at least 60 in χ² and all available spectroscopic
fits cost over 46. Most periods fall outside the local catalog fit
interval. These are model comparisons with different period ranges.
[Extra astrometric fits](stack_epoch.csv) · [RV checks](stack_sb1.csv) ·
[Shorter periods](stack_aliases.csv) · [Extra companion tests](additional.csv)

### Image and orbit checks

We fitted the [calibrated pixel response function](prf.csv) and
Gaia neighbors for 516 Kepler rises on 451 stars. Of these, 432
have positive amplitude and an offset inside the 95% injection
radius. Of those, 358 also prefer the target over the best fixed
neighbor. A weak signal can give a very large injection radius.
The table gives the fitted fraction of aperture light from the
target, the aperture contrast at its position and the cost of
imposing that single event on the [Gaia orbit](epoch.csv).

| KIC | Target fraction | Aperture contrast (ppm) | Offset / 95% radius (pixels) | Δχ² | Δχ² with 0.08 mas added |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5015667 | 0.966 | 5,152 | 0.055 / 0.065 | 0.04 | 0.04 |
| 2161250 | 0.956 | 1,797 | 0.090 / 0.192 | 0.77 | 0.48 |
| 7190639 Q8 | 0.908 | 807 | 0.028 / 0.070 | 1.44 | 0.29 |
| 4751561 | 0.731 | 4,477 | 0.052 / 0.068 | 10.19 | 6.17 |

For KIC 7190639, fixing the paired period as well costs 9.60.
These image contrasts use a fixed pulse shape. They differ from
the joint fit peaks.

We also [removed the most significant positive pixel](concentration.csv)
on each of the 516 difference images. The remaining PRF scores for the
four events above are 19.7, 7.6, 7.7 and 18.4 in table order. All
four prefer a target PRF to a brightening confined to a single pixel.
Among the 432 images inside the injection radius, 87 favor a single
pixel by more than the 95th percentile in off-time injections.
On 17 of the 92 simple image passes we see the same warning. A
different source elsewhere in the stamp can drive the result. We
use this as a diagnostic and keep the original image counts.

The [grazing-pulse test](chords.csv) compares the measured local
contrast with a grid of white dwarf models at the actual exposure
times. It holds the astrometric orbit and masses fixed. Of 47 Kepler
events tested, 12 can reach the PDCSAP contrast for at least one seed.
The gap is only 4 ppm for KIC 2161250 (1,787 versus 1,791 ppm).
For KIC 4751561 the maximum is 6,801 ppm before dilution. PDCSAP
gives 7,920 ppm and SAP 3,902 ppm. The latter gives about 5,340 ppm
after correcting for the fitted target fraction. The [original joint
fit](../joint/README.md) used SAP. The grid is a
diagnostic. The joint fits propagate errors in the orbit, stellar
parameters and flux scale.

The epoch review covers **1,509 isolated rises** and **923 repeat
profiles**. Of these, 127 singles and 30 repeats have only a
spectroscopic orbit. With an astrometric solution, we used every
available seed, giving 2,275 preferred and 1,910 additional tests.
Of the 893 preferred astrometric tests of repeat periods, 166
impose a period outside the local interval used for the free fit.
Among 1,382 preferred single-event fits, 606 reach a bound. We flag
them and count only interior fits in the comparison below.
[Fixed periods](locked.csv) · [Other seeds](other_seeds.csv)

### How informative is the pulse time?

![Gaia fits at measured and displaced phases](phases.png)

We repeated the continuous fit at 16 phases, including the observed
time. All [25,728 fits](epoch_shifts.csv) converged for 1,382 rises
and 226 dips on the same stars. The table counts distinct stars with
an interior solution at Δχ² ≤4, excluding the pilot. The last column
gives the median and range across the 15 displaced phases.

| Sample | Stars tested | Measured time | Shifted times |
| --- | ---: | ---: | ---: |
| Kepler rises | 749 | 27 | 22 [18, 29] |
| Kepler rises passing the simple image test | 70 | 7 | 4 [3, 6] |
| Kepler rises on stars with both signs | 154 | 3 | 4 [2, 5] |
| Kepler dips on those stars | 154 | 3 | 3 [2, 7] |
| K2 rises | 469 | 8 | 6 [4, 9] |
| K2 rises passing the simple image test | 5 | 0 | 0 [0, 1] |
| K2 rises on stars with both signs | 16 | 1 | 0 [0, 1] |
| K2 dips on those stars | 16 | 1 | 0 [0, 1] |

The seven Kepler image passes are one above the largest shifted
count at this limit. At Δχ² ≤1 and ≤20 both counts lie inside
the respective ranges. The [phase comparisons](epoch_shift_counts.csv)
share observations and involve several thresholds. They do not
establish a population excess or a false alarm probability.

KIC 5015667 fits best at the actual time. KIC 2161250 ranks third,
with costs of 0.31 and 0.33 at offsets of +7/16 and +1/16 of the
catalog period. Timing alone leaves alternative phases. The seven
Kepler image passes also include KIC 7190639, 11519182, 11807397,
9703584 and 8085011. The [case notes](cases.csv) describe the
photometric, mass and velocity checks.

### Velocity and pulse shape

The [Gaia velocity sample](rv_sources.csv) has 65,765 transits on
1,826 stars, of which 53,794 transits have valid velocities.
For 272 stars we compared the bulk extraction with individual
downloads. Transit identifiers and validity decisions agree for
all 10,634 transits. All 8,480 valid velocities, errors and times
also agree at the tested precision. The [spectroscopic orbit
fits](sb1.csv) converged for 945 signals. In 48 tests the imposed
period lies outside the range for the free fit. Their costs compare
different period ranges. [Data provenance](rv_ranges.csv)

For all 157 signals on the 134 stars with only a spectroscopic
orbit we also [fitted positions and velocities together](sb1_sky.csv).
The 9,910 field transits include 87,058 CCD measurements. All 314
comparisons converged across the two noise floors. At the nominal
floor, 87 signals have both optima away from the bounds and the
locked period within the search interval. Eight of these have a
positive joint RV amplitude and cost less than 20 in χ² in both the
joint and the RV-only fits. All eight exceed three times the uniform
point-lens prediction from the RV fit. The closest, **EPIC 206288770**,
has 517 ppm against 167 ppm, or 47 ppm for a cold WD. The corrected
[image](pixels.csv) shows a large decrease in aperture flux
(−13,632 ppm) and a negative target profile score (−8.1).

The [review table](review.csv) also flags unphysical or uninformative
solutions across the survey. The nominal periastron lies inside the
primary in 33 of 945 RV fits and 15 of 2,275 preferred astrometric
fits. It exceeds 139 primary radii in the astrometric fits of all
four Kepler candidates. For KIC 5439987 and 12170216 the pulse window
spans a full fitted RV cycle, so a small RV cost says little about
the timing.

Separately, six isolated rises pass a [broad check of the RV cost, mass,
height and duration](sb1_followup.csv). None survives closer inspection.

* **KIC 11348838** has a promising Q10 rise. The calibrated profile
  scores 8.4, or 7.6 after removing the strongest pixel. Its velocity
  cost is only 0.53. With 0.08 mas added in quadrature, the joint
  fit to 91 position and 41 velocity transits favors an inclination
  of 162.5°. A crossing at the measured time adds 1,894 to χ².
* **KIC 6946985** has a 101 ppm rise with a velocity cost of 0.69.
  The strongest pixel scores 50.5 and the rest of the image just 0.25
  in the calibrated profile. At 16.22 d, the 72 other measured
  windows have median contrasts of 2.0 and 0.5 ppm. Across 1,771
  nearby period and phase trials the smaller median never reaches
  3 ppm.
* KIC 5182963, 5858888, 9419385 and EPIC 212006261 have additional
  joint costs above 20 even with the extra noise. Some free solutions
  fit poorly. These tests concern the particular orbital interpretation.

The [Ca II template fits](spectra.csv) cover 198 signals on 144 stars
at two spectrum quality cuts. For KIC 7190639 the repeat
period gives a signed amplitude of 8.1 [5.6, 10.6] km/s against a
prediction of 8.8. With the stricter spectrum selection it gives
7.7 [5.1, 10.4] km/s. For KIC 4751561 and 5015667 the intervals
are broad and include zero in both tests. The spectral grid uses
the selected astrometric solution and a uniform signed amplitude
prior. It shares observations with the archive velocities. The
[grid curves](velocity_grid.csv) show selected cases.

The [correlated noise tests](rednoise.csv) cover 1,113 Kepler visits
in two flux series. They favor the pulse over
the best of three alternatives in both flux series for Q8 on KIC
5015667, 2161250 and 7190639. The smaller improvements in twice
log likelihood are 41.1, 22.6 and 20.2 respectively. For KIC
4751561 the smooth peak leads by 1.8 in PDCSAP and the pulse by
1.8 in SAP. These comparisons hold the measured time and width
fixed after selection.

The [seasonal check](seasons.csv) covers 2,702 signed Kepler events
including the inverted comparison sample. Among the 20 strongest
off-time rises and 20 strongest dips of the same width, the PDCSAP
counts on the event channel are 7 and 6 for KIC 2161250, 11 and 9
for KIC 5015667, and 4 and 4 for KIC 7190639 in Q8. KIC 4751561
has 16 and 17, despite that channel representing 35% of the tested
centers. The counts drop to 10 and 9 in SAP. Its Q9 SAP rise still
exceeds every other positive contrast by more than a factor of two.
The statistic uses the weaker flank before removing slopes. For
KIC 2161250 the raw Q8 contrasts are −252 and +3,879 ppm. Their
mean is positive, and both contacts pass after detrending.

### Separating a pulse from a catalog dip

On 67 stars the [transit mask test](transit_masks.csv) compares local
quadratic baselines before and after removing catalog transits. It
covers 3,222 visits from 36 singles and 91 repeat profiles, including
one extra K2 FP host. Four other off-census K2 FP hosts have no
published duration. The table below gives the median across visits
measurable both ways. Each row uses one specific period or alias.

| Profile | Visits | PDCSAP before → after (ppm) | SAP before → after (ppm) |
| --- | ---: | ---: | ---: |
| KOI-3278 (3342467-P1) | 15 | 859 → 859 | 899 → 899 |
| KIC 7190639-P1 | 2 | 765 → 765 | 746 → 746 |
| KIC 5542983-P1 | 206 | 14 → 5 | 15 → 7 |
| KIC 10987439-P1 | 72 | 1,718 → 65 | 1,713 → 56 |
| EPIC 211432167-P1 | 10 | 1,128 → −78 | 794 → 57 |
| EPIC 212705192-P4 | 56 | 235 → 17 | 147 → 27 |

KOI-6157.01 removes no points in any of the three KIC 7190639
windows. The incomplete Q15 visit lacks support for this baseline.
On EPIC 211432167, the 17.44 d period is nearly three times the
5.818 d catalog FP period. The deep dip affects the local reference
flux. The mask can also remove central samples, so a decline in
contrast alone does not settle the origin.

We also searched every phase of the [148 profiles](eclipses.csv)
with at least three clear visits on 102 stars. For
[KOI-3278](https://arxiv.org/abs/1404.4379), the median PDCSAP contrast
on the paired period is +804 ppm at the pulse and +63 ppm half a
cycle later. The deepest phase, **0.5092**, gives **−959 ppm** over
13 visits. Even and odd cycles give −969 and −898 ppm. Checking only
phase 0.5 would miss the eclipse.

Eight stars have [catalog eclipsing binary periods](https://keplerebs.villanova.edu/).
On KIC 5768927 the minimum gives a dip against both flanks in both
flux series on all 186 measured visits. On KIC 8559863 the search
period is 1.5 times the catalog period. At the deepest phase, the
two cycle parities give opposite signs. The comparison uses a fixed
width and many overlapping trials. It provides no eclipse depth limit.

### Kepler cases that need care

Of 80 single events with additional times in the [common-period
test](recurrence_periods.csv), seven allow two or more similar
returns without a missing pulse at one or more trial periods.
Three are visits of KIC 12254688. The other four fail the image
test. KIC 3964039, 5395670 and 10071119 have at least 44 stronger
rises elsewhere and inferred dark masses below 0.15 solar masses.
For KIC 7765374 the nominal prediction is 27 ppm against 727 ppm
measured and the velocity prediction loses 14.5 in log likelihood
to a constant. The [mass tests](mass_bounds.csv) cover all 39
interior low-mass cases across both missions, plus two comparisons.

* **KIC 9778429** has a 378 ppm Q10 pulse. Its astrometric cost is
  0.41 and the 8.0 km/s prediction agrees with the fitted 8.4 ± 1.2
  km/s. Three [other cycles](recurrence.csv) contain similar rises
  somewhere in the local period range. Keeping [one period across
  cycles](recurrence_periods.csv) gives a different picture. Each
  of 161 trials near 101 d has at least four missing pulses. The
  nominal orbit gives a point-lens scale of only 119 ppm for a
  uniform star. For the known KIC 12254688, starting from any of
  the three pulses, a common period recovers both other visits.
* **KIC 9881137** has a flat 326 ppm rise in Q4. The PRF offset
  of 0.344 pixel is just inside the 0.372 pixel injection radius.
  Removing one pixel cuts the score from 6.2 to 2.8. Only 5 of 337
  injected target images favor a single pixel as strongly. A central
  passage costs only 2.79 in astrometric χ² but implies a dark
  companion of 0.065 solar masses. In a separate [mass test](mass_bounds.csv),
  requiring at least 0.4 solar masses adds 105 in χ² at that time,
  or 15 with the extra 0.08 mas. The predicted velocity curve at
  the nominal optimum costs 74 more than a constant. Both KIC 5015667
  and 2161250 pass that mass test with a cost below 0.001.
* **KIC 8085011** has five rises in Q7, Q11 and Q15 on channel 61.
  For the Q15 event at BKJD 1384.52, a mass floor of 0.2 solar
  masses adds only 1.35 in χ², but requires eccentricity 0.95 and
  predicts just 17 ppm before occultation compared with 306 ppm
  measured. Its RV curve costs 43 more than a constant. Neither this
  event nor KIC 9881137 shows significant [image drift](drift.csv).
  The [JPL field checks](movers.csv) returned no known asteroid
  or comet for either event.
* **KIC 5545740** brightens 3.93 h before KIC 4751561 on the same
  module. Both [Q9 windows](q9.csv) approach cadence 37734, which
  has [desaturation and pointing flags](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/archive_manual.pdf#page=19).
  Removing another six cadences on either side changes the SAP
  contrasts from 406 to 406 ppm and from 4,018 to 4,183 ppm.
  The readout locations differ by 44.6 pixels. Even at identical
  locations [direct crosstalk](crosstalk.csv) from the stronger
  event would account for only 0.09% of the weaker one. No peer
  among 254 and 218 passed four on the [quarter-scale test](detector.csv).
  The 5545740 PRF offset of 0.216 pixel just exceeds its 0.214 pixel
  injection radius. Its Ca II estimate is +1.2 [−2.8, +5.2] km/s
  against a prediction of +7.6 km/s. Its origin remains open.
  In contrast, **KIC 6021575** starts directly after a gap and
  14 of 49 peers brighten in SAP.
* **KIC 7207127** and **KIC 11128172** have plausible velocities but
  both features last only 3.6 h. A grazing passage can shorten a
  pulse. At the observed cadences the largest [white dwarf contrasts](chords.csv)
  tested are 179 and 131 ppm, compared with 620 and 644 ppm measured.
  **KIC 7460399** could reach its 1,537 ppm contrast on this grid.
  The astrometric fit favors an inclination of 113° and a central
  crossing costs 17.1 in χ². Just one of 140 measured times around the
  preceding conjunction gives a similar pulse. The spectra add little
  information.
* **KIC 9654385** supplies both Kepler repeat matches on the same star.
  Periods of 971.01 and 985.98 d use the same Q17 event. The two choices
  in Q6 differ by 15.1 d, close to three cycles of the star's 5.01 d
  variation. Neither has a passing individual image. The combined
  aperture scores are 2.64 and 2.94 and fall below 1.6 after removing
  the strongest visit. The first [figure](signals.png) shows both Q6
  times. The 985.98 d solution makes a better prediction for Q6
  from Q17, but the result depends on the noise estimate. Fitting the
  noise to all local PDCSAP data gives a predictive log likelihood
  gain of 1.1. Fitting only the flanks gives 7.5. The best Q17
  template scores at least as well at 199 of 493 comparison times
  in the first test and at eight in the second. On KIC 7190639 and
  the known KIC 12254688 all PDCSAP visits beat every comparison time
  when fitting the noise to the full window. [Waveform tests](passages.csv)
  give conditional comparisons after period selection. The 985.98 d extrapolation gives
  a negative contrast in all five [Sector 75 reductions](sector75.csv).
* **KIC 7346160** has an apparent 712.89 d pair with a combined
  offset of 0.066 arcsec, well inside the 0.377 arcsec injection
  radius. At that phase the Ca II triplet gives −17.8 [−21.8, −13.7]
  km/s, opposite to the predicted +7.1 km/s. The sign persists with
  stricter spectral flags and at the alternative period of 702.1 d.
  For each visit the [off-time tests](rednoise.csv) find stronger
  excursions of both signs elsewhere in the light curve.
* **KIC 9703584** has a centered Q12 signal and a low astrometric cost.
  Zero of 128 measurable predictions in Q4 give a similar return.
  The spectra favor −4.8 km/s at the imposed phase against the expected
  +5.8 km/s. **KIC 7811112** gives a plausible positive velocity but
  the event overlaps a gap and a smooth maximum fits comparably well.
  The [return tests](recurrence.csv) use correlated trial periods.
  The real Q14 pulse of KIC 3835482 illustrates the risk of a missed
  visit near a gap.
* **KIC 11284400** has two clear visits at 282.11 d. The intervening
  Q11 window has only three good central samples. The NASA inverted
  run flags the event as an FP with a [SKYE warning](https://arxiv.org/pdf/1710.06758#page=15).
  Keeping the long orbit and adding a circular 0.2 solar mass lens at
  this period raises χ² by 149 or by 59 with a 0.08 mas noise floor.
  **KIC 6937017** has a strong combined image at 25.85 d but a large
  primary. Fitting the outer velocity as well gives a signed inner
  amplitude of 1.3 ± 0.8 km/s. Even the 0.2 solar mass test requires
  7.7 km/s.
* **KIC 9519346** illustrates a misleading improvement in astrometry.
  A free second axis at 9.38 d decreases χ² by 44, falling to 5.7
  with the added floor. The light curve repeats at one eleventh
  of the period. Of 1,311 intermediate windows, 1,081 rise above both
  sides. The fitted inner velocity is 0.4 ± 3.9 km/s against a minimum
  test amplitude of 13.3 km/s.
* **KIC 8677016** appears under the expanded mask. Of 70 central
  samples in Q3, 41 carry a flag. On the same channel nine comparison
  stars brighten and 19 dim. The 345 d spectroscopic solution can fit
  the time. The extrapolation over 15 cycles gives no positive contrast
  above twice the local scatter in six TESS reductions. Period uncertainty
  and shared flux data limit both Sector 75 tests. The event remains
  unresolved. [Expanded events](rolling_events.csv) ·
  [Channel checks](rolling_peers.csv) · [Extra RV fits](extra_sb1.csv) ·
  [Sector 75 tests](sector75.csv)

## K2 follow-up

![An asteroid crossing and the spectroscopic test of a second K2 pair](k2.png)

**EPIC 249234732** is the only K2 target passing the repeat timing
test. Two C15 peaks are separated by 74.6823 d. A total of 41
OpenOrbit draws match, and the constrained astrometric fit adds only
1.24 to χ². However, the two corrected image profiles score −1.01 and
+1.69. EVEREST gives +1.31 and +0.29, and K2SFF gives −1.12 and
+0.73. The dark companion would require +49.3 km/s. The 13 valid
Gaia velocities give +18 ± 42 km/s, sensitive to a single visit.
The Ca II triplet in 39 spectra gives −2.5 [−7.0, +2.1] km/s. The
log likelihood at the prediction relative to a constant is −26.8.
It stays negative when omitting any one observing group, with stricter
quality flags and at all 128 tested phases. These two velocity checks
share observations. [Spectral tests](spectra.csv) ·
[Velocity grid](velocity_grid.csv) · [TESS visits](repeat_tess.csv)

**EPIC 246420312** is the only repeat with two strong visits in both
EVEREST and the K2SFF best aperture. In the first visit, the excess
moves through 9.8 pixels. The position and velocity match asteroid
**223129 (2002 VD67)** to 1.25 arcsec and 0.07 arcsec per hour.
The second visit has a large excess outside the aperture. No repeat
has two visits scoring at least three in all four reductions. Across
the K2 sample the [track test](tracks.csv) gives eleven flags for ten
distinct windows and none among 1,395 testable times shifted by ±2.5 d.
In nine of those ten windows, the nearest known asteroid is within
1.8 arcsec of the fitted track position and 0.45 arcsec per hour of its
velocity. Those numbers describe the observed residuals. EPIC 212585652
in C17 shows motion through 6.5 pixels without a close asteroid or
comet match.
[Tracks](track_points.csv) · [JPL comparisons](movers.csv) ·
[Independent reductions](alternate.csv) · [Outer pixels](halo.csv)

Of the 533 isolated rises and 229 repeat visits, 369 and 165 have a
measurement in all four series (SAP, PDCSAP, EVEREST and K2SFF
BESTAPER). Of those, 25 and three reach a score of three in all four.
The reductions share observations. EVEREST has no product at five
of the windows. Other missing tests have gaps or insufficient local
coverage.

![Motions in six central K2 images compared with JPL](sky_motion.png)

* **EPIC 201184294** shows how a moving source can escape the
  seven-point track test. During six central exposures of the
  3.3 h C10 event the light moves east by 4.58 and south by
  2.59 arcsec per hour. The position and motion agree with
  [11328 Mariotozzi](https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr=11328)
  within 0.53 arcsec and 0.26 arcsec per hour. This additional
  identification uses the [short exposure test](short_tracks.csv) on 15 windows
  separately from the original eleven flags. **EPIC 211631458** in
  C18 is another close match. The differences from
  [1280 Baillauda](https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr=1280)
  are 1.02 arcsec and 1.05 arcsec per hour. The third panel shows a
  known match and the fourth shows an event that stays on target.
  In **EPIC 246194159**, the six core centroids are 18.2 arcsec
  from the target in RMS and 3.0 arcsec from the projected path
  of 10328 (1991 GC1). The motion differs by 2.42 arcsec per hour.
  The source moves, but this identification is less secure.
  **EPIC 249607983** in C15 is also ambiguous. The eight centroids
  have a median separation of 1.26 arcsec from the path of 562488
  (2016 AU13). The RMS is 3.90 arcsec versus 6.68 from the star, and
  the fitted rate differs by 2.40 arcsec per hour. We retain this as
  possible contamination.
* **EPIC 246022000, 246141520 and 246173182** have high scores in
  C12. All 78, 57 and 47 pixels outside their respective apertures
  brighten. In every case the median [excess per outer pixel](halo.csv)
  reaches at least 96% of the median inside. The whole stamp
  brightens, which explains why even the reported aperture fluxes
  can give a strong pulse.
* **EPIC 223029655** gives positive scores of 3.5–5.1 in the four
  reductions. Fixing the passage time costs only 1.78 in astrometric
  χ². However, the FLAME radius is 17.6 solar radii, so the fitted
  orbit predicts less than 1 ppm for a uniform source, versus the
  2,728 ppm rise. The corrected image profile scores 1.8. The 14
  valid velocities give −2.4 ± 3.5 km/s against a prediction of
  +19.3 km/s. In the Ca II fit the predicted curve loses 14.9 in
  log likelihood to constant velocity. Among the 28 K2 isolated
  rises with an interior preferred astrometric cost below 20, 17
  have all four measurements and only this one reaches three
  in each.
* **EPIC 211938625** is the only isolated event passing all four
  scores and the image check. Its 3.6 h C16 feature sits on a strong
  13.31 d modulation. The additional motion reduction has no central
  exposure, and the light curve contains 15 stronger positive
  contrasts. Even the free astrometric fit is poor (χ² near 2,950
  on 72 transits). The imposed fit reaches a bound and adds about
  22,800. The catalog orbit fails this interpretation.
* **EPIC 201449820** has a 3.1 h C10 brightening with a contrast
  above 2% in EVEREST and K2SFF. In all six central exposures the
  [bright-pixel centroid](short_tracks.csv) lies within 0.14 pixel
  of the target after pointing correction. On the asteroid comparison
  the six offsets all exceed 1.5 pixels. The 597 d orbit of
  EPIC 201449820 favors an inclination near 53°. A foreground
  crossing adds over 1,000 to χ² even with an extra 0.08 mas of
  noise. The cause of this transient remains open.
  [Campaign variability and coverage](k2_context.csv)

The five centered K2 singles all incur nominal astrometric costs above
82. In EPIC 246043087, all 71 measured outer pixels brighten too.
At the EPIC 220175542 event, 49 other rises and 83 dips occur within
two spacecraft cadences. A total of 87 K2 singles have at least five
other simultaneous rises. The only passing K2 repeat image belongs
to EPIC 211633247, where the 112.6 d fold conflicts with an 18.82 d
inclined orbit. [Coincidences](coincidence.csv) · [Channel checks](channel.csv) ·
[Individual image results](pixels.csv)

**EPIC 220566518** illustrates why a velocity match can mislead.
The 42 d solution predicts 30.3 km/s. The measured velocities give
25.3 ± 3.6 km/s and the Ca II scan gives 26.2 km/s. Its apparent
1,148 ppm pulse occurs in the same C8 disturbance as EPIC 220175542.
The nominal uniform point lens would give just 144 ppm. For
**EPIC 251628925** the 48 d velocity variation also looks plausible
but the observed contrast is 26 times the predicted scale. Eight
other targets brighten at the same time in C17.

## Outside the orbit census

We tested the catalog periods on the orbit sample first. There are
13,533 Kepler period records on 2,668 stars, including 2,800 inverted
events. The inverted events also receive a fixed-epoch trial. The K2
table contains 206 records on 139 matched stars. Four lack a period
and two lack a standard light curve. The [33,464 signed trials](archive.csv)
include both K2 reductions. They yield 69 positive profiles and 335
negative ones. The three positive K2 profiles have at most one
clear visit or deep dips and many missing pulses. [K2 ephemerides](k2_periods.csv)

### Inverted Kepler comparison

![Two inverted Kepler detections with different velocity evidence](inverted.png)

The [inverted DR25 run](https://github.com/nasa/kepler-robovetter/tree/0266fad7a1ce50be01ff8e08d805c098b53fcd82)
labels 95 hosts as planet candidates in sign-reversed data. Twelve were
already in the census. We searched the other 83 and tested the Gaia
epoch data at the archived periods for the 93 reliable counterparts.
This targeted comparison leaves the general Kepler population without
catalog orbits largely untested. [Host selection](invpc_records.csv) ·
[Photometry](invpc_periods.csv) · [Gaia fits](invpc_gaia.csv) ·
[Velocity stacks](invpc_spectra.csv) · [Additional windows](invpc_coverage.csv)

* **KIC 9632829** has a 247 ppm fitted peak at 20.766632 d. Blind
  folding independently gives 20.76633 d. Of 71 predicted times, 56
  have a quality-zero in-pulse sample and 48 have a usable local
  profile. Seven pass the individual photometry test. The
  [image sum](stack.csv) is positive in 45 of 48 and gives 262 ± 26 ppm
  at 0.18 arcsec, inside the 0.45 arcsec injection radius. Permitting
  rolling-band flags gives 63 local profiles with 57 positive contrasts
  at the catalog duration. The 84 Gaia transits favor fixed-phase
  circular motion by 38.7 in twice log likelihood. The sky axis is
  0.117 mas, with a largest component error of 0.017 mas, implying
  82.8 km/s under the circular dark-companion model. None of 45
  single-transit velocities passes the archive quality flags. The
  44 usable spectra give 67.5 [61.7, 73.3] km/s at fixed phase.
  Sychev's 59 km/s spectral estimate is within 1.1 log likelihood
  units of the maximum of this [template scan](invpc_velocity_grid.csv).
  One of the triplet lines alone offers no support. Ground-based
  velocities would be particularly useful.
  The [phase scan](eclipses.csv) at the fitted F2 width gives a
  median PDCSAP contrast of +231 ppm at the pulse and +3 ppm half
  a period later. The minimum at phase 0.551 has −84 ppm, but the
  two cycle parities give −96 and +15 ppm. We find no secure eclipse.
  [TESS and Gaia G](invpc_visits.csv) have too little precision to
  check a 247 ppm signal here. Of 12 TESS sectors, 11 cover the
  target and Sector 74 falls outside the science pixels. The 15
  measured visits give −874 ± 1,008 ppm at the archived ephemeris
  and −902 ± 713 ppm at the blind one for a ±0.62 d fit. The single
  overlapping Gaia G transit at the archived times has an error of
  887 ppm.
* **KIC 10782875** also has a centered stack at three times its
  inverted period. The shorter 81.58 d clock accounts for the six
  intermediate brightenings. The Gaia spectra favor 3.9 [1.8, 6.0]
  km/s. The 19.2 km/s circular prediction does worse than zero
  by 21.7 log likelihood units. [Burke et al.](https://arxiv.org/pdf/1901.00506#page=4)
  removed this star from their inverted false-alarm sample.
  A [tidal waveform test](invpc_tides.csv) on the second half of
  the mission gives an RMS near the event of 59.5 ppm against 71.7 ppm
  for the pulse. KIC 3750091 also favors the tide in this comparison.
  The difference is small for KIC 11719549.
* **KIC 10547494** has an isolated Q10 event at BKJD 921.865.
  The two flux series agree at about 345 ppm and the image passes.
  In a [separate astrometric test](invpc_single.csv), the minimum
  χ² penalty exceeds 115 across the 41 tested circular periods of
  800–3,000 d with a dark companion of at least 0.2 solar masses.
  A [counterexample](invpc_example.csv) at 10,000 d and eccentricity
  0.895 gives an 8.48 h pulse and costs only 2.8 in velocity χ²
  while improving the position fit by 8.0. This is an illustrative
  orbit chosen after testing alternatives. The period is unknown.
  All 20 highest off-time PDCSAP rises and 17 of the top 20 dips
  occur on channel 50, which has 32% of the usable centers. The
  corresponding SAP counts are 12 and 7. In Q6, Q10 and Q14 the
  [three largest rises per quarter](invpc_channel.csv) peak on the
  same pixel. It contains over half the target light. Removing it
  still gives a profile score of 4.0 on the Q10 event. The origin
  remains unresolved.

### Companion mass scale for KIC 9632829

![Conditional Kepler and Gaia mass profiles for KIC 9632829](mass.png)

We can test whether the 20.77 d signal has a plausible lensing
amplitude using the same orbit for the Kepler pulses, Gaia positions
and spectra. The [mass profiles](invpc_mass.csv) assume a circular
orbit and a primary of 1.11 solar masses and 1.85 solar radii.
Fifty windows have enough coverage for a local quadratic fit,
including two outside the stricter 48-visit image comparison.
With the cold white dwarf model the Kepler data alone peak near
1.16 solar masses. Including Gaia moves the peak to **1.29 solar
masses** on the finer grid. The model gives 5.18 h, 283 ppm,
55.6 km/s and a sky axis near 0.078 mas at the measured parallax.
The velocity and position are both below their separate best fits.

The point lens reaches nearly the same joint fit (0.29 lower in log
likelihood). Changing the primary radius by ±10% shifts its best mass
from 1.05 to 1.50 solar masses. The larger radius brings the white
dwarf fit to the top of its 1.4 solar mass grid. These shifts are
sensitivity tests. The companion type remains unresolved.

We also tested the [odd and even pulse difference and delayed dip
reported by Tharindu Jayasinghe](https://github.com/macrogrants/skydex/blob/a2890e8f9e26535dd69980490b1697148a6330c4/findings/followups/kic-9632829-self-lensing-binaries/joint-model-and-verdict.md#L83-L84).
With one common pulse shape, [odd cycles](invpc_parity.csv) peak at
272 ± 24 ppm and even cycles at 224 ± 34 ppm. The difference is
**48 ± 40 ppm** in PDCSAP, 72 ± 38 in SAP and 75 ± 38 when admitting
rolling-band flags. Errors come from omitting one quarter at a time.
The sign persists, but the size is uncertain. At half an orbit the
PDCSAP contrast is +13 ± 26 ppm. At the proposed offset of +0.52 d
it is −32 ± 21 ppm, or −50 ± 19 ppm with the expanded mask. That
time was selected from the same observations. These checks provide
no independent evidence for an eclipse.

### K2 false positives

The [NASA K2 table](https://exoplanetarchive.ipac.caltech.edu/docs/API_k2pandc_columns.html)
contains 250 hosts with an FP or refuted signal. Of these, 43 are
in the orbit census and 207 are [additional hosts](k2fp_hosts.csv).
The latter contribute 304 checked light curves. Of 205 hosts usable
at standard quality, two give isolated rises. No positive archive
profile survives. The three positive blind folds give no passing
individual images. EPIC 212679798 has 12 possible missing visits
and a deep dip near one fourth of the proposed 7.34 d period.
[Off-census periods](k2fp_periods.csv) · [Images](k2fp_pixels.csv)

The [expanded quality mask](rolling_fp.csv) permits checks on two
additional FP hosts across the two samples. EPIC 228729473 has dips at
16.77 d. EPIC 204760247 yields no new positive signal. In total we
tested **all 250 hosts**. The last, EPIC 207517400, lies on the
Campaign 0 stamp of EPIC 202136151, 17.8 arcsec away. Extracting at
the FP position recovers dips in five measurable windows, with
contrasts from −1.17% to −2.36% in the larger aperture. Blind folding
of the inverted flux gives 6.38698 d near the catalog 6.3878 d.
The fitted dip location is 0.025 pixel from EPIC 207517400, 0.88
pixel from its closest Gaia neighbor and 4.48 pixels from the stamp
target. Neither extraction yields a passing positive pulse.
[Extraction](c0_search.csv) · [Windows](c0_visits.csv) ·
[Period tests](c0_periods.csv)

## KIC 2161250 in detail

![Joint pulse, astrometry, velocity, timing and eclipse checks for KIC 2161250](lens.png)

**The Q8 mid-pulse time agrees with SkyDex.** The
[SkyDex catalog, row 4](https://github.com/macrogrants/skydex/blob/a2890e8f9e26535dd69980490b1697148a6330c4/findings/code/kic-9632829-self-lensing-binaries/catalog.csv#L4)
lists BKJD 797.478 for Gaia DR4 2051797656466491520.
[Sychev, Table 1](https://zenodo.org/records/25673438/files/kepler-self-lensing-gaia-dr4_note.pdf#page=3)
gives 797.478 ± 0.013 d. Our [joint median](lens_posterior.csv)
is **797.48108** (16th–84th percentiles 797.46717–797.49381),
**4.44 min later**. The published time is inside this interval and
all ten [sensitivity intervals](lens_sensitivity.csv). The duration
also agrees, 25.86 h here and 25.8 ± 0.6 h in the report. Both fits
use the same Kepler observations.

BKJD is BJD(TDB) − 2454833. The [search table](events.csv) records
797.44019 at the maximum of the discrete grid and 797.50516 after
the local profile fit. These estimates locate the same day-long
pulse. The joint model starts from the latter time and fits the
center freely within ±0.25 d. The SkyDex time enters only the
comparison. The [local timing check](lens_primary.csv) at fixed pulse
shape gives 797.48092.

We also [fitted the Q8 photometry alone](contact_times.csv), with no
orbital model. With a rounded profile the medians are 797.48561 in
PDCSAP and 797.48745 in SAP. With a box integrated over the exposure
they are 797.48694 and 797.48777. The SkyDex center falls inside both
rounded 68% intervals, just below both box 68% intervals, and inside
all four 95% intervals. These shape tests use the same exposures.

The [earlier detector](../2161250/README.md) assigned 4.303 against a
cut of 5. The updated search obtains local contrast 4.27 and a contact
score of 14.57, giving a combined rank score of 7.28. At the fitted
window the mean excesses are 1,783 ppm in PDCSAP and 1,814 in SAP.
The [calibrated PRF fit](prf.csv) lies 0.090 pixel from the target,
inside the 0.192 pixel injection radius. A neighbor is only 0.278
pixel away. There is no uninterrupted triplet of three equal windows.
With 49 in-pulse and 48 and 47 flank samples the
[registered field test](lens_aligned.csv) gives 0.262 arcsec versus
0.846 arcsec for the 95th percentile of 1,023 injections. Motion
is below the [stationary threshold](drift.csv). The [full-frame
crosstalk check](crosstalk.csv) bounds a total eclipse of the reference
donor flux at 19.2% of the signal. In the [detector test](detector.csv)
no other target among 159 has a simultaneous positive PDCSAP score
above four when scaled by its quarter-wide scatter. This score differs
from the local profile statistic in the [peer list](peers.csv.gz).
The latter contains 182,116 measurements across 1,741 windows,
including six positive and eleven negative local scores reaching
four among the 159 peers for this event. The two-sided counts
matter because these local scores can be high on variable stars.

The joint fit uses 237 Q8 exposures, 844 Gaia CCD measurements in
98 transits and 52 usable spectra. There are no valid archive velocities
in 53 transits. The [Ca II likelihood](lens_velocity.csv) only weakly
favors the prediction over zero. In the separate fixed-orbit spectral
grid the signed amplitude is 20.5 [13.5, 27.4] km/s, above the 6.2
km/s prediction. Retaining the 32 spectra passing the stricter
quality cuts gives 18.2 [−27.7, 55.2] km/s. The spectra cannot
establish the orbit. The joint fit assumes a white dwarf with
a mass prior from 0.4 to 1.3 solar masses. Intervals below are the
central 68% within the fitted orbital solution.

| Parameter | Median | Interval |
| --- | ---: | ---: |
| Pulse center (BKJD) | 797.4811 | 797.4672–797.4938 |
| Duration (h) | 25.86 | 25.12–26.88 |
| Net peak (ppm) | 1,812 | 1,634–2,002 |
| Period (d) | 1,239.2 | 1,222.1–1,251.5 |
| Eccentricity | 0.137 | 0.083–0.180 |
| White dwarf mass (solar masses) | 0.506 | 0.449–0.572 |
| Velocity semi-amplitude (km/s) | 6.79 | 6.19–7.44 |

**The next pulse is poorly timed.** The median is 24 February 2028
TDB. The 68% window runs from 29 November 2027 to 24 April 2028 and
the 95% window from 19 August 2027 to 25 July 2028. An easier test
is the predicted velocity change from 1 May 2027 to 1 September
2028, **−12.2 [−14.0, −10.2] km/s**. The same instrument at both
epochs would remove an unknown constant offset. The available
[TESS exposures](lens_tess.csv) cover at least 70% of a pulse for
only 8.0% of the draws. The [Gaia G observations](lens_gaia_g.csv)
have a 3.4% chance of sampling the pulse at least once.

The [eclipse search](lens_rear.csv) finds a weak preference for a
secondary in PDCSAP, only +0.45 in log likelihood after integrating
over the orbit. Dips near BKJD 1324.10 and 1399.57 are selected from
many trials. Their [images](lens_dip_pixels.csv) do not localize a
secure eclipse. An untrimmed SAP calculation concentrates 35% of
its weight in one group. After trimming gap edges it gives only
+0.06. We withhold the unstable quantiles. A fit without the eclipse
term gives a median period near 1,235 d.

[Posterior summary](lens_posterior.csv) · [8,192 draws](2161250.npz) ·
[Time windows](lens_windows.csv) · [Predicted velocity changes](lens_rv_forecast.csv) ·
[Sensitivity tests](lens_sensitivity.csv) · [Mixing](lens_mixing.csv) ·
[Effective sample size](lens_precision.csv) · [Independent numerical checks](lens_numerics.csv)
