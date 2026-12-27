# Kepler and K2 self-lensing search

**27 December 2026 · Gaia DR4 NSS and OpenOrbit v2.4**

**KIC 5015667 is the first target for RV follow-up.** Its single Kepler pulse
agrees with a nearly edge-on Gaia orbit. KIC 4751561 is a lower-priority,
previously published brightening recovered in a relaxed search. Both are
unconfirmed. No K2 event or additional repeating system reached that priority.

[Pulse, image and RV comparison](candidates.pdf) · [Ranked review](review.csv)
· [Repeated signals](repeats.pdf) · [Controls](pilot/README.md)
· [Reproduce the analysis](reproduce.md) · [Study record](../mceg/studies/pulses.yaml)

## Two single pulses

| Quantity | KIC 5015667 | KIC 4751561 |
| --- | ---: | ---: |
| Gaia DR4 source | `2053253616018994304` | `2053227910631778816` |
| TIC | 138093916 | 138093115 |
| Approximate ICRS position in May 2027 | 19h32m33.24s +40°07′47.3″ | 19h32m50.95s +39°49′27.6″ |
| G magnitude | 15.96 | 15.64 |
| Selection | Primary, Q8 | Relaxed only, Q9 |
| Event | `5015667-8-1` | `4751561-9-1` |
| Blind PDCSAP / SAP scores | 28.71 / 26.77 | 18.42 / 9.34 |
| Fitted center, BKJD (TDB) | 754.1835 ± 0.0051 | 879.6477 ± 0.0050 |
| Duration | 16.16 h | 15.55 h |
| Fitted peak in the chosen flux | 5,213 ppm PDCSAP | 4,520 ppm SAP |
| Target peak after dilution correction | 5,213 ppm | 6,179 ppm |
| Gaia alone, inclination | 90.36° ± 2.91° | 95.97° ± 2.12° |
| Gaia alone, nearest conjunction in BKJD | 762.3 ± 58.4 | 938.2 ± 38.8 |
| Extra astrometric χ² in joint fit | 0.10 | 10.33 |
| Conditional period | 1,029.8 ± 10.4 d | 1,171.7 ± 11.5 d |
| Conditional lens mass | 0.553 ± 0.031 M☉ | 0.637 ± 0.040 M☉ |
| Predicted primary RV semi-amplitude | 8.60 km/s | 9.20 km/s |
| Next nominal pulse, TDB | 2027-12-26 ± 63 d | 2027-06-14 ± 58 d |

The periods, masses and forecasts assume a dark white dwarf and the chosen
cycle and node. Errors are local, conditional 1σ estimates. They omit
model choice, search selection, systematic errors and other possible orbits.
Each fitted orbit puts only one foreground conjunction in the Kepler data.
Across the tested flux, window, limb-darkening and stellar assumptions,
the fitted companion masses span 0.532–0.583 and 0.621–0.688 M☉.
These ranges describe the tested variants only.

**KIC 5015667.** On the nearer node 17 of 4,096 OpenOrbit draws match the
blind peak time and one also gives a suitable chord and scale. NSS gives
15 of 3,665 time matches and no matching chord. These counts depend on the
finite draw bank. Refitting 89 Gaia transits without Kepler gives
P = 1,027.7 ± 16.3 d. Leaving out one group of scans at a time gives an
astrometric cost of 0.00–1.29 in χ² for a central crossing at the pulse.
An asymmetric Gaussian fits poorly, but a trapezoid fits slightly better
than a free lens profile (χ² 188.6 versus 191.7 for 169 degrees of freedom).
The shape alone cannot identify a lens.
[Joint fits](5015667/joint.csv) · [Shape tests](5015667/shapes.csv)
· [Scan tests](5015667/jackknife.csv)

**KIC 4751561.** This source has only an OpenOrbit solution in the modeled
catalogs. Of 4,096 draws on the nearer node, 24 hit the time and none
crosses the star at that time. A post-selection check relaxed the geometry
and timing constraints. The free fit to 68 Gaia transits prefers a later
conjunction. A central crossing at the pulse costs 7.88–12.98 in χ² across
scan omissions and 5.06 with a 0.10 mas error floor. The field model gives
a target light fraction of 0.731 in the SAP aperture. The header gives
0.505, which raises the inferred target peak to 8,877 ppm. The reference
fit uses the field estimate.
[Joint fits](4751561/joint.csv) · [Scene](4751561/scene.csv)
· [Scan tests](4751561/jackknife.csv)

[Griest et al. (2014), Table 2 and Figure 5](https://iopscience.iop.org/article/10.1088/0004-637X/786/2/158/pdf#page=9)
placed the Q9 event on a proposed moving-object track. Its excess moves
0.032 pixels between the first and last thirds. A stationary injection
gives 0.149 pixels at the 95th percentile. The proposed track would span
over 200 pixels during the full event. The data disfavor that track.
An unknown blend or foreground signal remains possible. The related
KIC 1429653 comparison stays open. The Kepler-view ephemeris places the
named comet C/2007 Q3 6.78° away.
[Motion tests](motion.pdf) · [Literature and ephemeris check](pilot/README.md#rechecking-the-moving-object-label)

### Localization and independent checks

The fitted offsets from the target are 0.050 and 0.036 pixels, inside
the [Q8](5015667/scene.csv) and [Q9](4751561/scene.csv) injected 95% radii
of 0.081 and 0.087 pixels. The motion-corrected aperture moments are less
reassuring, with empirical upper-tail ranks near 0.015 for both stars.
The detector response fit accounts for neighbors and aperture truncation.
There are no other fixed-time PDCSAP scores above four among the
[215](5015667/channel.csv) and [207](4751561/channel.csv) measurable comparison
stars on the same outputs. Both quarters have 19 positive triggers across
all outputs within the pulse width, against a median of 22 at other times.
Negative electronic cross-talk from a total donor eclipse in the tested
pre-event images could account for at most
[0.274%](5015667/crosstalk.csv) and [0.005%](4751561/crosstalk.csv) of the excess.
This bound assumes the measured donor flux and tabulated linear coupling.

Gaia has zero valid individual RVs in 48 and 35 visits. A Ca II triplet
test of the noisy spectra is inconclusive. [LAMOST DR12](https://www.lamost.org/dr12/v2.0/)
has one low-resolution visit for KIC 4751561. It differs from the Gaia
catalog velocity by −9.4 ± 10.1 km/s, too imprecise to verify the orbit.
The DR11 entry is the same exposure. The [inventory](spectroscopy.csv)
also checks APOGEE DR17 and RAVE DR6. No Gaia G measurement falls inside
either nominal pulse. In the [Q8 target](5015667/other_visits.csv) and
[Q9 target](4751561/other_visits.csv) TESS checks, the chosen sectors miss
the preferred centers or the target falls off the active silicon. The
estimated single-pulse scores in the usable sectors are below one.

**A discriminating test** is repeat spectroscopy. Relative to 2027-05-01,
the joint fits predict the following changes in the primary star's velocity.

| Second date (TDB) | KIC 5015667 (km/s) | KIC 4751561 (km/s) |
| --- | ---: | ---: |
| 2027-10-28 | −5.5 ± 1.8 | −8.9 ± 1.5 |
| 2028-05-05 | −13.5 ± 1.9 | −11.7 ± 3.1 |

These differences cancel the systemic velocity. Their formal errors
include the covariance between epochs and exclude measurement noise.
An RV curve can test the orbit. A second pulse would independently test
the lensing interpretation. The wide timing errors make a single night
of photometry risky. See the ten-day RV grids for
[5015667](5015667/rv_forecast.csv) and [4751561](4751561/rv_forecast.csv)
and the pulse windows for [5015667](5015667/windows.csv) and [4751561](4751561/windows.csv).

## Repeats and false positives

The [five Kepler controls](pilot/controls.pdf) all yield a supported blind
pulse. Ten of 21 eligible centers match, and two systems repeat on eligible
centers. Three systems have a modeled Gaia match, two of those unique.
[The pilot](pilot/README.md) lists all 27 reference centers, gaps,
misses, occultations and the four literature comparisons.

The primary screen has 43 repeating positive peaks on 12 stars, all
individually assessed. Fifteen on KIC 6956136 precede the KOI-3221 minima
by 1.14–1.45 d near periastron. The broad trough and eccentricity of 0.73
favor tides. Seven on KIC 9958387 flank the deep KOI-2677 dips.
KIC 11961695 illustrates a related failure of the single-event filter.
Positive lobes surround roughly 4% eclipses in Q5 and Q16.
[Host clocks and coincidences](flags.csv) · [All fitted visits](visits.csv)

**KIC 7190639** is a [previously discussed candidate](https://skydex.org/tess-gaia-dr4-double-self-lensing-candidates)
in the earlier GaiaTessSLB sample. A fitted 611.54156 d clock yields
681 ± 63 ppm across three visits. None of 1,023 section rolls reaches
its pair score. Q15 lacks a flank for the strict template. Two strict visits
give 784 ± 120 ppm, or 734 ± 117 ppm after removing oscillations.
Fixing the clock and a central transit costs 9.70 in astrometric χ².
The RV semi-amplitude is +4.86 ± 2.74 km/s against a predicted 8.81 km/s.
Constant velocity remains plausible. For the SLB3 control, the same method
gives +10.96 ± 1.81 km/s against 10.26 km/s.
[Comparison](repeats.pdf) · [Repeat tests](repeat_checks.csv)
· [Gaia fits](astrometry_checks.csv) · [Signed RV fits](velocity_checks.csv)

**K2.** The only primary repeat system, EPIC 214363970, loses support
without the strongest visit. EPIC 206166773 weakens in both
[EVEREST](https://archive.stsci.edu/hlsp/everest) and
[K2SFF](https://archive.stsci.edu/hlsp/k2sff). The strong C12 rises on
EPIC 246280391 survive both reductions, but all 45 pixels outside its
aperture brighten in both windows. Another star shows the second diffuse
rise too. This occurred during the [Mars interval](https://keplergo.github.io/KeplerScienceWebsite/archived-k2-data-release-notes.html).
The source of the diffuse light is uncertain.
[Alternate reductions](reductions.csv) · [Aperture checks](diffuse.csv)

## Survey accounting

| Long cadence | Kepler | K2 |
| --- | ---: | ---: |
| Mission targets | 207,656 | 562,900 |
| NSS only / OpenOrbit only / both | 2,386 / 1,238 / 11,972 | 4,903 / 3,420 / 16,128 |
| Matched | 15,596 | 24,451 |
| Searched, including ambiguous fields | 15,596 | 24,280 |
| Searched, unique field | 14,779 | 23,292 |
| Searched, unique field, new sample | 14,425 | 22,490 |
| Verified light curves | 227,757 | 28,803 |
| Positive peaks / stars with peaks | 64,479 / 11,754 | 59,146 / 16,064 |
| Negative peaks / stars with dips | 120,569 / 11,275 | 65,968 / 15,336 |
| Primary / additional relaxed events | 504 / 235 | 123 / 173 |
| Unresolved among these events | 684 | 290 |
| Positive peaks outside event review | 63,740 | 58,850 |

The table includes controls and earlier targets except in the new-sample row.
New sample means outside the previously searched subset and the five controls.
Among the 171 K2 matches the search could not test, 27 had no listed light curves,
82 lacked a usable section and 62 had no valid window. Standard light
curves were absent for C9a, C9b and C10a. Two earlier K2 matches fail the
mutual association test. The [association summary](association.json),
[excluded pairs](excluded.csv), [coverage](coverage.csv) and
[census](census.csv) keep these cases separate.

Of 123,625 rises, 1,035 events on 705 stars entered follow-up. Of these,
103 have individual assessments and 932 have automated checks only.
The event outcomes are 974 unresolved, 38 with an alternative, 11 with a
conflict, nine control peaks, one on a previous candidate and the two leads.
Another 95 tests of fitted clocks on 92 stars bring the union to 773 stars.
The [signed ledger](signed_peaks.csv.gz) marks all 122,590 other rises
`unreviewed`. Join `event` to `test` in [review.csv](review.csv).
The [counts](counts.csv) separate survey role, association, mission and sign.

Excluding the three matched controls leaves 39,873 searched stars,
123,604 rises and 186,511 dips. The 36,915 unique new targets account
for 114,397 rises and 163,440 dips. Of these rises, 470 entered the
primary screen and 343 more entered the relaxed review. Both leads
are in this subset. Here “new” refers to coverage relative to GaiaTessSLB.

## Sensitivity and background

[Injections](injections.pdf) used 120 stars per mission and 15,300
event-level trials. The fractions below measure blind PDCSAP recovery at
eligible centers, pooling six widths. Thirteen K2 centers already had a
rise before injection. At 1,000 ppm, 312 K2 hits are new.

| Injected peak | 250 ppm | 500 ppm | 1,000 ppm | 2,000 ppm | 4,000 ppm |
| --- | ---: | ---: | ---: | ---: | ---: |
| Kepler, out of 1,436 | 226 | 611 | 963 | 1,177 | 1,315 |
| K2, out of 909 | 47 | 129 | 325 | 554 | 723 |

For the 325 K2 triggers at 1,000 ppm the SAP score at the true center
reaches two in 117 cases and in 304 after position correction.
[Width and cycle counts](injections.csv) · [Motion check](motion_injections.csv)

On unique new targets, [native SAP support](phases.csv) yields 240 Kepler
stars with a compatible rise versus a median of 243 (222–272) at 15 phase
shifts. Five repeat versus seven (4–11). The negative comparison yields
215 stars and nine repeats at zero shift. In K2 the
[union of native and corrected SAP](motion_phases.csv) yields 75 stars
versus 77 (64–96) and 115 negative counterparts at zero shift. The positive
counts show no clear population excess. These comparisons stop at the
primary timing screen. Neither the shifted counts nor the injections give
a false-alarm probability for a lead, survey completeness or an occurrence rate.
