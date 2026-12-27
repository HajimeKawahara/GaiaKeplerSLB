# Kepler control checks

The event list contains the blind search on five known self-lensing binaries,
four literature comparisons and KIC 8557406 as a neighbor check.
[See the light curves and reference windows](controls.pdf).
The [initial peak table](peaks.csv) has SHA-256
`01d326db2d93f93365bb5f64a93782f29f4b35d8a8f77c7b727e2427a37553b3`.
The detector receives no orbital information. Control clocks were public and
known at design time, so this exercise does not constitute a blinded trial.

## Recovery

| KIC | Matched / eligible | Reason for each missing opportunity | Gaia orbit match |
| --- | ---: | --- | --- |
| 3342467 | 4 / 15 | Q1 edge and Q16 gap. The other 11 eligible centers fall below threshold. | Both, unique |
| 3835482 | 1 / 1 | Q14 lacks a suitable left flank at the published time. A 1.2 d blind peak 11.28 h late passes the timing tolerance but fails the support test. | Both, unique |
| 6233093 | 1 / 1 | Q3 edge | Neither |
| 12254688 | 3 / 3 | All three eligible | Both, another source at 1.44 arcsec, 6.26 mag fainter |
| 8145411 | 1 / 1 | Cycle 1 lies between sections. At cycle 2, 34 of 40 cadences within 0.4 d have flags. | Neither, two Gaia sources within 0.24 arcsec |

All five systems have a supported blind hit. Two have supported repeats.
Of 27 predicted pulse centers, 21 pass the exact-time window check at one
or more widths. The Q14 tolerance match is kept separate from the ten
eligible matches. KOI-3278 has seven negative occultation hits.
Folding at its published clock gives +999 ± 57 ppm at the pulse and
−1176 ± 58 ppm at the occultation, using 0.20 d templates. This uses
the same data as the individual peaks.

KIC 8145411 gives one valid epoch for both the 455.826 d and 911.652 d
spacings with a 0.50 d template. At 0.80 d neither spacing has a valid
epoch at the exact centers. Admitting flag 16 for the Q12 pixel diagnostic
recovers positive flux there. The pulse search alone cannot choose the period.
The published shorter solution uses external data. The system is diluted.

[Window accounting](windows.csv) · [Fixed measurements](visits.csv) ·
[Stack estimates](stacks.csv) · [Catalog entry](selection.csv)

## Orbital timing

One covariance draw must fit every compared event on the same branch.
For SLB1 the two tolerance matches share 3 of 2,685 accepted NSS draws
and 17 of 4,096 OpenOrbit draws on branch 0. The late Q14 match makes
this a weaker test. For SLB3 all three matches share 13 of 4,094 NSS
orbital draws and 19 of 4,096 OpenOrbit draws on branch 1. Its 29.3 d
SB1 solution fits no two. For KOI-3278, three draws per catalog on branch
1 fit at least two of the four blind matches. None fit all four.

A separate search learns the phase from photometry and uses the catalog
period range. It recovers 88.17649, 683.24278 and 418.71097 d for
KOI-3278, SLB1 and SLB3. Shared Gaia observations make the two catalogs
dependent. The low fractions and the failure to cover all KOI-3278
peaks illustrate the limited resolution of the 4,096 draws.

[Timing by node](timing.csv) · [Per-peak links and cycle aliases](links.csv)

## False positives

- **KIC 8622134.** The three 1.2 d windows contain 176 of 176 cadences
  flagged for rolling bands. None triggers in the strict search.
  At KOI-5551 epochs on channel 44, the two nearby targets brighten by
  about 2,000–3,000 ppm while KOI-5551 dims by 820–1,100 ppm.
  Light outside the optimal aperture varies strongly. The target's
  aperture moment offsets are 0.33, 0.23 and 0.20 pixels. The corresponding
  empirical upper-tail ranks are 0.021, 0.036 and 0.053. The simultaneous
  and opposite signs implicate contamination. Its path remains uncertain.
- **KIC 6522276.** Only Q17 triggers at the two comparison times. Q9 lies
  near the edge. The three published velocities span 0.17 km/s. At the same
  times, a circular edge-on 768.55 d orbit through the approximate first
  pulse with a solar-mass primary gives spans of 3.57 and 8.84 km/s for
  0.2 and 0.6 solar-mass companions. These examples illustrate the
  published RV conflict. They do not test every eccentric orbit.
- **KIC 1429653.** The pulse at BKJD 872.247 scores 19.1. Its integrated
  offset is 0.08 pixels. The brightest pixel changes column for the last
  two of seven slices. A calibrated test below finds no significant motion.
  The comparison remains unresolved.
- **KIC 8112039.** Fourteen positive peaks match periastron. Over the
  ±3 d windows a separation-to-the-minus-third-power tide proxy gives
  520 ppm residual RMS against 746 ppm for the best shifted pulse on the
  six-width grid. The 90th and 91st harmonics persist away from periastron.
  The published inclination of 5.5 degrees rules out a stellar disk crossing.

Pixel offsets use the aperture's empirical median profile, so a blend remains
possible. The same-section comparisons overlap, and sparse or saturated
stamps limit localization. The RV illustration fits only a velocity offset.
All reported local scores and tail ranks serve as diagnostics.

[Inverted signals](inverted.csv) · [Pixel checks](pixels.csv) ·
[Seven slices](comet.csv) · [RV and tide checks](comparisons.json)

## Rechecking the moving-object label

The protocol follows Figure A2 of Kawahara et al. The caption of Figure 4
in [Griest et al. (2014)](https://iopscience.iop.org/article/10.1088/0004-637X/786/2/158/pdf#page=7)
also suggests C/2007 Q3. Their [Table 2 and Figure 5](https://iopscience.iop.org/article/10.1088/0004-637X/786/2/158/pdf#page=9)
put KIC 1429653 on a different, unidentified track with KIC 4751561 and
KIC 6870049. This matters because the Q9 pulse on KIC 4751561 is the same
event as the one in our extended search, within an hour of the table time.

We subtracted each target's interpolated TIMECORR and converted TDB to UTC.
[JPL Horizons](https://ssd-api.jpl.nasa.gov/doc/horizons.html) puts C/2007 Q3
6.78 degrees from KIC 1429653 at the measured peak, viewed from Kepler.
At the four Q9 positions attributed to that comet in Table 2 the separations
are 47–124 arcsec. We used the spacecraft state in the [JPL small-body
identification service](https://ssd-api.jpl.nasa.gov/doc/sb_ident.html)
with two passes, no required magnitude and half-widths of 0.20 degrees in
RA and 0.15 degrees in Dec. It found the comet at KIC 3936698. No cataloged
comet or asteroid matched at the four tested times on KIC 1429653, 4751561,
6870049 or 5015667. The tests concern the specified epochs. An uncataloged
object or an extended tail could evade the catalog check.

The two segments of the proposed unidentified track would cover 204–267
Kepler pixels in 15.55 hours at their mean speeds. The first and last
thirds of the KIC 4751561 event give a fitted displacement of 0.032 pixels
against 0.149 pixels at the 95th percentile of stationary injections.
KIC 1429653 gives 0.215 against 0.305 pixels. A fixed stellar profile fits
both better than a plane across the stamp. All four C/2007 Q3 fields favor
the plane. This tests a diffuse background and a point source separately.
The images do not exclude every possible foreground or blend.

KIC 6870049 failed some of the original cuts. In the current products,
all 15 cadences within 0.15 d of its tabulated time carry flag 256 and
none enters our scan. The same is true in six comparison apertures on
other outputs. All seven show an increase in the fitted background. We
cannot use this point to verify the proposed trajectory.

[Time-resolved images](../motion.pdf) · [Position and shape tests](../drift_test.csv)
· [Ephemerides](../small_bodies.csv) · [Track rates](../track.csv)
· [Common gap](../background.csv)

## References

[Kruse & Agol (2014)](https://arxiv.org/pdf/1404.4379) and
[Kawahara et al. (2018)](https://arxiv.org/pdf/1801.07874) supply the
original examples, comparison cases and RVs.
[Masuda et al. (2019)](https://arxiv.org/pdf/1907.07656) and
[Yamaguchi et al. (2024)](https://arxiv.org/abs/2405.00780) describe
KIC 8145411. [Welsh et al. (2011), Table 2](https://arxiv.org/pdf/1102.1730)
supplies the periastron clock and geometry.
