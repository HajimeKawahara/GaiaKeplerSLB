# KIC 7190639 and KOI-6157.01

**27 December 2026** · [Two-page figure set](koi6157.pdf) · [Analysis protocol](../../koi6157/README.md) · [MCEG study](../../mceg/studies/koi6157.yaml)

**Keep the 611.6 d self-lensing candidate under review.** Kepler shows a
shallow dip when folded at the selected 98.1 d period. A search of the
same star frequently produces peaks this strong under a sign reversal
test. The dip has no effect of practical importance on the conditional
white dwarf solution. Its physical origin is unresolved.

## Which signal was flagged?

The [NASA KOI entry](https://exoplanetarchive.ipac.caltech.edu/overview/KOI-6157.01)
refers to **the second** threshold crossing event (TCE) in the
[original validation report](https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/007/007190/007190639/dv/kplr007190639-20130815195353_dvr.pdf).
BKJD denotes BJD(TDB) minus 2454833. The durations and depths depend on the fitted model.

| Kepler fit | Period (d) | Epoch (BKJD) | Hours | Depth (ppm) |
| --- | ---: | ---: | ---: | ---: |
| [Q1–16 TCE 1](https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/007/007190/007190639/dv/kplr007190639-001-20130826182306_dvs.pdf) | 611.56123 | 188.1279 | 13.424 | 397 ± 55 |
| [Q1–16 TCE 2](https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/007/007190/007190639/dv/kplr007190639-002-20130826182306_dvs.pdf) | 98.10201 | 170.3340 | 1.952 | 205 ± 25 |
| KOI-6157.01 | 98.1020983 | 170.33189 | 1.225 ± 0.233 | 184 ± 40 |
| DR25 supplemental fit | 98.1025942 | 170.33047 | 2.055 ± 1.261 | 156 ± 26 |

Q1–16 TCE 2 had a multiple event statistic of 7.632. The usual DR24
and DR25 TCE tables have no entry for this KIC. The
[DR25 supplemental review](https://exoplanetarchive.ipac.caltech.edu/docs/PurposeOfKOITable.html)
revisited the KOI at a supplied ephemeris. Its identifier in that run
was 007190639-01. The [individual Robovetter result](https://github.com/nasa/kepler-robovetter/blob/0266fad7a1ce50be01ff8e08d805c098b53fcd82/kplr_dr25_sup_robovetter_output.txt#L837)
has only the **not transit-like** major flag, with score 0.300. The score measures
classification stability under perturbations of the metrics. It gives no planet probability.

* `MOD_NONUNIQ_ALT` flags insufficient separation from correlated noise in the alternative detrending. The first model-shift metric was −0.942, above the failure threshold of −3.
* `MOD_POS_ALT` flags a competing brightening in the folded series. Its model-shift significance was 7.04 compared with 8.83 for the dip. The third metric was 1.558, above the threshold of 1.

See the [NASA thresholds](https://github.com/nasa/kepler-robovetter/blob/0266fad7a1ce50be01ff8e08d805c098b53fcd82/Kepler-RoboVetter-DR25.cpp#L85-L90),
[flag logic](https://github.com/nasa/kepler-robovetter/blob/0266fad7a1ce50be01ff8e08d805c098b53fcd82/Kepler-RoboVetter-DR25.cpp#L562-L583)
and [Thompson et al. 2018, Appendix A](https://doi.org/10.3847/1538-4365/aab4f9).
The flags do not identify an eclipsing binary, a contaminating star or the
611 d pulses as the cause.

## The 98 d dip

![Fold, per-event depths, period search and registered difference image](dip.png)

The catalogue times give 15 windows in Q2–16. Q7 lacks in-event data,
and Q17 ends before the next event. With a local quadratic over ±12 h
and a 1.225 h exposure-integrated box, 13 of 14 estimates are positive
in depth. The mean is **153 ± 31 ppm in PDCSAP** and **157 ± 31 ppm in
SAP**. The validation input gives 159 ± 32 ppm. These reductions share
the same exposures. Errors use the scatter of off-event measurements,
propagated to an unweighted mean. The uncertainty is conditional on the
chosen times.

* The first and last seven usable events give 191 and 116 ppm. Dropping
  any one leaves 142–167 ppm. Changing the local half-window from 0.2 to
  2 d gives 127–198 ppm, with 13 usable windows at 2 d.
* The catalogue duration spans only 2.5 long cadences. The period is
  4801.019 nominal cadences. The two deepest averages are at cadence
  numbers 3004 and 3005 plus 4801 per cycle. Sampling near the same
  part of each exposure limits the shape information. This coincidence
  alone does not identify an instrumental cause.
* A joint fit to the 14 differences gives **145 ± 38 ppm** at the star.
  The best position is 0.63″ away. The 95th percentile of offsets in
  1,023 target injections is 2.34″. The four other Gaia positions in the
  fit are at least 11.8″ away and have negative projected scores. The
  same-channel control uses 113–147 other light curves per epoch.
  Two epochs give a channel median in the largest 5% of their controls.
  There is no repeating channel-wide dip. Selection on the target aperture
  can also localize noise to the target.
* The two TESS QLP visits covering nominal events, S40 and S80, give
  noise estimates of 2,265 and 2,672 ppm. Neither constrains this depth.
  Extrapolation of the KOI ephemeris adds further timing uncertainty.

[Individual events](events.csv) · [Baselines and subsets](depths.csv) ·
[Pixel fits](pixels.csv) · [Field positions](locations.csv) ·
[Injection check](position.json) · [Channel controls](channel.csv) · [TESS](tess.csv)

### How unusual is the peak?

With the KOI windows and the three long-period pulses masked, eight
0.1 d intervals in a 90–106 d search contain another dip at least as
strong as the **fixed** 1.225 h template. Three still do when requiring
14 or more usable events. Refining the period and phase of the KOI
itself raises its search score from 4.99 to **5.72**, the highest in
the unmasked KOI search. The best grid point is at 98.101 d and BKJD
170.335. The published ephemeris is retained for the measurements above.

For a like-for-like comparison we kept the KOI windows and excluded
the three pulses. We searched the same grid for all 2¹⁸ choices of sign,
one sign per Kepler quarter. **60,231 of 262,144 patterns (23.0%)** reach
the tuned peak or higher at either duration. For 1.225 h alone the
fraction is 15.2%. The test preserves gaps and within-quarter
correlations and assumes independent sign symmetry across quarters.
The band and durations were chosen after the catalogue result. This
comparison describes this particular search. It cannot reproduce the
mission-wide false alarm rate or establish whether a third body exists.

[Other periods](search.csv) · [Sign test](randomization.csv) · [Independent numerical checks](verification.json)

## Connection to the 611 d orbit

![Kepler brightening beside TCE 1, and the predicted rear conjunctions](pulse.png)

**The 98 d dip cannot be a sequence of eclipses of the proposed white
dwarf.** The period ratio is 6.2342. Six KOI cycles fall short of one
orbit by 22.97 d. The closest KOI events to the two predicted rear
conjunctions fall 13.38 d late and 9.59 d early. In 8,192 joint draws,
the respective event windows overlap in 11 and 119 draws, and never
in both conjunctions of the same draw. These counts use the fixed KOI
clock and each draw's own eclipse duration.

Excluding ±0.1 d at all KOI epochs removes **zero of 572** primary
photometric samples and 124 of 59,635 samples used for the white dwarf
eclipse test. Re-evaluating that likelihood with the original 2,560,000
proposals and fixed noise terms changes the log likelihood ratio from
−0.1542 to −0.1536. The period median moves by 0.045 s and the white
dwarf mass median by 0.0000024 solar masses. The conclusion in the
[original analysis](../joint/README.md) remains unchanged.

**TCE 1 has a different explanation.** The 611.561 d nominal dips
precede the positive pulses by 18.4, 19.0 and 19.6 h. Kepler's weak
secondary test also saw a dip 1.546 d after the first one. The two
features bracket the brightening. A local fit to the archived negative
template alone gives 422 ± 48 ppm. Including the positive pulse reduces
the leading dip to 92 ± 54 ppm. Q2 and Q8 together give 0 ± 66 ppm.
Q15 alone gives 290 ± 96 ppm, with a gap just after the pulse.
This favours a response to the adjacent brightening over a recurring
independent eclipse. The fits use the archived template and the local
noise model, without recreating the Kepler whitening pipeline.

At the DR25 supplemental 98 d ephemeris, excising ±1.8 d around all
three positive pulses changes the measured depth by less than 0.03 ppm
for each of six smoothing scales. The strongest positive phase also
stays fixed for each scale. This separate test cannot assign the phase
of NASA's original positive-event flag.

[Timing](timing.csv) · [Masked eclipse likelihood](mask.csv) · [Two-template fits](wings.csv) · [Alternative smoothing](phases.csv)

## Could the 98 d signal be another transit?

The joint primary implies a circular central transit of **16.55 h**
for a small companion. At the median scaled semimajor axis of 45.29,
even maximizing the geometric overlap over radius ratios up to one
gives only 28 ppm for a total duration of 1.225 h. This calculation
assumes negligible companion mass, a uniform stellar disk and no
dilution. A depth of 184 ppm needs at least 2.30 h in that model.
The duration is weakly constrained by the validation fits. Eccentric
motion, another host or a longer grazing event remain possible.

Adding a sine and cosine at the KOI period improves χ² by only 2.26
for the 29 Gaia velocities, after fitting the systemic velocity and
the scale of the long-period velocity curve. The signed sine coefficient
at fixed transit phase is 5.5 ± 3.7 km/s. Adding a free projected circular
motion to the 805 Gaia along-scan measurements improves χ² by 1.94–1.96
for four coefficients across the two inclination branches. These are
[conditional checks](orbit.json). They cannot exclude a planet-mass
companion. Independent, short-cadence photometry with precision well
below 150 ppm over an hour would provide the clearest test.

[Source identities](inputs.csv) · [Code and reproduction](../../koi6157/README.md)
