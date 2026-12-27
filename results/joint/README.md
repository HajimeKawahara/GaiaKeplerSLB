# Three Kepler self-lensing candidates

**Gaia DR4 and Kepler · 27 December 2026**

**KIC 7190639 is the best target for a timed repeat observation.** Its
three Kepler pulses localize consistently with this star. Its measured
velocities are compatible with the expected direction, although they give
little preference over a constant velocity. **KIC 5015667 has the closest
agreement with the Gaia orbit alone.** Its velocity curve remains a
prediction. KIC 4751561 is a lower-priority case because the field is
crowded, the offset is sensitive to background treatment and the
astrometric geometry is strained. **All three remain candidates.**

[Open the nine-page analysis](joint.pdf) · [Pixel localization](localization.png)
· [Repeat test](repeat.png) · [Posterior table](posterior.csv)
· [Observing windows](windows.csv) · [RV changes](rv_forecast.csv)
· [Reproduction](reproduce.md) · [MCEG study](../../mceg/studies/joint.yaml)

![Kepler pulses, Gaia along-scan displacements and RV predictions](overview.png)

## Joint solution

The intervals below are the 16th and 84th percentiles, conditional on
the chosen foreground node, local period solution, stellar priors and a
white dwarf (WD). The single pulses were selected in the [earlier
search](../README.md). KIC 4751561 entered its relaxed screen.
KIC 7190639 was [previously discussed](https://skydex.org/tess-gaia-dr4-double-self-lensing-candidates)
and recovered in the repeat search. These fits do not assign the
probability that a candidate is a self-lens.

| Quantity | [KIC 5015667](5015667.png) | [KIC 4751561](4751561.png) | [KIC 7190639](7190639.png) |
| --- | ---: | ---: | ---: |
| Gaia DR4 source | `2053253616018994304` | `2053227910631778816` | `2102713566044336896` |
| Kepler pulses | Q8 | Q9 | Q2, Q8, Q15 |
| Primary flux series | PDCSAP | SAP | PDCSAP |
| Primary samples | 225 | 237 | 572 |
| Gaia AL CCDs / transits | 786 / 90 | 594 / 68 | 805 / 92 |
| Valid Gaia RVs / available transits | 0 / 48 | 0 / 35 | 29 / 48 |
| Independent LAMOST visits | 0 | 1 | 1 |
| Period, d | 1030.8 [1018.8, 1038.4] | 1172.3 [1158.8, 1185.4] | 611.5856 [611.5794, 611.5912] |
| First model pulse, BKJD | 754.1851 | 879.6470 | 188.8949 |
| Eccentricity | 0.114 | 0.112 | 0.161 |
| Impact parameter | 0.41 [0.15, 0.61] | 0.27 [0.09, 0.46] | 0.41 [0.20, 0.55] |
| Primary mass / radius, solar units | 1.069 / 1.046 | 1.053 / 1.098 | 1.558 / 2.294 |
| WD mass, M☉ | 0.559 [0.499, 0.627] | 0.645 [0.577, 0.721] | 0.564 [0.515, 0.616] |
| WD radius, R☉ | 0.0133 | 0.0119 | 0.0132 |
| Predicted K₁, km/s | 8.63 [8.01, 9.32] | 9.25 [8.63, 9.93] | 8.70 [8.33, 9.09] |
| Lens / WD transit at centre, ppm | +5142 / −177 | +4636 / −113 | +836 / −37 |
| Net pulse in fitted series, ppm | 4957 [4764, 5162] | 4519 [4318, 4712] | 798 [739, 856] |
| Undiluted net pulse, ppm | 5072 | 6090 | 817 |
| Lens duration, h | 16.90 | 16.91 | 27.15 |

BKJD means BJD(TDB) − 2454833. The lens duration spans external
contacts in the inverted-transit model. Component medians need not sum
to the median total. The individual contributions of lensing and WD
occultation are model predictions. Neither has been measured separately.
The inclination sign remains ambiguous for all three.

## What supports each candidate?

**KIC 7190639.** Fitting the shared profile separately at the three
epochs gives 844 ± 89, 795 ± 90 and 785 ± 95 ppm with the representative
noise model. Q15 has a short trailing baseline. Removing it gives a
period of 611.5965 d, a shift of about 0.011 d. The blind survey clock
of 611.5416 d used a fixed-width search template. The current
ephemeris uses the physical shape and the individual exposure times.
The photometry strongly supports a repeat. The period tension with
Gaia and the uncertain velocity amplitude remain material.
[Individual events](primary.csv) · [Timing sensitivity](timing_7190639.csv)

**KIC 5015667.** The single pulse agrees well with the astrometric
prediction and the AL agreement persists after removing scan groups.
The centroid result depends on the reference. A [trapezoid](../5015667/shapes.csv)
also fit the shape well in the original search. The possible Q13 dip
falls during a marked increase in particle flags, and its position
is poorly constrained. A second optical pulse or independent RVs
would be particularly useful.

**KIC 4751561.** This is the Q9 event discussed in
[Griest et al. 2014, Table 2 and Figure 5](https://iopscience.iop.org/article/10.1088/0004-637X/786/2/158/pdf#page=9).
The [earlier motion test](../pilot/README.md#rechecking-the-moving-object-label)
disfavoured the suggested track. A stationary blend remains possible.
The nearest Gaia neighbour is about 5″ away. The field estimate of the
Q9 SAP target fraction at the event is 0.731, compared with 0.762
at mid-quarter and a header value of 0.505. Before the eclipse update
the field estimate gives a median mass of 0.646 M☉. An unscaled PDCSAP
fit gives 0.683 M☉. The pilot reweighting to the header prior has only
158 effective weights. A [direct refit](crowding.csv) with this prior
gives 0.672 [0.603, 0.748] M☉. Its median primary radius moves from
1.096 to 1.013 R☉. The largest split statistic among the reported
ensemble means is 1.014 for the impact parameter.
[Quarterly dilution](dilution.csv) · [Sensitivity](sensitivity.csv)

## Pixel tests

We adapted [Kawahara et al. 2026, Figure 1](https://arxiv.org/pdf/2612.16695#page=3)
to irregular Kepler stamps. At each pulse we fitted a positive Kepler
pixel response function (PRF) plus a plane to the in-minus-adjacent-out
image and to the pulse-masked quarter mean. The detector model uses the
position-interpolated PRF on the pixels actually downloaded. The field
comparison registers the Gaia scene, fits the target and neighbours,
and projects out linear drift and pointing terms. Proper motion is
propagated to the pulse epoch. The 2MASS J image supplies field context.

**None of the five windows passes the original continuity test** on
quality-zero cadences. The adapted test requires 80% coverage per
segment and permits intervals up to 3.2 cadences. Q15 uses a shortened
right segment in the data and controls. The reference experiment injects
67 signals into the same quarter. A second calibration shifts the actual
cadence pattern, retaining at least 85% of the observed points in each
segment, at 1,023 placements. The table reports the radius about the
mock median, the 95th percentile and the upper-tail rank including the
observed event. Overlapping placements are correlated. These ranks
measure localization under the injection model.

| Visit | Reference, 67 trials | Registered field, 1,023 trials | Field without plane, rank |
| --- | ---: | ---: | ---: |
| 5015667 Q8 | 0.339″ / 0.313″, 4.4% | 0.215″ / 0.266″, 11.2% | 5.5% |
| 4751561 Q9 | 0.649″ / 0.290″, 2.9% | 0.311″ / 0.283″, 3.5% | 5.8% |
| 7190639 Q2 | 1.76″ / 2.97″, 44.1% | 0.300″ / 1.323″, 52.8% | 34.7% |
| 7190639 Q8 | 0.30″ / 0.85″, 45.6% | 0.096″ / 0.303″, 61.6% | 64.8% |
| 7190639 Q15 | 1.63″ / 2.60″, 25.0% | 0.480″ / 1.154″, 28.8% | 28.4% |

[Reference fits](pixels.csv) · [Individual injections](injections.csv)
· [Matched masks](aligned.csv) · [Same-output light curves](channel.csv)

Replacing the survey template with the [joint pulse shape](fitted_masks.csv)
while retaining the original masks gives field ranks of 12.0%, 3.8%,
38.9%, 41.7% and 44.7% in the same order. The Q9 rank rises to 6.6%
when the background plane is removed. The fitted profiles preserve the
distinction between the two single pulses. On page 3 of the PDF the
offset is the direct separation of the two fits. Page 2 and the table
use the separation from the injection median.

## Astrometric and velocity tests

We used the [Gaia epoch AL CCD measurements](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_astrometry/ssec_dm_epoch_astrometry.html)
marked for AGIS, including partial field transits. The observation model
includes parallax, a colour term, a bias uncertainty of 0.02 mas, position,
proper motion, independent jitter and a shared error per transit. Position
and motion are integrated with broad priors. The Gaia catalog orbit is
used to select the local mode. Its likelihood is never multiplied into
the epoch fit.

The [AL-only fits](al.csv) measure twice the log-likelihood loss when
forcing an edge-on orbit at the pulse time. The repeat fit also fixes the
Kepler period. The trial with a 0.10 mas common-error floor tests the
effect of additional correlated noise. The costs have different constraint
counts and no conversion to a discovery significance is warranted.

| Quantity | 5015667 | 4751561 | 7190639 |
| --- | ---: | ---: | ---: |
| Free AL period, d | 1028.40 | 1152.07 | 620.24 |
| Period range at Δ(−2 ln L) = 1, d | 1010.15–1046.57 | 1133.83–1171.43 | 616.78–623.69 |
| Free foreground, BKJD | 762.73 | 939.31 | 153.69 |
| Edge-on alone | 0.02 | 6.10 | 0.17 |
| Edge-on and timed, free period | 0.04 | 7.66 | 2.19 |
| Full timing cost | 0.04 | 7.66 | 8.89 |
| Range after omitting one scan group | 0.00–1.20 | 6.28–10.25 | 5.18–10.67 |
| With 0.10 mas floor | 0.04 | 4.95 | 1.31 |

For 7190639, [profiling only the period](al_period.csv) gives a cost
of 6.23 at 611.5855 d even with phase and inclination free. The free
period ranges from 617.90 to 621.45 d across 55 group omissions.
The 0.10 mas stress test broadens its unit-cost range to 611.53–629.66 d.
This floor is much larger than the best-fitting 0.028 mas shared error.
For 4751561 most of the joint cost comes from inclination. Omitting
the two transits near BKJD 2189.1 moves the free period to 1219.62 d
while the preferred inclination stays at 96.3°. For 5015667 the
free periods span 1022.70–1037.70 d under the same test.

For the two single-pulse stars, [Gaia epoch spectra](https://gea.esac.esa.int/archive/documentation/GDR4/Data_processing/chap_cu6spe/sec_cu6spe_intro/ssec_cu6spe_epochdataprod.html)
supply a weak template likelihood from 47 and 34 usable spectra,
respectively. We fit a common positive Ca II triplet
depth with quadratic continua per line and transit. Off-line shifts
beyond 350 km/s estimate a variance inflation. We integrate over depth
0–1.2 and systemic velocity −300 to +300 km/s in 2 km/s steps. The
template model is approximate. KIC 4751561 also has one LAMOST DR12
measurement at −69.73 ± 6.12 km/s. The [ground checks](../spectroscopy.csv)
identify duplicate releases. We add a 5 km/s ground zero-point uncertainty
in quadrature. Removing the spectrum information changes the inference
little. The predictive log ratios against constant velocity are −0.26
and −0.04. No time-resolved RV curve has been measured for either star.

KIC 7190639 uses 29 valid Gaia RVs and one LAMOST measurement
at +42.6 ± 3.9 km/s. Its [direct Gaia amplitude](../velocity_checks.csv)
at the earlier independent clock is +4.86 ± 2.74 km/s. Averaging
over the new Kepler and AL prediction, the direct RV log ratio is +0.52
against a constant and +12.69 against reversed motion. Removing one
outlier-marked valid point reduces the former to +0.09.

An alternative analysis of 45 spectra gives a signed K of 8.13
[5.66, 10.60] km/s, and 36 spectra without deblended CCDs and with
at least two combined CCDs give 7.74 [5.10, 10.37] km/s. The fixed
clock comes from the earlier Kepler and Gaia astrometric solution.
Of 16,384 observed or reassigned group alignments, 77 scored at least
as well as the observed one, or 240 for the stricter spectra. These
descriptive ranks assume exchangeable groups and omit survey selection.

The apparent agreement is fragile. Matching by transit ID, the 28
spectra with valid RVs give 5.86 [3.17, 8.53] km/s. The other 17 give
15.03 [9.94, 20.00] km/s. Fifteen carry [RV outlier-risk bit 9 and
two carry missing-RV bit 11](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_spectroscopy/ssec_dm_rvs_epoch_parameters_single.html).
Individual lines also disagree. SLB3 (KIC 12254688) yields 10.27
[8.88, 11.66] km/s against an expectation of 10.26. The spectral
and official velocities share observations. They enter separate fits.

[Template tests](rvs.csv) · [Subsets and lines](rv_checks.csv)
· [Phase coadds](coadds.csv) · [Prediction tests](velocity_ratios.csv)

## Common physical model

One Keplerian orbit describes both stars at their own light-travel delays.
At inferior conjunction the leading lensing term is twice the loss for a
disk of Einstein radius on the primary, with the actual WD silhouette
subtracted. We use quadratic limb darkening with triangular sampling,
seven-point integration over each long cadence and a separate check with
both lensed images. The apparent G-band photocentre uses the predicted
light of both stars. We use thick-H CO-core Bédard radii, Warwick DA
spectra, a blackbody primary and photon-weighted Kepler and Gaia G
passbands. The temperature scale depends on these choices.

The local period prior spans ±18% about the survey seed. We use a uniform
disk in (e cos ω, e sin ω) out to e = 0.57, an isotropic orientation
restricted to a foreground crossing and both signs of cos i. WD mass is
uniform over 0.40–1.30 M☉ and WD temperature is log-uniform over
3,000–40,000 K. The Gaia primary priors have independent widths of 15%
on FLAME mass and radius and 200 K on temperature. Their underlying
systematics can be correlated. The primary amplitude scale has a Gaussian
prior of 0.7314 ± 0.065 for KIC 4751561 and 1 ± 0.03 otherwise, truncated
at unity. [Priors and bounds](../../joint/model.py) · [Responses](../../joint/measurements.py)

The primary windows span ±2.5 d with quality zero. We integrate out
quadratic baselines and fit white noise and an exponential covariance.
For each sample the two conjunctions, their speeds, impact parameters,
WD radius, fluxes, primary velocity and AL motion are linked. We evaluate
the likelihood in stages on the same orbits. The direct velocities for
KIC 7190639 enter the main chain. For the single pulses we apply the
velocity likelihood during the joint update, including the ground
velocity where available. No observation enters twice.

## Does the WD disappear behind the star?

**No convincing secondary eclipse is established.** We kept 38,807,
38,700 and 59,635 quality-zero PDCSAP samples outside the primary windows
in disjoint blocks of roughly eight days. Each quarter uses a fixed noise
model estimated under the no-eclipse hypothesis. For a positive WD
eclipse depth d, occulted fraction h including the aperture response,
residual flux y and marginalized precision Q, the log likelihood ratio
is −d hᵀQy − d² hᵀQh/2. The uniform WD occultation is integrated with
32 exposure steps. Gaps contribute zero to this ratio in log space. We
average the likelihood ratios over the allowed geometries and fluxes.
A sign reversal checks the response to brightenings.

| Rear conjunction test | 5015667 | 4751561 | 7190639 |
| --- | ---: | ---: | ---: |
| Log ratio for WD eclipse | +0.124 | −0.694 | −0.154 |
| Log ratio with sign reversed | −0.569 | −0.712 | −0.196 |
| At least one eclipse ≥70% sampled, before update | 66.5% | 90.6% | 99.96% |
| Same probability after update | 32.0% | 84.1% | 99.97% |
| Predicted undiluted full depth, median ppm | 653 | 120 | 86 |
| Depth at 95% if ≥70% sampled, ppm | 899 | 605 | 292 |
| WD temperature at 95% if ≥70% sampled, K | 9,872 | 9,424 | 16,056 |
| WD temperature at 95% including gaps, K | 23,986 | 15,327 | 16,056 |

Coverage uses the sampled occultation integral relative to the
centre-to-limb chord duration. The temperature quantiles use the full
weighted sample. [Compact percentiles](posterior.csv) differ slightly
through resampling. A prior uniform in temperature raises the respective
medians from 8,317, 5,704 and 8,613 K to 9,441, 7,288 and 10,921 K.
The quoted depth limits are conditional on the WD and coverage model.
[Coverage](coverage.csv) · [Noise variants](rear_checks.csv) · [Quarter fits](noise.csv)

The following times were selected after inspecting the light curves.
Their local depth-to-error ratios exclude the timing search penalty.

* **5015667 Q13, BKJD 1232.14.** A local ±3 d fit gives 796 ± 189 ppm.
  Among 216 stars on the same output the mean fraction carrying
  [quality bits 128 or 8192](https://archive.stsci.edu/kepler/manuals/KDMC-10008-003-Archive_Manual.pdf#page=18)
  rose to 50.8% during the dip, compared with a typical 4.2%. This
  coincides in date with the [17 May 2012 solar event](https://cdaw.gsfc.nasa.gov/publications/gopal/gopal2013ApJL.pdf#page=4).
  The coincidence alone cannot establish the cause of this dip.
  In the signed difference image the target score is 2.0 and another
  source scores 4.3. Excluding cadences where ≥25% of controls carry
  the flags reduces the posterior weight within 0.3 d of this time from
  51.5% to 0.53%. The log ratio falls to −0.59 and the mass median is
  0.565 M☉. The SAP check produces extreme scores of both signs with
  only about four effective weight groups.
* **4751561 Q4 and Q17.** A local score of 4.27 at BKJD 422.02 is
  accompanied by only 1.42 at 1578.42 for one possible pairing.
* **7190639 Q6 and Q12.** The local score at BKJD 549.34 is 3.21.
  Around the predicted repeat at 1160.926 the stamp contains only
  four in-window points and lacks the trailing comparison interval.

[Local dip tests](dips.csv) · [Negative difference images](dip_pixels.csv)
· [Detector controls](channel.csv) · [Alternative time masks](noise_quiet.csv)

## Independent photometry

The [TESS Sector 14](tess.csv) measurement at the predicted KIC 7190639
phase gives +1,586 ± 833 ppm in QLP and +979 ± 378 ppm in its small
aperture. The projected PRF extraction gives +545 ± 1,210 ppm.
The scatter comes from off-time placements. All three reductions use the
same sector and give only tentative support. The S81 prediction falls
off the active silicon. None of the 96 [Gaia G visits](gaia_g.csv)
samples a primary for this object in the retained draws.

The [GALEX Kepler catalog](https://iopscience.iop.org/article/10.1088/0004-637X/813/2/100)
provides a separate [NUV check](uv.csv). We allow the WD alone to emit
the entire measured flux plus three flux errors. With CCM89 extinction
and Aᵥ approximated by Gaia A₀, the median threshold is about 19,900 K
for KIC 5015667. Its catalog S/N is only 2.68. With zero or twice that
extinction the threshold is about 16,300 or 24,400 K. KIC 7190639
reaches the grid ceiling of 40,000 K without a useful constraint.
The source 4.60″ from KIC 4751561 is assigned to KIC 4751556 and was
excluded. UV and TESS data were held out of the joint posterior.

## Where new observations would help

These are barycentric TDB calendar times. Conversion to observatory UTC
requires the observatory position. The ranges refer to the **centre**
of each event. For KIC 7190639 allow roughly 13.6 h on each side and
additional time for both baselines. Omitting Q15 shifts the predicted
centre to 22:50 TDB. The next predicted rear conjunction is 2 April
2027 with a 68% interval from 30 March to 6 April.

| KIC | Next model foreground centre | Central 68% | First RV epoch | Change by 5 May 2028, km/s |
| --- | --- | --- | --- | ---: |
| 5015667 | 1 Jan 2028 | 18 Oct 2027 – 17 Feb 2028 | 1 May 2027 | −13.05 [−14.93, −11.10] |
| 4751561 | 17 Jun 2027 | 10 Apr – 22 Aug 2027 | 1 May 2027 | −11.52 [−14.24, −7.95] |
| 7190639 | 9 Dec 2027 20:05 | 18:34 – 21:28 TDB | 1 Jul 2027 | −16.15 [−16.87, −15.46] |

The paired RV changes cancel a constant systemic velocity. They are
computed draw by draw and exclude instrument offsets and measurement
noise. A few spectra at separated phases on a common velocity scale
would test all three orbits. The single-pulse predictions span months.
For 5015667 the [particle-screened forecast](windows_quiet.csv) moves
the median to **27 November 2027** and broadens the 68% interval to
14 September 2027 – 6 March 2028. The [corresponding RV change](rv_forecast_quiet.csv)
is still −13.38 [−15.34, −10.86] km/s. Spectroscopy is the more
robust first test for this object.

[All windows](windows.csv) · [More RV dates](rv_forecast.csv)
· [Q15 and aperture tests](timing_7190639.csv)

## Numerical reliability

Four independently seeded ensembles of 80 walkers per star ran for
12,000 burn-in and 180,000 production steps each. Keeping every 180th
step yields 320,000 states per star. Maximum rank-normalized split
statistics across walkers are 1.0051, 1.0023 and 1.0067. Walkers interact.
The corresponding maxima for the independent ensemble time series of
walker means are 1.0107, 1.0071 and 1.0045. The largest is for the
white-noise term of 5015667. [Mixing](mixing.csv)

To resolve narrow eclipse peaks, seven additional conditional proposals
accompany each state. Within each group the probabilities are proportional
to the original density divided by the proposal density. The group
carries one unit of weight before the supplementary likelihoods.
The [proposal centres](../../joint/refine.py) serve only for integration.
Final grouped Kish sizes are 4,084, 17,689 and 35,754. Block estimates
of effective sample size for the WD mass mean are about 2,651, 6,960
and 18,178. The published archives each contain 8,192 correlated draws.
[Ensembles and Monte Carlo errors](ensembles.csv)

* [Independent calculations](numerics.csv) agree within 1.60 ppm for
  the primary approximation, 0.0083 in its log likelihood, and
  0.000001 in the AL and correlated-noise log likelihoods. The
  [rear check](rear_numerics.csv) uses a separate conjunction root
  and 96-point integration. The maximum log-likelihood difference
  in this test is 0.00121.
* [Two-image lensing](two_image.csv) integrates the limb-darkened source
  and masks each image at the opaque WD. For 2,048 samples per object
  the median maximum differences per light curve are 239, 147 and
  25 ppm. Reweighting changes the mean WD masses by +0.0021, +0.0038
  and +0.0003 M☉. This is a sensitivity check. The reported joint
  tables retain the inverted-transit approximation.

[Protocol](../../joint/README.md) · [Input identities](provenance.json)
· [Commands and archive format](reproduce.md)
· [Frozen follow-up](../../mceg/joint-release.json)
