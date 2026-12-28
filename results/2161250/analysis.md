# KIC 2161250 · One Kepler pulse and a Gaia orbit

**Keep KIC 2161250 as an unconfirmed self-lensing candidate.** The
Q8 excess favors the target over the closest cataloged star. The Gaia
positions allow conjunction on the observed date. An isolated dip in Q14
and the Gaia Ca II spectra give limited additional information. A new
measurement of the change in radial velocity would be the most useful test.

[Two-page diagnostic PDF](diagnostics.pdf) · [Survey fit](../rescan/lens.png) ·
[Reproduction](../../kic2161250/README.md) · [MCEG study](../../mceg/studies/kic2161250.yaml)

## Which targets were already included?

All four stars were in the initial [orbit census](../coverage.csv).
Only KIC 2161250 was missing from our
[v0.0.1 candidate list](https://github.com/HajimeKawahara/GaiaKeplerSLB/blob/dcc4e6d80c0df994df1d59607a32c9c7a9cc57fc/.github/README.md#self-lensing-candidates-slcs).
None belongs to the five original positive controls.

| KIC | Kepler events | v0.0.1 status | Period (d) | Fitted peak (ppm) | Disk average (ppm) |
| --- | --- | --- | ---: | ---: | ---: |
| [5015667](../joint/5015667.png) | Q8 | Primary search | 1030.8 | 4957 | 4559 |
| [2161250](../rescan/lens.png) | Q8 | Below threshold | 1239.2 | 1812 | 1561 |
| [7190639](../joint/7190639.png) | Q2, Q8, partial Q15 | Repeat search | 611.5856 | 798 | 713 |
| [4751561](../joint/4751561.png) | Q9 | Relaxed search | 1172.3 | 4519 | 4732 |

[Comparison table with intervals](comparison.csv). The three previously
selected stars retain their [published fits](../joint/README.md).
[Sychev, Table 1](https://zenodo.org/records/25673438/files/kepler-self-lensing-gaia-dr4_note.pdf#page=3)
reports all three single pulses. The same paper mentions the earlier
[candidate KIC 7190639](https://skydex.org/tess-gaia-dr4-double-self-lensing-candidates).
Its [98.1 d KOI flag](../koi6157/README.md) refers to a different signal.
The Q9 event on KIC 4751561 also has an earlier
[moving-object interpretation](../pilot/README.md#rechecking-the-moving-object-label).
Our recovery of KIC 2161250 is retrospective.

The [original search](README.md) covered Q4–Q17 on KIC 2161250.
The Q8 score of 4.303 missed the threshold of 5. The contact search
[recovered the pulse](../rescan/README.md#kic-2161250-in-detail).
Its joint center is BKJD **797.48108 [797.46717, 797.49381]**,
4.44 minutes after the [SkyDex time](https://github.com/macrogrants/skydex/blob/a2890e8f9e26535dd69980490b1697148a6330c4/findings/code/kic-9632829-self-lensing-binaries/catalog.csv#L4)
of 797.478. BKJD is BJD(TDB) − 2454833. The duration is 25.86
[25.12, 26.88] h. Brackets give the 16th and 84th percentiles unless
stated otherwise.

To compare heights we evaluated the large-source disk average
$(2R_E^2-R_2^2)/R_1^2$ at conjunction for every stored draw.
This gives **1561 [1392, 1734] ppm** for KIC 2161250, consistent
with Sychev's 1620 ± 120 ppm. The fitted peak includes limb darkening,
impact parameter, dilution and finite exposure. Both studies use the
same Kepler measurements.

## Where did the light come from?

![Q8 and Q14 photometry, two-source image tests, orbit stability, simulated eclipse searches and spectral profiles](evidence.png)

The dots in A and B are PDCSAP measurements after fitting the local
baseline. Dark points are three-hour means. A shows a representative draw
of the physical fit. B uses a local box at the selected time and duration.
The search in F lets both vary. Green outlines in C mark the two
aperture pixels. The dotted lines in G and H show predictions made
without the Ca II spectra.

**Two-source test.** The closest Gaia DR4 neighbor,
`2051797656462542336`, is 1.107 arcsec away and 4.81 G magnitudes fainter
than `2051797656466491520`. Its low-significance parallax cannot establish
association. We registered the Gaia field on the Kepler stamp, projected
out local trends, pointing and a spatial plane, and fitted both PRFs
with unrestricted signed amplitudes. Both templates integrate to unity
over the aperture. This lets the other source vary freely when testing
either coefficient.

| Source | Q8 contribution (ppm) | Empirical 95% interval (ppm) |
| --- | ---: | ---: |
| Target | 1791 | 985 to 2624 |
| Neighbor | 320 | −367 to 968 |

The neighbor alone would have to brighten by roughly 16% to reproduce
the nominal pulse, assuming its Kepler contrast follows G. The
[2,115 control windows](pixel_controls.csv) follow the Q8 cadence pattern,
allowing up to 15% missing data in each segment. We subtracted the
control median and inverted the central 95% of the control noise.
No control exceeded the target coefficient. These windows overlap and
occupy 19 time blocks, so their rank has no independent-trial interpretation.
The [original centroid experiment](../rescan/lens_aligned.csv) gives a
0.265 arcsec offset and a 0.794 arcsec 95th percentile for target injections
using the fitted profile.

**One pixel matters.** The target interval stays positive for both PRF
interpolations, a quadratic baseline, removal of the plane and ±0.03 pixel
registration shifts along the source separation. In 19 of 20 single-pixel
omissions it also stays positive. Omitting column 2, row 2 gives
995 [−838, 2419] ppm at 95% and 196 controls reach that amplitude.
An unresolved blend remains possible. [Difference pixels](difference.csv) ·
[All fits](two_sources.csv) · [Gaia association](association.csv)

## What does Gaia establish?

**Astrometry.** We optimized the [CCD likelihood](astrometry.csv) for
844 along-scan measurements in 98 transits, including both noise terms.
The dark photocenter fits use a fixed reference primary mass and a free
angular amplitude parametrized by a companion mass. This parameter
alone cannot establish the nature of the companion.

| Constraint | Period (d) | Extra −2 ln L |
| --- | ---: | ---: |
| Free orbit | 1218.57 | 0 |
| Edge-on | 1218.71 | 0.18 |
| Edge-on and Q8 conjunction | 1235.86 | 0.58 |
| As above with Sychev period fixed | 1222.00 | 1.01 |
| Position, proper motion and parallax only | — | 99.60 |

The free fit has inclination 88.21° and conjunction near BKJD 854.92.
Allowing eccentricity and period to adjust accommodates the Q8 pulse
57 days earlier. The Q8 cost falls to 0.38 with a 0.1 mas additional
transit noise floor. Removing each of 56 groups separated by gaps
longer than two days gives 1225.01–1244.68 d with the Q8 constraint.
The [earlier shifted-time test](../rescan/README.md) found two other
epochs with a smaller penalty. The orbit supports a binary. The timing
alone does not establish the origin of the brightening.

**Radial velocities.** No single-transit RV is valid in the 53 archive
records. The catalog value −38.05 ± 8.27 km/s summarizes overlapping
data. We did not enter it as an independent observation. The
[ground checks](ground.csv) found no matching LAMOST DR11/12, APOGEE
DR17 or RAVE DR6 visit within 8 arcsec. The closest
[SDSS DR19 MOS target](https://www.sdss.org/dr19/tutorials/sql/) is
24.8 arcsec away. The [DESI DR1 overlap table](https://data.desi.lbl.gov/public/dr1/spectro/redux/iron/healpix/README-tilepix)
has no entry for the relevant nested NSIDE 64 pixel, 14578.

We fixed the orbit from Kepler and Gaia astrometry before using the
Ca II triplet. Its predicted semi-amplitude is 6.48 km/s. We integrated
over a common line depth and velocity zero point. The strict subset
requires at least two combined CCDs and zero deblended CCDs.

| Spectra | Δ ln L vs constant | Signed K (km/s) | Phase shifts matching or beating prediction |
| --- | ---: | ---: | ---: |
| All 52 | +1.70 | 20.3 [13.5, 27.1] | 28 / 256 |
| Strict 32 | +0.31 | 18.9 [−25.8, 56.8] | 58 / 256 |
| Remaining 20 | +0.77 | 20.2 [7.0, 36.2] | 6 / 256 |

The signed fit uses a uniform range of ±100 km/s. The strict interval
changes to [−14.9, 26.9] km/s at ±35 km/s. Permuting two-day group
assignments gives 37/16,384 and 880/16,384 as strong as the prediction
for all and strict spectra respectively. This permutation destroys
time structure. The phase shifts preserve a smooth orbit and are
correlated. The excess amplitude, sensitivity to spectrum selection
and broad phase support argue against a secure RV detection.
[Line tests](ca_tests.csv) · [Coadds](ca_bins.csv) ·
[Amplitude](signed_amplitude.csv) · [Phase](phase.csv) ·
[Prior ranges](spectral_checks.csv)

## Is the Q14 dip an eclipse?

In the [fixed local test](../rescan/lens_dips.csv) the PDCSAP dip at
BKJD 1324.10 is 984 ± 236 ppm for a 1.22 d box and a ±3 d baseline.
We then scanned BKJD 1150–1530 in 0.02 d steps, covering the central
99% of the predicted secondary times before using these dips. We tested
0.75–1.50 d boxes in 0.05 d steps with exposure integration and over
80% coverage. Of 244,223 accepted trials the deepest standardized dip
is at **1324.14**, width **1.25 d**, depth **1133 ± 230 ppm** and local
score **4.92**. The next distinct maximum is near 1399.48.

For every simulated search we drew a new correlated Gaussian realization
using the same block precision, data gaps and fitted quarter noise
as in the eclipse likelihood. Each realization was searched over the
same grid. The threshold is the best dip in that reduction.

| Reduction | Strongest dip (BKJD) | Score | Simulated searches reaching it |
| --- | ---: | ---: | ---: |
| Standard PDCSAP | 1324.14 | 4.92 | 623/16,384 (3.8%) |
| Additional quality flags admitted | 1324.16 | 4.68 | 498/4096 (12.2%) |
| Five-day baseline blocks | 1324.14 | 4.94 | 135/4096 (3.3%) |
| PDCSAP with gap edges removed | 1324.14 | 4.79 | 195/4096 (4.8%) |
| SAP with gap edges removed | 1324.02 | 4.53 | 769/4096 (18.8%) |

The standard rate reaches 7.2% if either sign counts. These are
conditional search frequencies for one star with fixed noise parameters.
They omit uncertainties in the noise model, non-Gaussian systematics,
choices made after inspection and selection across stars. The reductions
share observations. The [eclipse likelihood](../rescan/lens_rear.csv)
averaged over physical orbits gains only 0.45 in log likelihood.
After trimming SAP gap edges the gain is 0.06. The
[dip images](../rescan/lens_dip_pixels.csv) do not securely identify
the source. We retain Q14 as a possible secondary and carry the
no-eclipse solution through the forecasts.
[Scan results](eclipse_scan.csv) · [Simulated maxima](eclipse_null.csv)

## How much of the companion estimate comes from the priors?

![Mass versus radius, stellar assumptions, pulse timing and predicted RV change](forecast.png)

The **survey model** fits the Q8 pulse and Gaia CCD measurements, then
adds the Ca II likelihood and Kepler secondary photometry on the same
orbit. It adopts 15% Gaussian width on the primary mass and radius,
Gaia temperature with 200 K uncertainty, a thick-hydrogen CO-core white
dwarf (WD) from 0.4 to 1.3 solar masses, and a local orbital mode.
The posterior in the [original fit](../rescan/lens_posterior.csv)
includes the coherent secondary model. Its mass estimate is conditional
on that WD family.

For the **MIST model**, we removed both Gaussian primary mass and radius
priors. We interpolated [MIST](https://doi.org/10.3847/0004-637X/823/2/102)
in log age, initial metallicity and [equivalent evolutionary point](https://arxiv.org/abs/1601.05144)
(202–600). We used flat age from 0.01 to 13.8 Gyr, flat initial [Fe/H]
from −1.25 to 0.50 and an initial mass density proportional to
$M^{-2.35}$ with the mass derivative along each isochrone.
The Gaia XP constraints were 5888 ± 200 K and [M/H] 0.20 ± 0.25 as
a proxy for surface [Fe/H]. We used the AAA 2MASS match 0.097 arcsec
away, Ks = 13.871 ± 0.058 mag, with a widened 0.09 mag uncertainty.
We approximated Aᵥ by A₀ = 0.364 and adopted
[Aₖₛ ≃ 0.043 mag](https://articles.adsabs.harvard.edu/pdf/1989ApJ...345..245C#page=1).
The orbit and infrared prediction share a single fitted parallax.

For the **dark companion** we retained MIST, allowed independent companion
mass from 0.05 to 2 solar masses and radius from 0 to 0.12 solar radii
with uniform priors, and set both companion fluxes to zero. This removes
the WD radius relation and any requirement that a secondary be present.
Reweighting by radius gives the uniform projected-area alternative.
All fits assume the Q8 brightening is a lens crossing the target.

| Model | Period (d) | Companion mass (M☉) | Radius (R☉) | RV semi-amplitude (km/s) |
| --- | ---: | ---: | ---: | ---: |
| Survey WD | 1239.2 | 0.506 [0.449, 0.572] | 0.0145 | 6.79 |
| Survey WD, omit eclipse | 1235.2 | 0.490 [0.438, 0.555] | 0.0147 | 6.65 |
| MIST + WD | 1239.0 | 0.497 [0.445, 0.560] | 0.0147 | 6.70 |
| MIST + WD, omit eclipse | 1233.8 | 0.480 [0.433, 0.543] | 0.0149 | 6.57 |
| Dark, uniform radius | 1234.3 | 0.471 [0.414, 0.538] | 0.0122 | 6.47 |
| Dark, uniform area | 1233.9 | 0.479 [0.421, 0.547] | 0.0199 | 6.55 |

**A compact companion is favored if the brightening is self-lensing.**
With a free radius the one-sided 95% upper bound is 0.0318 R☉, rising
to 0.0376 R☉ for uniform area. With uniform radius, 10.4% of draws
fall below the WD grid's lower mass edge. The pulse constrains a
combination of lensing and occulting area. It does not resolve the
WD radius directly. The narrow blue and green bands in A reflect the
adopted mass–radius relation. In B the thick and thin intervals contain
68% and 95% of the draws.

The [MIST primary](stellar.csv) has mass 1.329 [1.229, 1.405] M☉,
radius 1.742 [1.638, 1.840] R☉ and apparent age 3.6 [2.8, 5.0] Gyr.
The held-out J and H predictions are 14.29 and 13.97 mag compared
with 14.23 and 13.88 mag observed. Shifting Ks by ±0.10 mag gives
median WD masses of 0.486–0.508 M☉. Requiring the cooling time to
fit inside the apparent primary age gives 0.499 M☉. Binary evolution
can change the apparent age of the visible star.

The [GCK ultraviolet catalog](https://doi.org/10.1088/0004-637X/813/2/100)
has a source 0.48 arcsec away, J19264047+3731338, NUV = 21.747 ± 0.137.
Its KIC field is blank. If the system is included in that unresolved
flux, assigning the entire flux plus three errors to the WD gives a
bright limit of 21.399 AB mag. Only 33/8192 survey draws exceed it at
the nominal extinction, or 279/8192 at zero extinction. This is a weak
[consistency test](ultraviolet.csv). The UV flux did not enter the fit.

**Numerical checks.** For 2048 draws per model we integrated the two
images of the extended source and the occulting disk, then reweighted
the Q8 likelihood. Mean mass changes were +0.0016 M☉ for the
[survey model](two_image.csv), +0.0007 for MIST + WD and +0.0001
for the [dark model](integrals.csv). The free-radius 95% limit in this
subset moves from 0.0315 to 0.0311 R☉. A separate
[eclipse integral](eclipse_accuracy.csv) changes each evaluated log
likelihood by less than 0.0005.

Each new fit retained 320,000 states across four independent ensembles
before likelihood updates. The largest split statistic across walkers
was 1.007. The maximum across ensemble means was 1.013. For MIST + WD
the four final weight shares are 24.3–25.4%. The grouped effective
sample size from the weights is 2762 and the block estimate for the
mass is 1715, with Monte Carlo error 0.0014 M☉ in the mean.
[Mixing for MIST](mist_mixing.csv) · [Dark fit](dark_mixing.csv) ·
[Precision](mist_precision.csv) · [Model weights](methods.csv) ·
[All intervals](parameters.csv) · [MIST draws](mist.npz) · [Dark draws](dark.npz)

## A practical observing test

**Obtain repeated velocities with one spectrograph near May 2027 and
September 2028.** The same instrument removes a constant velocity zero
point in the difference. An intermediate visit near May 2028 would
check the direction of the trend. Each row below uses the second epoch
minus the first. The intervals describe the orbit and exclude future
measurement noise.

| Model | ΔRV in September 2028 relative to May 2027 (km/s) | Fraction below −8 km/s |
| --- | ---: | ---: |
| Survey WD | −12.23 [−14.03, −10.22] | 95.9% |
| Survey WD, omit eclipse | −11.36 [−13.19, −9.02] | 90.5% |
| MIST + WD | −12.13 [−13.78, −10.24] | 96.0% |
| MIST + WD, omit eclipse | −11.27 [−13.00, −9.13] | 91.7% |
| Dark, uniform radius | −10.97 [−12.81, −8.74] | 89.5% |

Within the survey WD fit the Q14 mode, defined by a rear conjunction
within 0.3 d of BKJD 1324.10, carries about half the weight. That
fraction is conditional on the eclipse model. It is not a probability
that the dip is astrophysical. This subset predicts a median RV change
of −12.87 km/s, and the remaining draws give −11.53 km/s. Both permit
a useful test even if the secondary remains unresolved.

The next predicted pulse is cycle 5 after Q8. The survey median is
**24 February 2028 TDB**, with the central 68% spanning **1 December
2027 to 26 April 2028**. MIST + WD gives 23 February. A free dark
radius gives 31 January with the central interval spanning 20 October
2027 to 18 May 2028. [Sychev's forecast](https://zenodo.org/records/25673438/files/kepler-self-lensing-gaia-dr4_note.pdf#page=4)
of 3 December 2027 ± 79 d overlaps the survey interval.
The [existing TESS exposures](../rescan/lens_tess.csv)
cover at least 70% of a pulse for only 8.0% of survey draws.

[Timing intervals](windows.csv) and [RV summaries](parameters.csv) use
131,072 stratified samples. The [monthly schedule](schedule.csv)
uses 8192 samples and gives the geometric solar elongation at month
start, fraction of pulse centers in the month and RV quantiles relative
to 1 May 2027. Sampling accounts for small differences from the
[earlier timing table](../rescan/lens_windows.csv). A new pulse at
the expected phase would directly test recurrence. An RV change would
test the binary orbit, leaving the origin of a single brightening
as a separate question.
