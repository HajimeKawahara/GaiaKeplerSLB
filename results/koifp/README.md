# Self-lensing search on Kepler false-positive hosts

**No additional high-priority self-lensing binary emerged from this screen.**
The strongest pulse shapes at archived periods in the current FP sample
belong to the previously reported candidate **KIC 7190639** and the established
**KOI-3278**. Including historical FP hosts also recovers **KIC 12254688**.
Several isolated events remain unresolved. The search does not set an
upper limit on the number of missed systems.

**[Why KIC 2161250 was missed](../2161250/README.md)** ·
[Object decisions](review.csv) · [Reproduction and cuts](../../koifp/README.md) ·
[MCEG study](../../mceg/studies/koifp.yaml)

![Comparison of the recovered signals in SAP and PDCSAP](signals.png)

The shaded intervals show the fitted width. The first row contains current FP
hosts. KIC 9632829 is an external comparison from
[Sychev's independent report](https://doi.org/10.5281/zenodo.25673438).
A Kepler object of interest (KOI) disposition applies to one signal.
The same star can have a brightening at a different period or orbital phase.

## What was searched

The [NASA cumulative KOI table](https://exoplanetarchive.ipac.caltech.edu/docs/API_kepcandidate_columns.html)
contained 9,564 rows. We selected the 4,839 with archive disposition
`FALSE POSITIVE`, then checked seven earlier KOI releases for additional hosts.
We used public Kepler long-cadence photometry through Q17. All 5,190
light-curve packages in the first three rows below passed the archive
checksums. These are disjoint groups.

| Group | Stars | Usable quarters | Good cadences | Archive period records | Isolated events | Image passes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Current FP hosts | 4,713 | 72,353 | 242,222,733 | 29,132 | 179 | 15 |
| Additional historical FP hosts | 470 | 7,367 | 24,519,678 | 3,022 | 47 | 17 |
| Additional comparison stars | 7 | 104 | 354,140 | 5 | 6 | 4 |
| Other long-period Gaia hosts, single-event pass | 2,933 | 40,641 | 135,699,318 | — | 146 | 14 |

Only 498 of the 4,713 current FP hosts were in the original Gaia orbit
census. In the all-source DR4 match, 4,603 have a counterpart within
1 arcsec and one magnitude. A nearby star can still contribute light.
[Coverage by KIC](survey.csv) · [Counterparts](counterparts.csv) · [Input digests](inputs.csv)

We tested positive excursions at every phase of the KOI and threshold
crossing event (TCE) periods, including events found in the
[NASA inverted DR25 run](https://github.com/nasa/kepler-robovetter/tree/0266fad7a1ce50be01ff8e08d805c098b53fcd82).
For the primary group this gives 4,839 KOIs, 21,001 ordinary TCE records
and 3,292 inverted TCEs. Deliveries overlap. We also performed a separate
period scan without input ephemerides and searched for individual pulses.
The scores rank events and have no survey-wide significance calibration.

* The archived periods yielded 105 profiles on 60 primary stars after
  recurrence and shape cuts. The independent period scan added 58 profiles
  on 46 stars. Two stars occur in both lists, leaving 104 distinct hosts.
  [Scores by archive period](scores.csv.gz) · [Periodic shortlist](periodic.csv)
* The isolated-pulse cut retained 179 events on 150 primary stars.
  Motion-corrected difference images were measurable for 175 events,
  with four lost to sparse pixels. Fifteen events on 13 stars passed
  the position and brightness checks. All 13 are in the [review](review.csv).
  [Isolated events and orbit comparisons](isolated.csv) · [Image tests](pixels.csv)
* On 51 selected repeating hosts across all groups we checked the individual
  visits and up to six images per host. Four primary hosts had two or more
  passing images. Two are KIC 7190639 and KOI-3278. The other two are
  adjacent to deep dips, as shown below. Four additional targeted timing
  checks bring the [visit ledger](repeats.csv) to 55 stars.
* Each of the five [known controls](controls.csv) has a preliminary single
  peak at a predicted pulse. Within the 21 windows eligible in the original
  survey, the new peak list contains 15 matches including all 10 old ones.
  The stricter single-event cut loses KOI-3278 and the simple image test
  rejects the selected KIC 6233093 pulse. Repeat searches and more detailed
  scene fits remain important. The controls helped tune this retrospective test.

## Why a host-level search matters

| KIC | KOI or comparison | Recovered period | Interpretation |
| --- | --- | ---: | --- |
| 7190639 | KOI-6157.01, 98.102 d dip | 611.561 d | The three pulses align with the first Q1–16 TCE period. The 98 d fold scores only 3.58. |
| 3342467 | KOI-3278.01 | 88.180 d | Known lens. The pulse occurs away from the occultation. |
| 12254688 | KOI-2384.01, historical FP at 62.68 d | 418.725 d | Known lens recovered with the inverted TCE and independent period scan. |
| 9632829 | External comparison | 20.7666 d | Recovered from the inverted run and by the independent period scan. |
| 2161250 | External comparison with no KOI | One Q8 pulse | The old score was 4.303 against a cut of 5. The new individual-event pass recovers it. |

For KIC 7190639 the independent search located three single rises, but
611 d did not appear among the retained blind folding peaks. The Q1–16
TCE supplied the period, with phase free. At that period, the three
wide-baseline PDCSAP measurements give 731, 753 and 673 ppm.
[NASA validation PDF](https://exoplanetarchive.ipac.caltech.edu/data/KeplerData/007/007190/007190639/dv/kplr007190639-20130815195353_dvr.pdf) ·
[Earlier KOI-6157.01 analysis](../koi6157/README.md)

## False positives and unresolved cases

![Comparison of two baselines, the inverted binary and an isolated outlier](pitfalls.png)

* **KIC 4634135 and 9328641.** The independent periods are close to twice
  and three times the respective KOI periods. At 63.901 d the first rise
  follows a dip of over 6,000 ppm. At 33.324 d the second precedes a broad
  dip. Expanding the baseline from ±1.2 to ±5.3 d changes the latter median
  from +997 to −833 ppm. For KIC 9328641, DR4 log g = 2.53 implies about
  9 solar radii at one solar mass. A 1.4 solar mass lens at twice the
  semimajor axis gives only 34 ppm for a uniform disk at this period.
  [Baseline tests](baseline.csv) · [Stellar and RV diagnostics](stellar.csv)
* **KIC 10989274.** The inverted eclipses discussed by
  [Kawahara et al. (2018)](https://arxiv.org/abs/1801.07874) survive
  several filters. On channels 51 and 52, 118 of 125 common cadences with
  over 2% brightening coincide with a drop over 5% in KIC 9851142. Their
  Q10 flux correlation is −0.981. This explains many of the historical
  image passes. [Cadence-matched results](crosstalk.csv)
* **KIC 9449320.** The inverted run labeled two current FP hosts as
  planet candidates in the sign-flipped data. One was KOI-3278. This
  other host has an 88.913 d feature separate from the 28.34 d KOI.
  Just three usable visits, all on channel 60, give 241 ± 47 ppm in
  PDCSAP and 113 ppm in SAP. No repeat image passes. Among 917,105
  alternative period and phase trials from 80 to 100 d that avoid the
  target windows, 21 reach the same score. These dependent trials are a
  within-star comparison. The fixed circular RV fit gives 0.86 ± 1.16 km/s
  from 43 velocities. The fitted sky axis is 0.009 mas. For a dark companion
  of at least 0.2 solar masses and a primary of at most 1.5, the circular
  expectations are at least 6.70 km/s and 0.147 mas. The combined cost
  increases by at least 25.8 across the tested eccentric grid. Blends and
  different orbits remain possible.
  [Inverted candidates](inverted.csv) · [Trials](trial_counts.csv) ·
  [Gaia](gaia.csv) · [Eccentric grid](eccentric.csv)
* **KIC 10389280 and 10467815.** Only Q16 drives the former's 358.804 d
  inversion. Its excess is displaced by 0.66 pixel against an empirical
  0.17 pixel radius. The latter has five isolated peaks, all on channel
  58, including three nonuniformly spaced image passes in Q13. Other
  stars on that channel show no clear common rise. The origin is open.
  [Channel checks](channel.csv)
* **KIC 9008125.** Both Gaia position and velocity change slowly. With
  89 transit positions and 38 RVs, imposing a central foreground passage
  at BKJD 1028.96 increases χ² by 57.2, or 24.6 with extra noise. These
  long-period solutions extrapolate beyond the Gaia baseline. The actual
  orbit is poorly determined. [Joint diagnostic](long_fit.csv)

![Later-quarter predictions compared with observed variability](tides.png)

**KIC 8381693** repeats at 21.57 d. A broad tidal model trained on Q0–8
predicts Q9–17 with a phase-bin RMS of 69 ppm versus 85 ppm for a pulse.
The asymmetric rise and trough favor binary variability. Large RV
residuals leave the detailed model uncertain. For **KIC 7622059**, a
[known heartbeat star](https://doi.org/10.1088/0004-637X/753/1/86),
the respective RMS values are 27 and 220 ppm. The lower panels show the
velocity shape from photometry with a separately fitted signed scale and
offset. [Model comparison](heartbeat.csv)

## Gaia cross-check and limitations

[Gaia epoch positions](positions.csv) were usable for all 69 targeted
stars. In the [free-phase circular fits](circular.csv), the five distinct
stars with the largest gains were KIC 7190639, 12254688, 3342467, 2161250
and 9632829. Some periods were supplied as comparisons. A separate
[period scan](long.csv) of stars with single rises also recovers long
timescales for 5015667 and 2161250.

To check for other missed single pulses, we revisited 3,072 stars from
the earlier Gaia search with measured inclinations near edge-on and
periods of at least 35 d. This includes 139 already in the other groups.
KIC 10525487 and 11519182 have isolated matches to individual orbit
draws. Their 101 and 187 d clocks predict many more pulses, which the
light curves fail to reproduce consistently. An isolated timing match
to a sparse bank of draws carries little weight by itself.

The photometric selection and the follow-up reuse the Kepler data.
SAP and PDCSAP share photons. Period aliases, correlated stellar variability, gaps,
finite timing grids, shallow signals, blends and selection of only the
strongest peaks limit sensitivity. The [protocol](../../koifp/README.md)
lists the exact scope and tests. The original Gaia survey, candidate list
and public site are unchanged.
