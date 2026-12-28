# KIC 2161250 — why the Q8 pulse was missed

**The original search measured the right pulse and discarded it at the first threshold.**
Its best local signal-to-noise ratio was 17.22. The scatter of the other
1.2 d fits across Q8 reduced the search score to **4.303**, below the required 5.
The event therefore never reached the orbit or image tests.

Michael Sychev reported this system in
[Four self-lensing binaries in the Kepler field from Gaia DR4 epoch data](https://doi.org/10.5281/zenodo.25673438)
([PDF, Table 1](https://zenodo.org/records/25673438/files/kepler-self-lensing-gaia-dr4_note.pdf)).
His search started with flat-topped brightenings lasting 5–60 h across
Kepler. This is a recovery of an externally reported candidate. KIC 2161250
appears in none of the eight KOI tables checked, so a KOI-only survey would
still miss it. [KOI results](../koifp/README.md) · [Audit code](../../koifp/audit.py)

![Kepler pulse, original scores, difference image and injection recovery by quarter](../koifp/recovery.png)

The blue and green series use the same exposures. In the difference image,
the plus marks the primary. In the offset inset the red point is the measured
excess, the cross marks the closest Gaia neighbor and the dashed circle encloses
95% of the target injections. BKJD is BJD in TDB minus 2,454,833.

## What actually happened

1. **Selection and coverage.** The [original census](../coverage.csv) matched
   Gaia DR4 `2051797656466491520` at 0.083 arcsec in both NSS and OpenOrbit.
   The ambiguity flag records a neighbor at 1.054 arcsec from the KIC position,
   4.81 mag fainter in G. The pipeline searched all 14 available quarters,
   Q4–Q17, with 50,360 retained cadences. The original event list contains
   one rise, in Q10 at BKJD 939.6821, with score 5.028. It has timing matches
   but no matching transit geometry. [Quarter ledger](../koifp/quarters.csv)
2. **The lost rise.** Replaying the original detector on the verified Q8 file
   gives the strongest result at BKJD 797.4593 with the 1.2 d template.
   Of 58 good samples, 54 brighten. The fitted peak is 1,944 ppm.
   The robust scale is 4.002, giving 17.222 / 4.002 = 4.303. The corresponding
   SAP measurement gives 4.291. Excluding the pulse neighborhood
   when estimating the scale gives 4.364. Even adding the exact reported
   duration of 25.8 h gives 4.066. Quarter-wide scatter at long durations
   is the immediate cause. [All six widths and duration check](../koifp/q8_grid.csv)
3. **Other routes.** The broader review required an existing rise with score
   at least 7. The independent single-visit stack reached 1.69 for NSS and
   3.33 for OpenOrbit against a cut of 7. The best two-visit score was 4.54
   against 5.5 and selected other dates. Around the reported period, the
   adjacent conjunctions fall outside Kepler coverage.
   [Other searches](../koifp/secondary_checks.csv)
4. **Changing only the first threshold to 4** recovers the Q8 peak and
   passes the original SAP and sample-removal checks. In the original NSS
   node, 24 of 3,236 draws match the timing and one also matches the geometry
   and scale. The corresponding OpenOrbit counts are 13 of 4,096 and zero.
   With Sychev's fixed epoch and narrower width, neither finite bank contains
   a fully compatible draw. The closest usable NSS draw is 0.587 d away,
   just outside the 0.538 d half-width. Uniformly lowering the cut would
   still leave a fragile selection. [Draw-level counts by node](../koifp/q8_geometry.csv)

## Recovery and physical checks

The new search uses the two edges of a positive pulse as well as its contrast
to neighboring windows. It ranks the Q8 event first on this star without an
input epoch or period. The grid center is near BKJD 797.44 and the profile
refinement gives BKJD 797.505 and 24.7 h. At the independent published
window, BKJD 797.478 and 25.8 h, a quadratic fit to the surrounding data
within ±2.5 durations gives a **mean excess of 1,636 ± 111 ppm in PDCSAP
and 1,669 ± 116 ppm in SAP** over 52 points. Sychev reports 1,620 ± 120 ppm.
These are local errors. Changing the outer baseline from 1.5 to 3 durations
gives PDCSAP means of 1,484–1,732 ppm over the four tested choices.
[Window fits](../koifp/q8_photometry.csv)

* The motion-corrected, linearly interpolated Kepler PRF fit gives an offset
  of 0.081 pixel. The 95th percentile of 325 target injections is 0.179
  pixel. Inverse-distance interpolation gives 0.083 and 0.183 pixel. This
  permits a target origin. The closest neighbor is only 0.278 pixel away.
  The simultaneous median contrast of 50 other stars on channel 84 is
  0.016 in units of their own scatter. [Scene fits](scene.csv) ·
  [Detector controls](../koifp/channel.csv)
* NSS gives 1,226.7 ± 37.4 d and OpenOrbit gives 1,218.0 ± 28.4 d.
  They share Gaia data. A separate fit of 98 field-of-view means, seeded
  from OpenOrbit with no Kepler timing in the objective, gives **1,218 ± 27 d**
  and inclination 88.31°. The nearer node predicts conjunction 55 ± 71 d
  after the pulse. The node choice uses the pulse as a reference.
  [Free fits](../koifp/gaia_only.csv)
* Imposing an edge-on orbit and foreground conjunction at the published
  time increases χ² from 135.08 for 86 degrees of freedom to 135.85 for 88.
  The constrained period is 1,235 ± 18 d. Extra per-transit noise floors
  of 0.06 and 0.12 mas give changes of 0.57 and 0.32 respectively.
  At fixed primary mass 1.238 solar masses, assuming a dark companion and
  applying the tentative parallax bias, the fitted scale implies about
  0.44 solar masses and an expected RV semi-amplitude of 6.2 km/s.
  These estimates condition on the lens hypothesis.
  [Constrained fits](../koifp/constrained.csv)
* Gaia supplies no valid individual pipeline velocities among 53 visits.
  The Ca II stack of 52 usable spectra gives similar scores for constant
  velocity and an assumed 6.3 km/s circular variation. The spectra do
  not establish a dynamical mass. [Velocity checks](../koifp/velocity.csv)

## A check on the failure mode

For each quarter we inserted a 1,620 ppm mean, 25.8 h pulse at 48 sampled
times with good coverage, one at a time, keeping away from the real pulse.
In Q8 the original grid crossed 5 at **3/48** times. The new preliminary
peak list contained a matching rise at **46/48**. Over all 14 quarters the
counts are 214/672 and 653/672. These are two different first-pass rules.
The windows can overlap between trials, and later shape, image and orbit
tests can still reject a recovery. The result measures sensitivity on this
star only. [Injections](../koifp/injections.csv)

**Disposition.** Retain KIC 2161250 as a strong external single-pulse
candidate. Use an additional morphology search before the hard
quarter-normalized cut and refit promising conjunctions continuously.
A second pulse or an independently measured RV orbit would test the
physical interpretation.
