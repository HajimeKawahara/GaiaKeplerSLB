# GaiaKeplerSLB

**Search protocol v1 · 2026-12-27** — Which Kepler and K2 brightenings are
consistent with a foreground lens on a Gaia orbit and survive false-positive
checks? Gaia selects the stars. Search every usable cadence for pulses first,
then test orbital timing. The deliverable is a ranked event list with reasons
and coverage. Physical confirmation and occurrence rates require further work.

## Start with the Kepler controls

Run the same detector on the five systems below and the four comparison cases
in the vetting table, even if the catalog match fails. Keep them out of the
discovery counts. Save the signed peaks before consulting any reference times.

| KIC | System | P (d) | Pulse epoch (BKJD) | Published pulses | Reference |
| --- | --- | ---: | ---: | ---: | --- |
| 3342467 | KOI-3278 | 88.18052 | 252.4190 | 16 | [Kruse & Agol 2014, Table 1 and Fig. 1](https://arxiv.org/pdf/1404.4379) |
| 3835482 | SLB1 | 683.267 | 591.628 | 2 | [Kawahara et al. 2018, Tables 1 and 4](https://arxiv.org/pdf/1801.07874) |
| 6233093 | SLB2 | 727.98 | 260.68 | 2 | [Kawahara et al. 2018](https://arxiv.org/pdf/1801.07874) |
| 12254688 | SLB3 | 418.715 | 404.584 | 3 | [Kawahara et al. 2018](https://arxiv.org/pdf/1801.07874) |
| 8145411 | Diluted SLB | 455.826 | 267.867 | 2 | [Masuda et al. 2019, Table 2, RV + PDC](https://arxiv.org/pdf/1907.07656) |

Use `epoch + nP` for all integer cycles in the data. A recovery requires a
positive peak within half its fitted width of a reference time. Match one to
one. Report recovered systems (target 5/5 with at least one peak), recovered
events per usable opportunity, missing windows, and repeat recoveries separately.
Also report which controls entered the Gaia sample naturally and passed timing.
Forced measurements cannot rescue a missed blind detection.

KIC 8145411 was a candidate in 2018. Test cycles 0 and 2 and check the gap at
cycle 1. Retain both 455.8 d and 911.7 d until testing the orbit. The
[tertiary](https://arxiv.org/abs/2405.00780) dilutes the pulse and RV signal.
Keep KOI-3278's occultations as a sign check. Review every miss before scaling
up. Save any revised settings and rerun the full control set.

## Build the survey sample

1. Inventory [Kepler](https://archive.stsci.edu/missions-and-data/kepler)
   Q0–17 and [K2](https://archive.stsci.edu/missions-and-data/k2) C0–19
   long-cadence targets at MAST. Keep split campaigns and repeat visits.
   Match KIC and EPIC positions to Gaia DR4 at a common epoch using proper
   motions. Keep neighbors within 12 arcsec. Accept a unique mutual match
   within 2 arcsec with |Kp − G| ≤ 2. Review missing or ambiguous matches
   separately, including missing motion or magnitude.
2. Intersect the matches with the **union** of [DR4 NSS](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_non--single_stars/ssec_dm_nss_two_body_orbit.html)
   (`gaiadr4.nss_two_body_orbit` and `gaiadr4.nss_two_body_orbit_supp`,
   initially `Orbital`, `AstroSpectroSB1` and `SB1`) and [OpenOrbit v2.4](https://arxiv.org/abs/2612.30798)
   ([release](https://caltech.box.com/s/m90be6hpsjypknrwswkfvw2npiqfotc3)).
   Count NSS only, OpenOrbit only and both by exact integer `source_id`.
   Keep alternate orbits as competing predictions from shared Gaia data.
   Log flags and unsupported solution types. Rank edge-on
   orbits and plausible compact companions first. Leave uncertain inclinations,
   SB1s and missing stellar parameters eligible for the pulse scan.
3. Reconcile targets, products and usable sections per mission. Distinguish
   absent products, failed downloads, quality losses, unobserved conjunctions
   and searched windows without peaks. Count a star once across solutions.

The earlier `GaiaTessSLB/scripts/search/selection6/ARCHIVE.md` analysis covered
386 Kepler and 847 K2 stars with usable data in the TESS survey sample.
It included only SLB1 and SLB3 as Kepler controls. Use that subset for
comparison and flag previously reviewed signals such as KIC 7190639.

## Find individual pulses

Use `kepler_light.py` and `kepler_events.py` in that directory and
`scripts/common/pulse_search.py` as the baseline for this first pass.

- Work per quarter or campaign part. Verify target, cadence and `TIMESYS`.
  Use `TIME + BJDREFI + BJDREFF` for BJD(TDB) and subtract 2454833.0 for
  [BKJD](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/k2/_documents/MAST_Kepler_Archive_Manual_2020.pdf#page=16). Add 2167 d to the earlier
  project's BTJD values. Keep common finite SAP and PDCSAP samples with
  positive finite errors and `SAP_QUALITY == 0`. Require 80 samples per part.
  Normalize each flux by its median. Keep background, motion and centroid
  diagnostics. Never fill gaps.
- Scan PDCSAP at native cadence with full widths D = 0.12, 0.20, 0.32, 0.50,
  0.80 and 1.20 d. Jointly fit a local quadratic and a signed amplitude
  times `0.4 + 0.6 sqrt(1 − x²)` for `|x| < 1`, zero outside, with
  `x = 2(t − center)/D`. Use a half-window of max(1.5 d, 2.5 D).
  Clip outliers only outside the pulse. Require ≥4 in-pulse samples, ≥70%
  of expected in-pulse cadences and ≥15 samples on each flank. Log gaps.
- Divide amplitude by its fit error, then by max(1, 1.4826 × MAD of that
  score per section and width). Keep local maxima ≥5 in each direction.
  Within half the larger width keep the strongest same-sign peak. Save
  center, width, sign, amplitude and error in ppm, score and coverage.
- Remeasure SAP at fixed times. Prioritize SAP score ≥2 in the trigger
  direction, ≥70% of in-pulse samples of that sign, ≥50% amplitude after dropping the strongest
  point and positive contrast against both flanks. Keep failed flags.
  SAP and PDCSAP share exposures. These scores set review order.

## Test the Gaia prediction

- Propagate period and phase **together** back to the actual visits. Use
  4096 seeded draws per solution from the published covariance, respecting
  fitted parameters, fixed values and circular solutions. For NSS take
  `t_periastron` relative to `gaia_source.ref_epoch`. For OpenOrbit use
  `M = 2π(t − 2457936.875)/P − phi_peri_rad` in JD(TCB). Convert predicted
  epochs from TCB to BKJD on the TDB scale. Flag unusable covariances.
- Minimize projected separation with the companion in front. Test both
  astrometric nodes. Use the primary RV convention for SB1 and joint orbits.
  For an SB1 without inclination test edge-on timing conditionally. Use
  stellar radius, projected speed and impact parameter to check chord duration.
  For a small lens inside a uniform stellar disk compare height with
  `(2 R_E² − R_lens²)/R_star²`, where `R_E² = 4 G M_lens r_parallel / c²`
  uses the line-of-sight separation at conjunction.
  Flag assumptions about companion light, occultation and dilution.
- Record the fraction of draws per node matching centers within D/2.
  Repeats need one solution, draw and node across cycles. Test integer cycle
  gaps and retain aliases. For broad phase uncertainty, also pair peaks at
  periods within 3 quoted period errors and label these fits photometry-selected.
  Sparse draws or missing predictions leave timing unresolved.
- Measure all covered cycles at fixed predicted times, including subthreshold
  ones. Report the inverse-variance weighted amplitude and its uncertainty
  with and without the strongest visit.
  Keep singles in a separate queue, especially for K2. Preserve an isolated
  pulse when other visits are unobserved. Flag well-measured missing repeats.

## Vet the signal

Use [Kawahara et al. 2018, Sections 2.2–2.3 and Appendix A](https://arxiv.org/pdf/1801.07874#page=2)
to test whether the review identifies these alternatives even if the scan
misses an example. Keep targeted checks separate from blind recoveries.

| Comparison | Diagnostic at the pulse time |
| --- | --- |
| KIC 8622134, contamination (Q5, Q9, Q13) | Check coincident peaks in KIC 8557406, then the difference centroid. Match neighbors, KOIs and eclipsing binaries at either sign, including inverted cross-talk. |
| KIC 6522276, RV inconsistency (Q9, Q17) | Compare the predicted stellar RV variation with the published null result. Unequal peak heights alone are weak evidence. |
| KIC 1429653, comet C/2007 Q3 (BKJD 870–875) | Inspect consecutive pixel frames for a moving track, even for a symmetric single pulse. |
| KIC 8112039, heartbeat (BKJD 769–775) | Compare periastron tides and full-orbit variability with a conjunction pulse. Repetition alone is ambiguous. |

For prioritized events, fit the target-pixel difference **in minus out** with
two flanks. Compare offsets to injected pulses in the same detector season.
Flag one-sided gaps before interpreting offsets. Inspect flares, detector-wide
coincidences and dependence on detrending. For [K2](https://archive.stsci.edu/k2/manuals/k2_handbook.pdf)
check roll, thruster flags and motion-matched baselines in an alternate aperture.
Promote a candidate only with stable photometry, on-target localization,
compatible timing and pulse scale, and no identified alternative. For an FP,
name the conflicting evidence. Leave ambiguous cases unresolved and mark
unreviewed events explicitly. Keep the reason, orbit ID and event ID together.
Report previously studied targets separately.

Before interpreting yields, inject pulses into real data before filtering and
repeat the complete scan on each mission. Tabulate recovery by amplitude, width
and usable cycles. Compare negative peaks and shifted orbital phases with the
same selection rules. These checks alone cannot establish survey completeness
or a global false-alarm probability.

## Record the work

Use [MCEG 0.3.1](https://github.com/HajimeKawahara/mceg/tree/v0.3.1) in a
separate environment. Inspect the [working study](mceg/studies/pulses.yaml)
from this directory with `mceg state mceg/studies/pulses.yaml`.

Keep retrievable catalogs, archive responses, light curves and pixels in
ignored local storage under `data/` or `cache/`. Exclude them from MCEG,
including trial archives. Retain retrieval queries, releases, product IDs,
checksums, code revision, settings, seeds and small derived ledgers for
coverage, events and reviews. Link assessments to the relevant goal after
review. Keep negative outcomes and leave untested goals open.
