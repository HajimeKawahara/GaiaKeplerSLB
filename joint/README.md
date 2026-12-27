# Joint follow-up protocol, 2026-12-27

Follow up KIC 5015667, 4751561 and 7190639 using the [frozen
survey](../mceg/release.json) to set primary windows. Keep the three
selection histories separate. These are conditional tests of a WD model.
The primary light curves have already been used to select the objects.

1. Adapt [Kawahara et al. (2026), Figure 1](https://arxiv.org/pdf/2612.16695#page=3)
   to Kepler pixels. Compare the fit of a positive PRF and plane to each
   in-minus-adjacent-out image with the pulse-masked quarter reference.
   Inject 67 off-time pulses per event on the same output. Retain boundary
   fits. Also test a target located by a registered Gaia scene. All five
   quality-zero windows miss the original continuous sampling rule. Label
   the Kepler adaptation explicitly. Require 80% coverage per segment and
   allow up to two consecutive omitted cadences. Test Q15 of KIC 7190639
   separately with a truncated right flank.
2. Fit one apparent orbit to the Kepler primaries, possible secondary
   eclipses, Gaia epoch AL CCD measurements and velocity information.
   Include finite integration, the WD transit, light travel time and the
   G-band photocentre. Use thick-H CO-core radii, DA spectra, a photon
   response for Kepler, broadened primary priors and both inclination signs.
   Marginalize baseline and astrometric terms and account for correlations.
   Use the measured epoch RVs where available and the velocity-dependent
   spectrum likelihood elsewhere. Check the latter on known velocities.
   Count each exposure once. A catalog velocity from the same spectra is
   a check only. Allow for a ground-based velocity offset.
3. Test rear conjunctions at their model times, including weak or absent
   dips and gaps. The timing uncertainty spans many eclipse widths.
   Compare the likelihood of the observed fluxes with and without an
   eclipse at the same epochs. Quantify coverage, multiple timing modes,
   temperature sensitivity and the effect of averaging over unknown phase.
4. Check independent chains, numerical integration and the influence of
   astrometry, RV, noise, crowding and stellar assumptions. Report targeted
   controls, conditional forecasts and remaining conflicts. Keep retrievable
   inputs in ignored storage and the earlier MCEG release unchanged.
