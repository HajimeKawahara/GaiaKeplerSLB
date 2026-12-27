# GaiaKeplerSLB

**Self-lensing candidates in Kepler and K2 with Gaia DR4 and OpenOrbit**

We searched the long-cadence light curves of 15,596 Kepler and 24,280 K2
targets for brightening pulses, then tested their timing against Gaia
orbits. The blind search recovered all five known Kepler controls.
Three Kepler targets received joint follow-up. No K2 target reached the
same priority.

## Self-lensing candidates (SLCs)

| KIC | Gaia DR4 source ID | Kepler pulses | Period (d) | Peak (ppm) | WD mass (M☉) | Selection and follow-up |
| --- | --- | --- | ---: | ---: | ---: | --- |
| [5015667](../results/joint/5015667.png) | `2053253616018994304` | Q8 | 1030.8 | 4957 | 0.559 | Primary search. Best agreement with the Gaia orbit. Prioritize radial velocities. |
| [4751561](../results/joint/4751561.png) | `2053227910631778816` | Q9 | 1172.3 | 4519 | 0.645 | Relaxed search. Previously reported brightening. Crowding and orbital inclination lower its priority. |
| [7190639](../results/joint/7190639.png) | `2102713566044336896` | Q2, Q8, Q15 | 611.5856 | 798 | 0.564 | Previously discussed candidate recovered in the repeat search. Best target for a timed recurrence. |

**All three remain unconfirmed.** The table gives [posterior medians](../results/joint/posterior.csv)
conditional on a white dwarf (WD) and the selected orbital solution.
Peak is the net brightening in the fitted light curve, including dilution.
The two single pulses have no valid Gaia epoch velocities. For KIC 7190639
the astrometry alone favours a longer period. No secure secondary eclipse
was found.

The next predicted pulse of **KIC 7190639** is centred on **9 December
2027 at 20:05 TDB** at the Solar System barycentre. Its estimated duration
is 27 hours. The 68% interval for the centre is 18:34–21:28. Omitting the
partially observed Q15 event moves the centre about three hours later.

[Joint analysis](../results/joint/README.md) · [Nine-page PDF](../results/joint/joint.pdf) · [Pulse and eclipse windows](../results/joint/windows.csv) · [Predicted RV changes](../results/joint/rv_forecast.csv)

![Kepler pulse profiles, Gaia along-scan astrometry and radial velocities for the three candidates](../results/joint/overview.png)

## Explore the survey

- [Search results](../results/README.md) and [ranked review](../results/review.csv) give the selection history, including the [published Q9 event](../results/pilot/README.md#rechecking-the-moving-object-label) and the [earlier discussion of KIC 7190639](https://skydex.org/tess-gaia-dr4-double-self-lensing-candidates).
- [Controls](../results/pilot/README.md), [injection recovery](../results/injections.pdf) and [pixel localization](../results/joint/localization.png) document the detection and false-positive checks.
- [Search protocol](../README.md) and [follow-up protocol](../joint/README.md) describe the tests behind the two MCEG studies.

## Reproduce and verify

Start with the [survey instructions](../results/reproduce.md) and the
[joint-fit instructions](../results/joint/reproduce.md). The archive
contains the code, derived tables, figures and posterior samples.
Reacquire the original observations, catalogs and calibrations separately.

Use [GaiaTessSLB v1.1.2](https://github.com/HajimeKawahara/GaiaTessSLB/tree/v1.1.2)
for the sibling code. All 114 distinct files listed in the two software
inventories match that public tag. The local checkout during the analysis
had additional files outside its recorded HEAD. The earlier sample table
can be regenerated from the [Selection 6 archive instructions](https://github.com/HajimeKawahara/GaiaTessSLB/blob/v1.1.2/scripts/search/selection6/ARCHIVE.md#execution-order).
All 1,236 prior target pairs and their section counts are also present in
the `prior_sections` column of [targets](../results/targets.csv) and
[excluded pairs](../results/excluded.csv).

To check both frozen studies offline from the repository root with
MCEG 0.3.1 installed, run

```sh
mceg state mceg/studies/pulses.yaml --verify mceg/release.json
mceg audit mceg/release.json --root . --map /files
mceg state mceg/studies/joint.yaml --verify mceg/joint-release.json
mceg audit mceg/joint-release.json --root . --map /files
```

These checks verify the recorded files. The scientific assessment of
each candidate remains open.
