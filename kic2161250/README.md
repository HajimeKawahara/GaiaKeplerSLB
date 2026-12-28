# Reproducing the KIC 2161250 follow-up

[Results](../results/2161250/analysis.md) · [Study](../mceg/studies/kic2161250.yaml) · [Search protocol](../rescan/README.md#reproduction)

Start from the [Kepler survey](../results/reproduce.md), the
[joint likelihood](../results/joint/reproduce.md) and the updated search
through `rescan.lens rear`. This preserves the original selection, Q8
seed, CCDs, atmosphere tables and exposure masks. Keep the previous
results in place. The numerical work uses the compiled `_orbit` and
`_weights` modules under `cache/joint`, all four base chains, the
refined archive and the eclipse precision matrix for KIC 2161250.
The new fits use their own directories under `cache/kic2161250`.
Use a fresh cache for a changed model or changed inputs.

The sibling [GaiaTessSLB v1.1.2](https://github.com/HajimeKawahara/GaiaTessSLB/tree/v1.1.2)
supplies the same orbit, PRF and spectral routines. Set `GAIATESS`
if the checkout is elsewhere. [stellar.py](stellar.py) verifies the
SHA-256 of the [MIST grid](https://github.com/HajimeKawahara/GaiaTessSLB/blob/v1.1.2/isochrone/tic272090787/inputs/mistgrid_iso.npz).
Only the grid is shared with that TIC analysis. We use KIC 2161250 for
all stellar constraints. The environment here used Python 3.12, NumPy
2.5.5, SciPy 1.18.1, emcee 3.1.6, Matplotlib 3.11.2, Astropy 8.0.3
and astropy-healpix 2.0.1.

## Execution order

Run from the repository root. The catalog step caches the Gaia DR4, GCK,
2MASS, LAMOST and other public responses locally. The selected source IDs,
sky coordinates, search radii and query columns are in [followup.py](followup.py).
The DESI check uses the DR1 tile overlap table at nested NSIDE 64.
The SDSS DR19 check recomputes distances from the returned positions
in a 4 arcmin cone. Both test the 8 arcsec neighborhood.

```bash
set -e
source .venv/bin/activate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1 MPLBACKEND=Agg
python -m kic2161250.followup catalogs compare pixels dynamics spectra
python -m kic2161250.shadow
for i in 0 1 2 3
do
    python -m kic2161250.stellar "$i"
    python -m kic2161250.stellar "$i" --dark
done
python -m kic2161250.stellar refine
python -m kic2161250.summary
python -m kic2161250.figures
python -m kic2161250.checks
```

Each ensemble can run independently. Each has 80 walkers, 16,000 warm-up
steps and 264,000 production steps per walker. We keep every 264th step.
The WD calculation reuses the conditional proposals from
[joint.refine](../joint/refine.py) with eleven alternative values per
state. The secondary likelihood averages over the proposals with a
common noise model and the actual coverage. The dark case has zero
companion flux and hence no secondary term. The Ca II spectra enter
once, after sampling the primary pulse and along-scan positions.

[summary.py](summary.py) uses stratified resampling with 131,072 draws
for the main summaries and 8,192 for the saved states and peak heights.
The public `mist.npz` and `dark.npz` contain conditional `q` and `z`
draws. Use [model.KEYS and EXTRA](../joint/model.py) for the first 22
columns of `q` and all of `z`. The final three columns of `q` are
the companion radius in solar units and the Kepler and Gaia G companion
to primary flux ratios. In the dark file column 10 (zero-based) contains
the free radius, repeated in column 22. Column 20 contains a sampled
velocity offset. Column 21 is unused for both models.

## Offline checks

Public tables and derived draws are sufficient for the integrity checks.
No catalog response, image file from an archive, per-exposure flux series,
spectrum, atmosphere grid, compiled library or sampler checkpoint is in the
evidence graph. The preceding manifests identify the earlier results.

```bash
python3 -m kic2161250.checks
python3 -m venv .venv-mceg032
.venv-mceg032/bin/python -m pip install mceg==0.3.2
.venv-mceg032/bin/mceg state mceg/studies/kic2161250.yaml --root . --verify mceg/kic2161250-release.json
.venv-mceg032/bin/mceg audit mceg/kic2161250-release.json --root . --map /files
```

The MCEG physical assessment remains open. The numerical checks cover the
stated data and assumptions. They cannot establish that the companion is
a white dwarf.
