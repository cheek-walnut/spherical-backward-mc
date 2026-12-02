# Backward Monte Carlo reference for twilight radiance

This code traces light paths backward from an observer through homogeneous spherical shells.
It estimates sky intensity per unit incident solar irradiance, $I/E_0$, in sr⁻¹.
An approximate radiance field guides the sampling of rare paths in deep twilight.
The solver reads the same layer optics used in the sosfuse2 comparisons.
It computes an independent transport solution without importing sosfuse2. [Transport equations](METHOD.md)

**Validation.** The IPRT E1 benchmark checks pure Rayleigh intensity against SMART-G.
MYSTIC provides an external intensity comparison for the Figure 1 view through a solar zenith angle of 105°.
At 108°, the unguided check on orders three and higher covers one wavelength and one view.
There is no independent all-order reference for that case.
The comparisons do not validate emergent Stokes $Q$ or $U$, or transport with refraction. [Evidence and limits](LIMITATIONS.md)

**Try it offline.** Run these commands from the source root with Python and NumPy installed.
The first pools archived scores in under one CPU-second.
The second traces 4,000 new paths through the synthetic atmosphere with the unguided option (`unguided`).
Its sampling cost is about 0.1 CPU-second on a fresh run. [Requirements](pyproject.toml) · [Output and timing](REPRODUCE.md#offline-checks)

```sh
python bin/audit.py
python bin/sweep.py --tree examples/layers --albedo 0.3 --wl 0 --sza 93 \
  --view 20.25:0.5 --estimator unguided --paths 4000 --seed 7 --out work/example
```

The first command recovers the 180 Figure 1 radiances from 330 summaries.
A new Figure 1 simulation requires the state A optical files.
This distribution supplies their fingerprints. [Run summaries](runs/figure1.csv) · [Input manifest](runs/inputs/state_A.sha256)

Figure 3(d) compares photopic luminance across atmospheric states.
Table 22 uses the Monte Carlo samples from Table 20 with a refined engine grid.
An earlier Table 19 check also used a guide derived from engine output.
That field changes the sampling probabilities alone. [Why the guide preserves the expectation](METHOD.md#why-the-guide-preserves-the-expectation) · [Reproduction instructions](REPRODUCE.md) · [Published figures and tables](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/VALIDATION.md#backward-monte-carlo-reference-1104)

## Licence and data

The source code, the run summaries and allocations under `runs/`, the input fingerprints and the synthetic example under `examples/layers/` are distributed under the [MIT licence](LICENSE).
External optical inputs, reference spectra, benchmark files and archived guide fields are not included. [Data sources and terms](DATA_RIGHTS.md) gives where to obtain each one, its terms and the fingerprint to check it against.
