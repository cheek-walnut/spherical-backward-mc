# Reproducing the twilight comparisons

Run the commands from the source root.
Use a fresh output directory for each atmosphere, guide and sampling configuration.
The [sweep runner](bin/sweep.py) checks the saved settings and `optics_sha256` before reusing a cell.
The digest covers the loaded optics for the selected wavelength and absorption variant, so a copied or renamed tree can resume.
Keep the inputs fixed during each sweep. A changed digest or an older result without a digest requires a fresh output directory.
Archived summaries can still be read and audited.

## Offline checks

The archive audit uses the Python standard library.
Transport requires Python 3.11 or later and NumPy 2 or later. [Package requirements](pyproject.toml)

```sh
python bin/audit.py
python bin/sweep.py --tree examples/layers --albedo 0.3 --wl 0 --sza 93 \
  --view 20.25:0.5 --estimator unguided --paths 4000 --seed 7 --out work/example
```

The audit pools 330 run summaries into 180 Figure 1 wavelength–angle pairs.
It also pools the 215 summaries of the earlier deep-angle check.
Look for `108 I -1.680 1.097` at the end of the output.
The last two columns are the percentage difference and its standard error in percentage points.
The audit took less than one CPU-second in a timed run (`env time -p python bin/audit.py`). [Spectral runs](runs/figure1.csv) · [Deep-angle runs](runs/deep_check.csv) · [Audit calculation](bin/audit.py)

The second command runs unguided transport on the bundled synthetic atmosphere.
The example gives $I/E_0\simeq1.52488756\times10^{-3}$ sr⁻¹ with standard error $1.2181\times10^{-5}$ sr⁻¹.
Its reported sampling time is about 0.1 CPU-second.
Read `mean`, `se` and `cpu_seconds` in the output JSON under `work/example/unguided/`.
These values refer to the example command above. [Synthetic optics](examples/layers/) · [Output calculation and timer](bin/sweep.py)

To run the implementation tests offline, use `python -m pytest -q` with pytest installed.
The SMART-G file-reader test also needs netCDF4. [Tests](tests/) · [Optional NetCDF test](tests/test_audit.py)

## Compare with the published columns

Set `VALIDATION` to the local `docs/validation` directory from the tagged sosfuse2 source.
Use v1.10.5 for Table 22. [v1.10.4 tables](https://github.com/cheek-walnut/sosfuse2/tree/v1.10.4/docs/validation) · [v1.10.5 tables](https://github.com/cheek-walnut/sosfuse2/tree/v1.10.5/docs/validation)

```sh
python bin/audit.py --validation "$VALIDATION"
```

To regenerate the figures from the archived run summaries, install the plotting extra with `python -m pip install ".[plot]"` and use the local validation directory for the MYSTIC comparison. The command writes both themes to `docs/figures` by default. Omit `--validation "$VALIDATION"` to draw the two deep-check figures, and use `--out` to choose a different destination.

```sh
python bin/figures.py --validation "$VALIDATION"
```

| Comparison | Source of the Monte Carlo value | Reference or denominator |
|---|---|---|
| Figure 1 | Path-weighted mean from [spectral summaries](runs/figure1.csv). | [Engine spectrum](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/validation/backward_mc_spectra.csv). |
| Table 19 | The deep-angle row pools [guided and unguided runs](runs/deep_check.csv). The spectral MYSTIC rows reuse Figure 1. | Check the ratio label. The spectral rows use MYSTIC/MC. The luminance rows use MC/MYSTIC. [Published checks](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/VALIDATION.md#backward-monte-carlo-reference-1104). |
| Table 21 | The Figure 1 pool at 555.8 nm supplies the same numerator for each engine grid. | [Engine radiance by grid](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/validation/engine_grid_mc_556nm.csv). |
| Figure 3(d) and Table 20 | Archive mode reads the published MC luminance. The bundled [state file](runs/states.csv) contains path allocations only. | [Default-grid luminance](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/validation/backward_mc_states.csv). |
| Table 22 | Reuses the MC luminances of Table 20. | [Refined-grid luminance](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/validation/backward_mc_states_grid.csv). |

For independent run means $x_i$, path counts $N_i$ and within-run standard errors $s_i$, put $w_i=N_i/\sum_j N_j$.
The pooled mean is $\sum_i w_i x_i$.
Its standard error is $\sqrt{\sum_i(w_i s_i)^2}$.
For independent estimates $a,b$ with standard errors $s_a,s_b$, the first-order standard error of $a/b-1$ is $\sqrt{(s_a/b)^2+(a s_b/b^2)^2}$.
The audit gives equal weight to each wavelength in the mean Figure 1 MC/engine difference.
It uses inverse-variance weights for the Table 19 MYSTIC/MC spectral differences.
Check the reported file and match counts before interpreting a partial comparison. [Audit equations](bin/audit.py) · [Pooling tests](tests/test_audit.py)

For example, the Table 20 mean MC/engine difference at 108° is +0.971%.
With the same MC luminances, Table 22 gives +0.003%.
These values use the published luminance columns in the archive-mode command above. [Default-grid inputs](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/validation/backward_mc_states.csv) · [Refined-grid inputs](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/validation/backward_mc_states_grid.csv) · [Mean over cases](bin/audit.py)

## Inputs for fresh transport

| Calculation | Input and identity check |
|---|---|
| Figure 1 and historical deep check | Set `STATE_A` to the separately supplied state A optical tree. Compare its files with the [state A manifest](runs/inputs/state_A.sha256). Public acquisition of the exact files is unverified. |
| Layer-resolution checks | Use the matching [observer-split](runs/inputs/observer_split.sha256) or [uniform-layer](runs/inputs/uniform_0p1.sha256) manifest. The manifests list file hashes. They do not contain optical depths. The observer-split tree differs from state A only in `species_profile.dat`, in the aerosol densities of the two layers that meet at the 0.1 km observer level. |
| State luminances | Generate the state trees from an optical export. The [state manifests](runs/inputs/) cover the files read by the MC. The export also supplies solar irradiances and photopic weights. |
| IPRT phase III E1 | Set `TAU` to the [450 nm Rayleigh profile](https://www.libradtran.org/iprt/lib/exe/fetch.php?media=intercomparisons:phase_e:tau_rayleigh_450nm_usstd.dat). Set `SMARTG` to `phase3/smartg_ref_res/iprt_phase3_e1.nc` from the [SMART-G reference collection](https://docs.hygeos.com/s/i4QaxtpjSfjwtNk). |

The published comparisons use the vector MYSTIC solver in libRadtran and the SMART-G benchmark results. [MYSTIC](https://doi.org/10.1140/epjconf/e2009-00912-1) · [libRadtran](https://doi.org/10.5194/gmd-9-1647-2016) · [SMART-G](https://doi.org/10.1016/j.jqsrt.2018.10.017)

For the state luminances, prepare the density and O₄ assets in a separate sosfuse2 environment.
Install sosfuse2 1.9.0 in that environment.
Use the export and input scripts from the v1.10.5 source distribution with `ncgen`.
Set `H` to the absolute path of those scripts and `WORK` to a fresh absolute work directory.
Follow the upstream preparation instructions before running the commands below. [Input preparation and version details](https://github.com/cheek-walnut/sosfuse2/tree/v1.10.5/docs/validation/mystic)

```sh
python "$H/export_optics.py" --work "$WORK"
python "$H/inputs.py" --work "$WORK" --no-disort
SNAPSHOT=$PWD
(cd "$WORK/inputs/clear_37" && shasum -a 256 -c "$SNAPSHOT/runs/inputs/clear_37.sha256")
```

Repeat the manifest check for each state used.
For Figure 1, run `(cd "$STATE_A" && shasum -a 256 -c "$SNAPSHOT/runs/inputs/state_A.sha256")` with `SNAPSHOT` set to the MC source root.
For E1, compare `shasum -a 256 "$TAU" "$SMARTG"` with the file identities below.

| E1 input | SHA-256 |
|---|---|
| Rayleigh profile | `5c7550337bc1bacbb3b935d96c5cdc45ba444a4dc644b5398f6f8006d22a23d4` |
| SMART-G reference | `59e2a36a869ddfc88ea70e9d767d5bbdd578638dbf8895144296480f2d5fb199` |

The original state export gives `a7ba66bd42a0d2f32fb171c42cf5aa97b26285c6980e3aa3eaeb098303d64722` for the irradiances and luminance weights under the following SHA-256 calculation. [Spectral columns used by the runner](bin/state_case.py)

```sh
python - "$WORK/out/optics.json" <<'PY'
import hashlib, json, sys
from pathlib import Path
states = json.loads(Path(sys.argv[1]).read_bytes())['states']
columns = {s: [v['solar'], [w[1] for w in v['weights']]] for s, v in states.items()}
encoded = json.dumps(columns, sort_keys=True, separators=(',', ':')).encode()
print(hashlib.sha256(encoded).hexdigest())
PY
```

## Guide fields

Run transport in the MC environment.
The guide labels below are command-line values and output directory names. [Sweep options](bin/sweep.py) · [Projection counts](gmc/build.py) · [Historical guide options](bin/deep_check.py)

| Label | How the estimator samples |
|---|---|
| `unguided` | Segment estimator without a guide. |
| `guided-1pass` | Guide built from direct light followed by one projection and another integration. |
| `guided-5pass` | Same construction with five projections. |
| `guided-10pass` | Same construction with ten projections. |
| `engine-moments` | Historical deep check with a separately supplied engine-moment field. |

For a statistical replay, set `export SPHERICAL_MC_CACHE="$PWD/work/rebuilt-cache"` before running a guided sweep.
The first sweep builds the field from the optical inputs.
Subsequent cells can reuse it.
The `guide_key` in the spectral archive identifies the build inputs.
It is distinct from the SHA-256 of the resulting field file.
The reported sampling times exclude guide construction. [Cache and field construction](gmc/build.py) · [Sampling timer](bin/sweep.py)

For a replay with a stored field, verify the optical manifest first.
Public acquisition of the archived fields is unverified.
The following example uses the ten-pass `clear_87` field at wavelength index zero.
Set `GUIDE_FILE` to its separately supplied NPZ file.
Use a new cache and a new transport output directory. [State settings](runs/states.csv) · [Cache naming](gmc/build.py)

```sh
export SPHERICAL_MC_CACHE="$PWD/work/archived-cache"
python - "$WORK/inputs/clear_87" "$GUIDE_FILE" <<'PY'
import hashlib, sys
from pathlib import Path
from gmc import build, optics

tree, source = sys.argv[1], Path(sys.argv[2]).resolve()
with source.open('rb') as stream:
    digest = hashlib.file_digest(stream, 'sha256').hexdigest()
if digest != '16d458135be9e7dd06fdebea7359dee8248a2592aa826253b150b65dcbf22ef2':
    raise SystemExit('Archived guide SHA-256 differs')
opt = optics.load(tree, 0, 0.4415600206237286)
target = build.cache_dir() / (build.key(opt, 'p10') + '.npz')
target.parent.mkdir(parents=True, exist_ok=True)
target.symlink_to(source)
PY
python bin/sweep.py --tree "$WORK/inputs/clear_87" --albedo 0.4415600206237286 --stream 7 \
  --wl 0 --sza 99 --view 1.35:0.5 --paths 4000 --batch 4000 --seed 106 --estimator guided-10pass --out work/check-87
```

For a stored Figure 1 field use the state A tree, the chosen wavelength index, albedo 0.3762377272 and the five-pass cache kind `self`.
Verify the digest for that specific field.
For a bitwise replay, the guide bytes, optical arrays, numerical operations, random stream and batch size must also match.
The archive does not identify the complete software environment for every run. [Seed key and batch loop](bin/sweep.py) · [Cache identity tests](tests/test_build.py)

## Figure 1 spectrum and Table 21

The Figure 1 samples were generated by two copies of the transport code whose transport modules and sweep runner are byte-identical.
This distribution starts from a later revision that keeps the five-pass guide and the Figure 1 random-seed mapping.
Pooling the archived samples reproduces the total and higher-order radiances and their standard errors in all 180 published rows to the reported precision. [Audit command](#offline-checks)

At the Figure 1 pixel, the observer is 0.1 km above the surface and looks at elevation 20.25° and azimuth 0.5° relative to the Sun.
Use the state A albedo and the seed, wavelength index and path count of the archived row.
The sweep defaults to 16 score intervals and an analogue share of 0.3 for both mixtures. [Sweep defaults](bin/sweep.py) · [Mixture equations](METHOD.md#sampling-the-next-event)
For the following cell the archived $I/E_0$ is $1.229727862\times10^{-6}$ sr⁻¹ with standard error $1.705024\times10^{-9}$ sr⁻¹.
The recorded sampling cost is 96.6 CPU-seconds. [View definition](gmc/scene.py) · [State A albedo](bin/deep_check.py) · [Archived cell](runs/figure1.csv#L144)

```sh
python bin/sweep.py --tree "$STATE_A" --albedo 0.3762377272 --wl 12 --sza 99 \
  --view 20.25:0.5 --estimator guided-5pass --paths 400000 --seed 2001 --batch 4000 --out work/figure1
```

For the full spectrum, use the schedule below.
Its archived sampling cost is 56.52 CPU-hours, given by $\sum\mathtt{cpu\_seconds}/3600$ over the spectral file.
Table 21 reuses the cell at wavelength index 12 for each solar zenith angle (SZA).
The audit prints the default-grid and combined-grid ratios. [Per-run schedule and times](runs/figure1.csv) · [Grid comparison](bin/audit.py)

```sh
fig1() {
    python bin/sweep.py --tree "$STATE_A" --albedo 0.3762377272 --wl 0-29 --view 20.25:0.5 \
      --sza "$1" --paths "$2" --seed "$3" --batch 4000 --estimator guided-5pass --out work/figure1
}
fig1 93,96,99,102,105,108 93:1400000,96:500000,99:400000,102:1000000,105:900000,108:1000000 2001
fig1 105,108 105:900000,108:1000000 2002
for seed in 2003 2004 2005; do fig1 108 1000000 "$seed"; done
python bin/audit.py --figure1 work/figure1 --validation "$VALIDATION"
```

## State luminances in Figure 3(d) and Tables 19, 20 and 22

Choose a state, solar zenith angle and view from the published case table.
The following command runs one case with its full allocation.
For this case the published reference is $Y=0.5738536546$ cd m⁻² with standard error 0.000405963 cd m⁻². [State allocations](runs/states.csv) · [Published case](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/validation/backward_mc_states.csv#L22) · [Luminance calculation](bin/state_case.py)

```sh
python bin/state_case.py --state clear_37 --tree "$WORK/inputs/clear_37" --export "$WORK/out/optics.json" \
  --sza 99 --view 1.35 0.5 --estimator guided-10pass --out work/states
python bin/audit.py --states work/states --optics "$WORK/out/optics.json" --validation "$VALIDATION"
```

Each state and wavelength has a fixed path count per seed for each solar angle.
The runner uses seeds 101 through 108 with a separate stream index for each state.
For seed $j$, the photopic luminance in cd m⁻² is $Y_j=\sum_k w_{Y,k} E_{0,k}(I/E_0)_{j,k}$.
The case mean is the average of the seed luminances.
Its standard error is their sample standard deviation divided by the square root of the number of complete seeds.
The audit reports incomplete spectra and averages the available matched cases at each angle. [Runner](bin/state_case.py) · [Aggregation tests](tests/test_audit.py)

For Table 20, run each state and view listed in the default-grid file with the ten-pass guide.
Use the five-pass option for the guide comparison.
The Table 22 audit compares the same ten-pass results with the refined engine luminance.
For the 93° check, use the views in the separate sunward luminance file.
For the unguided check on `clear_86`, run `state_case.py` at 93° with `--view 1.35 0.5 --estimator unguided`. [Unguided allocation](bin/state_case.py) · [Published check](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/VALIDATION.md#backward-monte-carlo-reference-1104)

Add `--engine-pixels "$WORK/out/engine_pixels.A0.json"` to the audit for fresh results at this angle.
It supplies the absolute default-grid denominator for the published ratios. [Sunward views and ratios](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/validation/backward_mc_93_luminance.csv) · [Refined-grid cases](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/validation/backward_mc_states_grid.csv) · [Audit options](bin/audit.py)

## Other Table 19 checks

**IPRT E1.** Begin with the fingerprinted Rayleigh profile and SMART-G reference above.
The following example traces the zenith view at SZA 93°.
The transport JSON contains $I/E_0$.
The console and the SMART-G comparison use $\pi I/E_0$. [E1 runner](bin/e1.py) · [Unit and reference tests](tests/test_audit.py)

```sh
python bin/e1.py --tau "$TAU" --sza 93 --view 0 0 --out work/e1
python bin/audit_e1.py --runs work/e1/unguided --smartg "$SMARTG"
```

For the full comparison, run the following in an environment with netCDF4.
The runner sets the sample counts, batches and seed schedule for each direction.
The audit reads ground-level Stokes $I$ and excludes horizontal directions from the weighted mean. [Direction grid](bin/e1.py) · [SMART-G weights and exclusions](bin/audit_e1.py) · [Published E1 results](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/VALIDATION.md#backward-monte-carlo-reference-1104)

```sh
for sza in 93 96; do
    python bin/e1.py --tau "$TAU" --sza "$sza" --out work/e1
    python bin/e1.py --tau "$TAU" --sza "$sza" --guided --out work/e1
done
python bin/audit_e1.py --runs work/e1/unguided --smartg "$SMARTG"
python bin/audit_e1.py --runs work/e1/guided-5pass --smartg "$SMARTG"
```

**Historical deep-angle runs.** The example below selects one unguided row.
To replay another row, take its SZA, estimator, analogue share, path count, batch size and seed from the deep-angle CSV.
An engine-moment row requires the additional argument `--field "$GUIDE_FILE"` with the historical field of SHA-256 `2d44b59f4f9124168721915673834505feaa58e753675e1ca068a0609a5351ca`.
The archived sampling cost over all rows is 75.21 CPU-hours, given by $\sum\mathtt{cpu\_seconds}/3600$.
The historical estimator restarts reflected paths slightly above the surface. [Deep-angle runs](runs/deep_check.csv) · [Field reader](bin/deep_check.py) · [Historical transport](historical/estimator.py)

```sh
python bin/deep_check.py --tree "$STATE_A" --sza 108 --estimator unguided \
  --alpha 0.3 --paths 12000000 --batch 4000 --seed 101
```

**Second-order quadrature.** With the same state A inputs, integrate the atmospheric second order at 108°.
Compare the `second_order` values from successive quadrature resolutions.
The JSON reports elapsed seconds.
The archive does not include the quadrature output. [Integrand and resolution options](bin/direct2.py) · [Published refinement check](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/VALIDATION.md#backward-monte-carlo-reference-1104)

```sh
for n2 in 64 128; do
    python bin/direct2.py --tree "$STATE_A" --sza 108 --n1 192 --sub 8 --az 192 --n2 "$n2" --out work/quad
done
```

**Layer resolution.** Use separate output directories for the state A, observer-split and uniformly refined trees.
Compare the observer-split spectra at 93° and 96°.
Compare the uniform-layer intensities at 555.8 nm at 93°, 105° and 108°.
The distribution supplies the input fingerprints.
The published validation gives the layer-study results.
The auxiliary per-run scores and sampling times are absent from the spectral archive. [Input manifests](runs/inputs/) · [Archived spectral schedule](runs/figure1.csv) · [Published layer study](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/VALIDATION.md#backward-monte-carlo-reference-1104)

Use the Figure 1 sweep with the settings below to repeat the auxiliary checks.
Seeds in a range are inclusive.
Each path count applies to one seed at one wavelength.

| Optical tree | Estimator | Wavelength index | SZA | Seeds | Paths |
|---|---|---|---|---|---:|
| State A | Unguided | 0–29 | 93°, 96° | 2201 | 1,400,000 at 93°, 1,500,000 at 96° |
| Observer split | Five passes | 0–29 | 93°, 96° | 2101 | 1,400,000 at 93°, 500,000 at 96° |
| Uniform 0.1 km | Five passes | 12 | 93°, 108° | 401–410 | 1,000,000 |
| Uniform 0.1 km | Five passes | 12 | 105° | 401–406 | 1,000,000 |
| State A | Five passes | 12 | 93° | 501–504 | 1,000,000 |
| State A | Five passes | 12 | 93° | 1 | 3,000,000 |
| State A | Five passes | 12 | 105° | 501–506 | 1,000,000 |
| State A | Five passes | 12 | 108° | 101–130 | 1,000,000 |

The table supplies replay parameters for these checks.
The run-by-run auxiliary schedule has no separate manifest in this distribution. [Available records](runs/)
