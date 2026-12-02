# What the comparisons establish

## Higher scattering orders at 108°

The deep check uses state A at 555.8 nm in the Figure 1 view.
It compares unguided paths with paths pooled across several guides.
The ratio is unguided intensity divided by guided intensity, minus one.
Each uncertainty below is one propagated standard error in percentage points. [View and wavelength](bin/deep_check.py) · [Run summaries](runs/deep_check.csv) · [Pooling calculation](bin/audit.py)

| Contribution at solar zenith angle 108° | Archive column | Difference |
|---|---|---:|
| At least three atmospheric scatterings, no ground reflection | `a3p` | −4.96% (about 2.3 standard errors below zero) |
| At least three atmospheric scatterings, including paths with ground reflection | `high_I` | −3.88% ± 2.44% |
| Total intensity | `I` | −1.68% ± 1.10% |

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/figures/deep-108-dark.png">
  <img src="docs/figures/deep-108-light.png" alt="Unguided versus guided intensity differences for three scattering contributions at 108 degrees, with one-standard-error whiskers">
</picture>

Points show unguided/guided − 1 and whiskers show one propagated standard error.

The unguided paths use the same transport implementation as the guided paths.
MYSTIC supplies no independent all-order reference for this view at 108°.
The deterministic quadrature tests exactly two atmospheric scatterings with no ground reflection.
It shares the geometry, optics and phase matrices with the historical Monte Carlo.
It cannot resolve the difference in the higher orders. [Quadrature](bin/direct2.py) · [Table 19](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/VALIDATION.md#backward-monte-carlo-reference-1104)

## Observable and geometry

The path carries linear polarisation to account for its effect on intensity.
Emergent Stokes $Q$ and $U$ have no output validation here.
The model omits circular polarisation and refraction.
These comparisons cover straight rays, spherical layers, a collimated Sun and a Lambertian surface.
Level heights are measured from the sphere of the given radius, and every tree used here starts at 0 km. The solar shadow uses that sphere, so a tree whose lowest level lies above 0 km is outside this scope.
Clouds, non-spherical geometry and anisotropic reflection are outside their scope. [Estimator and phase matrices](METHOD.md) · [Geometry](gmc/geometry.py)

## External comparisons and sampling uncertainty

The IPRT E1 benchmark compares intensity for a pure Rayleigh atmosphere over black ground at 450 nm.
It covers solar zenith angles of 93° and 96°.
For the Figure 1 spectrum, the published MYSTIC comparison reaches 105°.
The deep eight-state luminance results rely on agreement between guides built from the same optics. [E1 configuration](bin/e1.py) · [Guide comparisons in Tables 19 and 20](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/VALIDATION.md#backward-monte-carlo-reference-1104)

At short wavelengths in deep shadow, a few high-weight paths can carry much of the intensity.
A finite sample can miss these paths and underestimate both the mean and its standard error.
Agreement between guide settings is an internal check.
The reported standard errors describe sampling variation.
They exclude uncertainty in optical inputs, layer resolution and surface physics. [Path diagnostics](bin/sweep.py) · [Published finite-sample and layer checks](https://github.com/cheek-walnut/sosfuse2/blob/v1.10.5/docs/VALIDATION.md#backward-monte-carlo-reference-1104)

## Replaying a result

The archived spectra can be pooled directly.
A fresh state A simulation requires optical files whose public acquisition is unverified.
The state luminance archive supplies path allocations.
Reproducing individual seed luminances requires fresh transport or the original scores.
Record the optical fingerprints, guide identity, seed, stream, batch size and numerical environment.
Changing the batch size or rebuilding a guide can change the sequence of sampled paths. [Input manifests](runs/inputs/) · [State allocations](runs/states.csv) · [Reproduction instructions](REPRODUCE.md)
