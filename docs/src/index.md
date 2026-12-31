# FastSphericalHarmonics.jl

The
[`FastSphericalHarmonics.jl`](https://github.com/eschnett/FastSphericalHarmonics.jl)
package wraps the
[`FastTransforms.jl`](https://github.com/JuliaApproximation/FastTransforms.jl)
Julia package to calculate Spherical Harmonics.

`FastSphericalHarmonics.jl` is a powerful, efficient, and well thought
out package. Unfortunately, its user interface is difficult to use for
beginners, and its documentation is very technical.
`FastSphericalHarmonics.jl` provides functions and documentation that
are easier to use. It would be worthwhile to fold
`FastSphericalHarmonics.jl` into `FastTransforms.jl` at some point.

Most functions come in two versions, one that mutates its arguments
and one that allocates its output.

## Helper functions and types

```@docs
SpHTypes
sph_points
sph_lmax
```

## Scalar Spherical Harmonics

```@docs
sph_mode
SphPlanCache
sph_transform!
sph_transform
sph_evaluate!
sph_evaluate
sph_laplace!
sph_laplace
```

## Spin Spherical Harmonics

```@docs
spinsph_mode
SpinSphPlanCache
spinsph_transform!
spinsph_transform
spinsph_evaluate!
spinsph_evaluate
spinsph_eth
spinsph_ethbar
```

### Sign convention

The `spinsph_*` functions use the spin-weighted spherical harmonics
defined by [FastTransforms, section
"spinsph2fourier"](https://mikaelslevinsky.github.io/FastTransforms/transforms.html).
These differ from the [standard
ones](https://en.wikipedia.org/wiki/Spin-weighted_spherical_harmonics)
(which include the Condon-Shortley phase) by a sign that depends on
the spin weight `s` and the mode number `m`:

| modes     | standard / FastTransforms |
|:----------|:--------------------------|
| `m ≥ -s`  | `(-1)^m`                  |
| `m < -s`  | `(-1)^s`                  |

The same signs convert coefficients between the two conventions, in
either direction.

The operators ð and ð̄ raise and lower the spin weight by 1. They are
defined by their action on a function `f` with spin weight `s`, which
does not depend on the sign convention for the harmonics:

```
ð f = - (∂θ f + i / sin(θ) ∂ϕ f) + s cot(θ) f
ð̄ f = - (∂θ f - i / sin(θ) ∂ϕ f) - s cot(θ) f
```

Their action on the coefficients does depend on the sign convention.
The `l`,`m` mode is multiplied by these factors:

|     | standard                       | FastTransforms                                                             |
|:----|:-------------------------------|:---------------------------------------------------------------------------|
| `ð` | `+sqrt((l - s) * (l + s + 1))` | `+sqrt((l - s) * (l + s + 1))` if `m ≥ -s`, with the opposite sign otherwise |
| `ð̄` | `-sqrt((l + s) * (l - s + 1))` | `-sqrt((l + s) * (l - s + 1))` if `m > -s`, with the opposite sign otherwise |

[`spinsph_eth`](@ref) and [`spinsph_ethbar`](@ref) take this into
account. Evaluating their result yields the derivative of the original
function, and there is no need to correct any signs.

The package also exports functions whose names begin with `ash_`
(`ash_transform`, `ash_evaluate`, `ash_eth`, `ash_ethbar`, etc.),
which do not have docstrings yet. These functions use the standard
sign convention for their coefficients. Coefficients can therefore not
be passed between `ash_*` and `spinsph_*` functions without converting
the signs.
