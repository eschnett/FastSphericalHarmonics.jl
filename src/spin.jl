export spinsph_mode
"""
    idx = spinsph_mode(l::Integer, m::Integer, s::Integer)
    idx::CartesianIndex{2}

Calculate the Cartesian index `idx` for the `l`,`m` mode for spin
weight `s`. This index can be used to access the coefficients, i.e.
the result of [`spinsph_transform`](@ref) or the input to
[`spinsph_evaluate`](@ref).

Coefficients are stored in a two-dimensional array. Not all array
elements are used. See [this
page](https://mikaelslevinsky.github.io/FastTransforms/transforms.html),
section "spinsph2fourier", for details.

See also: [`spinsph_transform!`](@ref), [`spinsph_transform`](@ref),
[`spinsph_evaluate!`](@ref), [`spinsph_evaluate`](@ref)
"""
function spinsph_mode(s::Int, l::Int, m::Int)
    @assert l ≥ abs(s)
    @assert abs(m) ≤ l
    return CartesianIndex(l - max(abs(s), abs(m)) + 1, 2 * abs(m) + (m ≥ 0))
end
function spinsph_mode(s::Integer, l::Integer, m::Integer)
    return spinsph_mode(Int(s), Int(l), Int(m))
end

################################################################################

function coeff_complex2real(C::AbstractArray{Complex{Float64},2}, s::Int)
    @assert s == 0
    C′ = Array{Float64}(undef, size(C))
    @views C′[:, 1] .= real.(C[:, 1])
    for col in 2:2:size(C′, 2), row in 1:size(C′, 1)
        avg = (C[row, col] + conj(C[row, col + 1])) / sqrt(2)
        C′[row, col] = imag(avg)
        C′[row, col + 1] = real(avg)
    end
    return C′
end

function coeff_real2complex(C::AbstractArray{Float64,2}, s::Int)
    @assert s == 0
    C′ = Array{Complex{Float64}}(undef, size(C))
    @views C′[:, 1] = C[:, 1]
    for col in 2:2:size(C, 2), row in 1:size(C, 1)
        val = Complex{Float64}(C[row, col + 1], C[row, col]) / sqrt(2)
        C′[row, col] = val
        C′[row, col + 1] = conj(val)
    end
    return C′
end

function coeff_complex2vector(C::AbstractArray{Complex{Float64},2}, s::Int)
    @assert abs(s) == 1
    C′ = Array{SVector{2,Float64}}(undef, size(C))

    c2a(c) = SVector(real(c), imag(c))
    for col in 1:size(C′, 2), row in 1:size(C′, 1)
        c = C[row, col]
        if col == 1
            @assert abs(imag(c)) ≤ sqrt(eps())
            c = Complex(real(c), 0)
        end
        C′[row, col] = c2a(c)
    end

    return C′
end

function coeff_vector2complex(C::AbstractArray{SVector{2,Float64},2}, s::Int)
    @assert abs(s) == 1
    C′ = Array{Complex{Float64}}(undef, size(C))

    a2c(a) = Complex(a...)
    for col in 1:size(C′, 2), row in 1:size(C′, 1)
        a = C[row, col]
        if col == 1
            @assert abs(a[2]) ≤ sqrt(eps())
            a = SVector(a[1], 0)
        end
        C′[row, col] = a2c(a)
    end

    return C′
end

################################################################################

export SpinSphPlanCache
"""
    struct SpinSphPlanCache{T}

A cache for storing the Fourier transform plans used internally. This
makes repeated calls to Fourier transforms more efficient.

When a cache is passed to a function that performs a Fourier transform
internally, then the cache will be automatically populated if it is
empty. The same cache can be used for both transforms and evaluations.
A cache is specific to a particular array element type and spin weight.

See also: [`spinsph_transform!`](@ref), [`spinsph_transform`](@ref),
[`spinsph_evaluate!`](@ref), [`spinsph_evaluate`](@ref)
"""
struct SpinSphPlanCache{T}
    P::Dict{NTuple{2,Int},Any}  # (s, N)
    PA::Dict{NTuple{2,Int},Any}
    PS::Dict{NTuple{2,Int},Any}
    function SpinSphPlanCache{T}() where {T}
        return new{T}(Dict{NTuple{2,Int},Any}(), Dict{NTuple{2,Int},Any}(),
                      Dict{NTuple{2,Int},Any}())
    end
end

################################################################################

export spinsph_transform!
"""
    spinsph_transform!(F::Array{Complex{Float64},2}, s::Int;
                       cache::SpinSphPlanCache{T}=SpinSphPlanCache{T}())

Calculate the spin spherical harmonic transformation with spin weight
`s`. This is an in-place transform, i.e. the array `F` will be
overwritten by the coefficients. Use [`spinsph_transform`](@ref) for a
non-mutating function.

The optional `cache` argument can be used to speed up repeated calls
for inputs of the same size; see [`SphPlanCache`](@ref).

Use [`sph_points`](@ref) to caluclate the location of the points on
the sphere for the input array `F`.

Use [`spinsph_mode`](@ref) to calculate the location in the output
coefficient array for a particular `l`,`m` mode with spin weight `s`.

See also: [`spinsph_transform`](@ref), [`spinsph_evaluate!`](@ref),
[`sph_points`](@ref), [`spinsph_mode`](@ref)
"""
function spinsph_transform!(F::Array{Complex{Float64},2}, s::Int;
                            cache::SpinSphPlanCache{Complex{Float64}}=SpinSphPlanCache{Complex{Float64}}())
    N, M = size(F)
    @assert M > 0 && N > 0
    @assert M == 2 * N - 1
    P = get!(() -> plan_spinsph2fourier(F, s), cache.P, (s, N))
    PA = get!(() -> plan_spinsph_analysis(F, s), cache.PA, (s, N))
    C = F
    lmul!(PA, C)
    ldiv!(P, C)
    return C
end

export spinsph_transform
"""
    C = spinsph_transform(F::AbstractArray{Complex{Float64},2}, s::Int;
                          cache::SpinSphPlanCache{T}=SpinSphPlanCache{T}())
    C::Array{Complex{Float64},2}

Calculate the spin spherical harmonic transformation with spin weight
`s`. You can use [`spinsph_transform!`](@ref) for more efficient a
mutating function that overwrites its argument `F`.

The optional `cache` argument can be used to speed up repeated calls
for inputs of the same size; see [`SphPlanCache`](@ref).

Use [`sph_points`](@ref) to caluclate the location of the points on
the sphere for the input array `F`.

Use [`spinsph_mode`](@ref) to calculate the location in the output
coefficient array for a particular `l`,`m` mode with spin weight `s`.

# Sign convention

The coefficients refer to the spin-weighted spherical harmonics as
defined by [FastTransforms, section
"spinsph2fourier"](https://mikaelslevinsky.github.io/FastTransforms/transforms.html).
These differ by a sign from the [standard
ones](https://en.wikipedia.org/wiki/Spin-weighted_spherical_harmonics)
(which include the Condon-Shortley phase). To convert coefficients
between the two conventions, in either direction, multiply the `l`,`m`
mode by `(-1)^m` if `m ≥ -s`, and by `(-1)^s` if `m < -s`.

[`spinsph_evaluate`](@ref), [`spinsph_eth`](@ref), and
[`spinsph_ethbar`](@ref) use the same convention as this function.

See also: [`spinsph_transform!`](@ref), [`spinsph_evaluate`](@ref),
[`sph_points`](@ref), [`spinsph_mode`](@ref)
"""
function spinsph_transform(F::AbstractArray{Complex{Float64},2}, s::Int;
                           cache::SpinSphPlanCache{Complex{Float64}}=SpinSphPlanCache{Complex{Float64}}())
    return spinsph_transform!(Array(F), s; cache=cache)
end
function spinsph_transform(F::AbstractArray{Float64,2}, s::Int;
                           cache::SpinSphPlanCache{Complex{Float64}}=SpinSphPlanCache{Complex{Float64}}())
    F′ = Array{Complex{Float64}}(F)
    C′ = spinsph_transform(F′, s; cache=cache)
    C = coeff_complex2real(C′, s)
    return C
end
function spinsph_transform(F::AbstractArray{SVector{2,Float64},2}, s::Int;
                           cache::SpinSphPlanCache{Complex{Float64}}=SpinSphPlanCache{Complex{Float64}}())
    a2c(a) = Complex(a...)
    F′ = a2c.(F)
    C′ = spinsph_transform(F′, s; cache=cache)
    C = coeff_complex2vector(C′, s)
    return C
end

################################################################################

export spinsph_evaluate!
"""
    spinsph_evaluate!(C::Array{Complex{Float64},2}, s::Int;
                      cache::SpinSphPlanCache{T}=SpinSphPlanCache{T}())

Evaluate the spin spherical harmonic transformation with spin weight
`s` on points on the sphere. This is an in-place transform, i.e. the
array `C` will be overwritten by the point values. Use
[`spinsph_evaluate`](@ref) for a non-mutating function.

The optional `cache` argument can be used to speed up repeated calls
for inputs of the same size; see [`SphPlanCache`](@ref).

Use [`spinsph_mode`](@ref) to calculate the location in the input
coefficient array for a particular `l`,`m` mode with spin weight `s`.

Use [`sph_points`](@ref) to caluclate the location of the points on the
sphere in the output array `F`.

See also: [`spinsph_evaluate`](@ref), [`spinsph_transform!`](@ref),
[`spinsph_mode`](@ref), [`sph_points`](@ref)
"""
function spinsph_evaluate!(C::Array{Complex{Float64},2}, s::Int;
                           cache::SpinSphPlanCache{Complex{Float64}}=SpinSphPlanCache{Complex{Float64}}())
    N, M = size(C)
    @assert M > 0 && N > 0
    @assert M == 2 * N - 1
    P = get!(() -> plan_spinsph2fourier(C, s), cache.P, (s, N))
    PS = get!(() -> plan_spinsph_synthesis(C, s), cache.PS, (s, N))
    F = C
    lmul!(P, F)
    lmul!(PS, F)
    return F
end

export spinsph_evaluate
"""
    F = spinsph_evaluate(C::AbstractArray{Complex{Float64},2}, s::Int;
                         cache::SpinSphPlanCache{T}=SpinSphPlanCache{T}())
    F::Array{Complex{Float64},2}

Evaluate the spin spherical harmonic transformation with spin weight
`s` on points on the sphere. You can use [`spinsph_evaluate!`](@ref)
for more efficient a mutating function that overwrites its argument
`C`.

The optional `cache` argument can be used to speed up repeated calls
for inputs of the same size; see [`SphPlanCache`](@ref).

Use [`spinsph_mode`](@ref) to calculate the location in the input
coefficient array for a particular `l`,`m` mode with spin weight `s`.

Use [`sph_points`](@ref) to caluclate the location of the points on the
sphere in the output array `F`.

See also: [`spinsph_evaluate!`](@ref), [`spinsph_transform`](@ref),
[`spinsph_mode`](@ref), [`sph_points`](@ref)
"""
function spinsph_evaluate(C::AbstractArray{Complex{Float64},2}, s::Int;
                          cache::SpinSphPlanCache{Complex{Float64}}=SpinSphPlanCache{Complex{Float64}}())
    return spinsph_evaluate!(Array(C), s; cache=cache)
end
function spinsph_evaluate(C::AbstractArray{Float64,2}, s::Int;
                          cache::SpinSphPlanCache{Complex{Float64}}=SpinSphPlanCache{Complex{Float64}}())
    C′ = coeff_real2complex(C, s)
    F′ = spinsph_evaluate(C′, s; cache=cache)
    F = real.(F′)
    return F
end
function spinsph_evaluate(C::AbstractArray{SVector{2,Float64},2}, s::Int;
                          cache::SpinSphPlanCache{Complex{Float64}}=SpinSphPlanCache{Complex{Float64}}())
    # This function might be correct for other s as well, but I didn't
    # check
    @assert abs(s) == 1
    C′ = map(s -> Complex(s[1], s[2]), C)
    F′ = spinsph_evaluate(C′, s; cache=cache)
    F = map(c -> SVector(real(c), imag(c)), F′)
    return F::Array{SVector{2,Float64},2}
end

################################################################################

# Map coefficients `C` with spin weight `s` to coefficients with spin
# weight `s′`, multiplying each mode by `factor(l, m)`. Modes that do
# not exist for both spin weights are set to zero.
function map_spin_modes(factor, C::AbstractArray{Complex{Float64},2}, s::Int,
                        s′::Int)
    N, M = size(C)
    @assert M > 0 && N > 0
    @assert M == 2 * N - 1
    lmax = N - 1
    mmax = M ÷ 2

    C′ = zeros(Complex{Float64}, size(C))
    for l in max(abs(s′), abs(s)):(lmax + mmax), m in (-l):l
        if l - lmax ≤ abs(m) ≤ mmax
            C′[spinsph_mode(s′, l, m)] = factor(l, m) * C[spinsph_mode(s, l, m)]
        end
    end

    return C′
end

# The factors by which ð and ð̄ multiply the `l`,`m` mode when the
# spin-weighted spherical harmonics follow the standard sign convention
# (<https://en.wikipedia.org/wiki/Spin-weighted_spherical_harmonics>)
eth_factor(s::Int, l::Int, m::Int) = sqrt((l - s) * (l + s + 1))
ethbar_factor(s::Int, l::Int, m::Int) = -sqrt((l + s) * (l - s + 1))

# FastTransforms' spin-weighted spherical harmonics differ from the
# standard ones by a sign that depends on `s` and `m` (see
# `change_signs!`). These are the ratios of these signs for the spin
# weights `s` and `s ± 1`.
eth_sign(s::Int, m::Int) = ifelse(m ≥ -s, 1, -1)
ethbar_sign(s::Int, m::Int) = ifelse(m > -s, 1, -1)

# Apply ð and ð̄ to coefficients that follow the standard sign convention
function standard_eth(C::AbstractArray{Complex{Float64},2}, s::Int)
    return map_spin_modes((l, m) -> eth_factor(s, l, m), C, s, s + 1)
end
function standard_ethbar(C::AbstractArray{Complex{Float64},2}, s::Int)
    return map_spin_modes((l, m) -> ethbar_factor(s, l, m), C, s, s - 1)
end

################################################################################

export spinsph_eth
"""
    ðC = spinsph_eth(C::AbstractArray{Complex{Float64},2}, s::Int)
    ðC::Array{Complex{Float64},2}

Apply the differential operator ð ("eth") to the coefficients `C`.
This raises the spin weight `s` by 1. For a real function of spin
weight 0, this is equivalent to calculating the gradient.

For a function `f` with spin weight `s`, ð is defined as

    ð f = - (∂θ f + i / sin(θ) ∂ϕ f) + s cot(θ) f

Thus, for a real function `f` of spin weight 0, `-real(ð f)` and
`-imag(ð f)` are the `θ` and `ϕ` components of the gradient of `f`
with respect to an orthonormal basis.

Both `C` and `ðC` use the sign convention described in
[`spinsph_transform`](@ref). `spinsph_evaluate(ðC, s + 1)` is the
derivative of `spinsph_evaluate(C, s)`; no additional signs are
necessary. In this convention, the `l`,`m` mode is multiplied by
`+sqrt((l - s) * (l + s + 1))` if `m ≥ -s`, and by
`-sqrt((l - s) * (l + s + 1))` if `m < -s`.

This function is the converse of [`spinsph_ethbar`](@ref), which is a
derivative operator lowering the spin weight.

Use [`spinsph_mode`](@ref) to calculate the location in the output
coefficient array for a particular `l`,`m` mode with spin weight `s`.

See also: [`spinsph_ethbar`](@ref), [`spinsph_mode`](@ref)
"""
function spinsph_eth(C::AbstractArray{Complex{Float64},2}, s::Int)
    return map_spin_modes(C, s, s + 1) do l, m
        return eth_sign(s, m) * eth_factor(s, l, m)
    end
end
function spinsph_eth(C::AbstractArray{Float64,2}, s::Int)
    C′ = coeff_real2complex(C, s)
    ðC′ = spinsph_eth(C′, s)
    ðC = coeff_complex2vector(ðC′, s + 1)

    return ðC
end
function spinsph_eth(C::AbstractArray{SVector{2,Float64},2}, s::Int)
    C′ = coeff_vector2complex(C, s)

    ðC′ = spinsph_eth(C′, s)
    ðC = coeff_complex2real(ðC′, s + 1)

    return ðC
end

################################################################################

export spinsph_ethbar
"""
    ð̄C = spinsph_ethbar(C::AbstractArray{Complex{Float64},2}, s::Int)
    ð̄C::Array{Complex{Float64},2}

Apply the differential operator ð̄ ("eth-bar") to the coefficients `C`.
This lowers the spin weight `s` by 1. For a function of spin weight 1,
this is equivalent to calculating the divergence.

For a function `f` with spin weight `s`, ð̄ is defined as

    ð̄ f = - (∂θ f - i / sin(θ) ∂ϕ f) - s cot(θ) f

For a function `f` of spin weight 0, `ð̄ ð f = ð ð̄ f` is the Laplacian
of `f`.

Both `C` and `ð̄C` use the sign convention described in
[`spinsph_transform`](@ref). `spinsph_evaluate(ð̄C, s - 1)` is the
derivative of `spinsph_evaluate(C, s)`; no additional signs are
necessary. In this convention, the `l`,`m` mode is multiplied by
`-sqrt((l + s) * (l - s + 1))` if `m > -s`, and by
`+sqrt((l + s) * (l - s + 1))` if `m ≤ -s`.

This function is the converse of [`spinsph_eth`](@ref), which is a
derivative operator raising the spin weight.

Use [`spinsph_mode`](@ref) to calculate the location in the output
coefficient array for a particular `l`,`m` mode with spin weight `s`.

See also: [`spinsph_eth`](@ref), [`spinsph_mode`](@ref)
"""
function spinsph_ethbar(C::AbstractArray{Complex{Float64},2}, s::Int)
    return map_spin_modes(C, s, s - 1) do l, m
        return ethbar_sign(s, m) * ethbar_factor(s, l, m)
    end
end
function spinsph_ethbar(C::AbstractArray{Float64,2}, s::Int)
    C′ = coeff_real2complex(C, s)
    ðC′ = spinsph_ethbar(C′, s)
    ðC = coeff_complex2vector(ðC′, s - 1)

    return ðC
end
function spinsph_ethbar(C::AbstractArray{SVector{2,Float64},2}, s::Int)
    C′ = coeff_vector2complex(C, s)

    ðC′ = spinsph_ethbar(C′, s)
    ðC = coeff_complex2real(ðC′, s - 1)

    return ðC
end
