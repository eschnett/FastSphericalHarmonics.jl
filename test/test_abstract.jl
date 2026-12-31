# The `ash_*` functions use the standard sign convention for spin-weighted
# spherical harmonics

@testset "Standard spin-weighted spherical harmonics" begin
    # For s=0 these are the usual spherical harmonics with Condon-Shortley
    # phase
    θ, ϕ = 0.6, 0.7
    @test standard_sYlm(0, 1, 0, θ, ϕ) ≈ sqrt(3 / 4π) * cos(θ)
    @test standard_sYlm(0, 1, 1, θ, ϕ) ≈ -sqrt(3 / 8π) * sin(θ) * cis(ϕ)
    @test standard_sYlm(0, 1, -1, θ, ϕ) ≈ sqrt(3 / 8π) * sin(θ) * cis(-ϕ)
end

@testset "Abstract interface: simple modes (s=$s)" for s in -3:3
    T = Complex{Float64}
    lmax = 10
    Θ = ash_thetas(lmax)
    Φ = ash_phis(lmax)

    lmax_test = 4
    for l in abs(s):lmax_test, m in (-l):l
        F = T[standard_sYlm(s, l, m, θ, ϕ) for θ in Θ, ϕ in Φ]
        C = ash_transform(F, s, lmax)
        @test C ≈ unit(ash_mode_index(s, l, m, lmax), size(C))
        F′ = ash_evaluate(C, s, lmax)
        @test F′ ≈ F
    end
end

@testset "Abstract interface: eth and ethbar (s=$s)" for s in -3:3
    T = Complex{Float64}
    lmax = 10
    sz = ash_nmodes(lmax)

    lmax_test = 4
    for l in abs(s):lmax_test, m in (-l):l
        C = zeros(T, sz)
        C[ash_mode_index(s, l, m, lmax)] = 1

        # ð sYlm = +√((l-s)(l+s+1)) s+1Ylm
        ðC₀ = zeros(T, sz)
        if l ≥ abs(s + 1)
            α = sqrt((l - s) * (l + s + 1))
            ðC₀[ash_mode_index(s + 1, l, m, lmax)] = α
        end
        @test ash_eth(C, s, lmax) ≈ ðC₀
        ðC = similar(C)
        @test ash_eth!(ðC, C, s, lmax) === ðC
        @test ðC ≈ ðC₀

        # ð̄ sYlm = -√((l+s)(l-s+1)) s-1Ylm
        ð̄C₀ = zeros(T, sz)
        if l ≥ abs(s - 1)
            α = -sqrt((l + s) * (l - s + 1))
            ð̄C₀[ash_mode_index(s - 1, l, m, lmax)] = α
        end
        @test ash_ethbar(C, s, lmax) ≈ ð̄C₀
        ð̄C = similar(C)
        @test ash_ethbar!(ð̄C, C, s, lmax) === ð̄C
        @test ð̄C ≈ ð̄C₀
    end
end

@testset "Abstract interface: analytic derivatives" begin
    lmax = 10
    Θ = ash_thetas(lmax)
    Φ = ash_phis(lmax)
    sample(f) = Complex{Float64}[f(θ, ϕ) for θ in Θ, ϕ in Φ]

    # Apply up to three derivatives to a function with spin weight 0.
    # `true` stands for ð, `false` for ð̄.
    for f in (generic_real, generic_complex), n in 1:3,
        ops in Iterators.product(ntuple(_ -> (true, false), n)...)
        s = 0
        g = f
        C = ash_transform(sample(f), s, lmax)
        for op in ops
            g = op ? ð(g, s) : ð̄(g, s)
            C = op ? ash_eth(C, s, lmax) : ash_ethbar(C, s, lmax)
            s += op ? 1 : -1
        end
        @test ash_evaluate(C, s, lmax) ≈ sample(g)
    end
end
