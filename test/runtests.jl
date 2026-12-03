using HyTool
using Test
using Random
using Statistics
using SpecialFunctions: besselk, expint

@testset "HyTool.jl" begin

    @testset "Laplace inversion" begin
        # Known transform pair: L{t} = 1/p^2
        F(p) = 1 / p^2
        t = [1.0, 5.0, 20.0, 100.0]
        @test stehfest(F, t) ≈ t rtol=1e-4
        @test dehoog(F, t) ≈ t rtol=1e-5
        @test stehfest(F, 10.0) ≈ 10.0 rtol=1e-4
        @test dehoog(F, 10.0) ≈ 10.0 rtol=1e-5
    end

    @testset "Theis (1935)" begin
        T, S, r, Q = 1e-3, 1e-4, 30.0, 0.05
        t = 10.0 .^ range(1, 4, length=40)

        s = theis(t, r, Q, T, S)
        @test all(>(0), s)
        @test issorted(s)                            # drawdown grows monotonically with time

        # scalar/vector dispatch agree
        @test theis(t[1], r, Q, T, S) ≈ s[1]

        # zero time returns zero, not NaN/Inf
        @test theis(0.0, r, Q, T, S) == 0.0

        # late time: Cooper-Jacob straight line Q/(4piT) ln(2.25Tt/(r^2 S))
        tl = 10.0 .^ range(3, 5, length=40)          # u < 0.05 throughout
        s_cj = Q / (4pi * T) .* log.(4exp(-Base.MathConstants.eulergamma) .* T .* tl ./ (r^2 * S))
        @test s_cj ≈ theis(tl, r, Q, T, S) rtol=1e-2
    end

    @testset "Theis with a straight boundary (image well)" begin
        T, S, r, Q = 1e-3, 1e-4, 30.0, 0.05
        t = 10.0 .^ range(1, 4, length=30)
        s0 = theis(t, r, Q, T, S)

        @test all(theis_no_flow(t, r, Q, T, S, 200.0) .>= s0)       # no-flow increases drawdown
        @test all(theis_constant_head(t, r, Q, T, S, 200.0) .<= s0) # constant head decreases it

        # far-away boundary has negligible effect
        @test theis_no_flow(t, r, Q, T, S, 1e6) ≈ s0 rtol=1e-6

        # guess -> fit recovers (T, S, ri)
        tf = 10.0 .^ range(1, 5, length=60)
        for (model, guess) in ((theis_no_flow, guess_theis_no_flow),
            (theis_constant_head, guess_theis_constant_head))
            sf = model(tf, r, Q, T, S, 200.0)
            fit = fit_model((x, p) -> model(x, r, Q, p...), tf, sf, guess(tf, sf, r, Q))
            @test fit.p.T ≈ T rtol=1e-4
            @test fit.p.S ≈ S rtol=1e-4
            @test fit.p.ri ≈ 200.0 rtol=1e-4
        end
    end

    @testset "Variable-rate superposition" begin
        T, S, r, Q = 1e-3, 1e-4, 30.0, 0.05
        t = 10.0 .^ range(1, 4, length=30)
        f(τ) = theis(τ, r, 1.0, T, S)

        # A single-step schedule reproduces the single-rate solution
        @test superpose(f, t, [t[end]], [Q]) ≈ theis(t, r, Q, T, S) atol=1e-10

        # A two-step schedule at a constant rate also does (Delta Q = 0)
        @test superpose(f, t, [t[15], t[end]], [Q, Q]) ≈ theis(t, r, Q, T, S) atol=1e-8

        # Variable-rate fit, from the schedule guess and from a given start with bounds
        t_end, Qs = [t[10], t[20], t[end]], [Q, 1.5Q, 0.8Q]
        s3 = superpose(f, t, t_end, Qs)
        model(x, p) = superpose(τ -> theis(τ, r, 1.0, p...), x, t_end, Qs)
        fit = fit_model(model, t, s3, guess_theis(t, s3, r, t_end, Qs))
        @test fit.p.T ≈ T rtol=1e-4
        @test fit.p.S ≈ S rtol=1e-4
        fit = fit_model(model, t, s3, [2T, S / 2]; lb=[T / 100, S / 100], ub=[100T, 100S])
        @test fit.p ≈ [T, S] rtol=1e-4
    end

    @testset "guess -> fit round-trip recovery (Theis)" begin
        Random.seed!(42)
        T, S, r, Q = 2.5e-3, 3e-4, 25.0, 0.08
        t = 10.0 .^ range(1, 4, length=60)
        s = theis(t, r, Q, T, S)
        s_noisy = s .+ 0.001 .* mean(s) .* randn(length(s))

        g = guess_theis(t, s_noisy, r, Q)
        @test g.T > 0 && g.S > 0

        fit = fit_model((x, p) -> theis(x, r, Q, p...), t, s_noisy, g)
        @test fit.p.T ≈ T rtol=0.05
        @test fit.p.S ≈ S rtol=0.2   # S is intrinsically less well resolved than T
        @test fit.rmse < 0.01 * mean(s)
        @test fit.converged
    end

    @testset "fit_model interface" begin
        T, S, r, Q = 1e-3, 1e-4, 30.0, 0.05
        t = 10.0 .^ range(1, 4, length=40)
        s = theis(t, r, Q, T, S)
        model(x, p) = theis(x, r, Q, p...)

        # NamedTuple in -> NamedTuple out (parameters and confidence intervals)
        fit = fit_model(model, t, s, (T=2T, S=S / 2))
        @test keys(fit.p) == (:T, :S)
        @test keys(fit.ci) == (:T, :S)
        @test fit.ci.T[1] <= fit.p.T <= fit.ci.T[2]
        @test fit.p.T ≈ T rtol=1e-4

        # vector in -> vector out
        fit = fit_model(model, t, s, [2T, S / 2])
        @test fit.p isa Vector{Float64}
        @test length(fit.ci) == 2

        # a start outside the bounds is clamped into them, with a warning unless warn = false
        lb, ub = [T / 10, S / 10], [10T, 10S]
        @test_logs (:warn, r"outside its bounds") match_mode=:any fit_model(model, t, s, [100T, S];
            lb, ub)
        fit = @test_logs fit_model(model, t, s, [100T, S]; lb, ub, warn=false)
        @test all(lb .<= fit.p .<= ub)
        @test fit.p ≈ [T, S] rtol=1e-4

        # a parameter stuck on a bound is reported
        @test_logs (:warn, r"ended on a bound") match_mode=:any fit_model(model, t, s, [T / 2, S];
            lb=[T / 10, S / 10], ub=[T / 2, 10S])

        # resampling a long record
        tl = 10.0 .^ range(1, 4, length=1000)
        fit = fit_model(model, tl, theis(tl, r, Q, T, S), [2T, S / 2]; resample=true)
        @test fit.p ≈ [T, S] rtol=1e-4
    end

    @testset "Logarithmic derivative" begin
        T, S, r, Q = 1e-3, 1e-4, 30.0, 0.05
        t = 10.0 .^ range(1, 4, length=50)
        s = theis(t, r, Q, T, S)

        td, sd = log_derivative(t, s; d=20)
        @test length(td) == length(sd) == 18
        @test all(>(0), sd)   # Theis derivative is positive everywhere
        # analytic log-derivative of Theis: Q/(4piT) exp(-u)
        @test sd ≈ Q / (4pi * T) .* exp.(-r^2 * S ./ (4T .* td)) rtol=0.05
        # late-time value approaches the plateau Q/(4piT)
        @test sd[end] ≈ Q / (4pi * T) rtol=0.05

        tc, sc, tdd, sdd = diagnostic_data(t, s)
        @test length(tc) == length(sc)
        @test length(tdd) == length(sdd)
        @test all(>(0), sdd)

        # PCHIP is shape-preserving: a step in monotone data gives no negative derivative
        ts, ss = collect(1.0:10.0), [1, 1, 1, 1, 2, 2, 2, 2, 2, 2.0]
        @test all(>=(0), log_derivative(ts, ss; d=40)[2])
    end

    @testset "Data utilities" begin
        t = [1.0, 2.0, 2.0, -1.0, 5.0, NaN, 10.0]
        s = [0.1, 0.2, 0.2, 0.3, NaN, 0.4, 0.6]
        tc, sc = clean_data(t, s)
        @test all(>(0), tc)
        @test all(isfinite, sc)
        @test length(unique(tc)) == length(tc)

        # unsorted data is sorted, t = 0 becomes 1e-5, the first of repeated times is kept
        tc, sc = clean_data([3.0, 0.0, 1.0, 3.0], [0.3, 0.05, 0.1, 0.4])
        @test tc == [1e-5, 1.0, 3.0]
        @test sc == [0.05, 0.1, 0.3]

        x = collect(1.0:10.0)
        y = 2 .* x
        xs, ys = select_data(x, y, 3.0, 7.0)
        @test all(3.0 .< xs .<= 7.0)

        xr = 10.0 .^ range(0, 3, length=100)
        yr = 2 .* xr
        xs2, ys2 = resample_data(xr, yr, 10)
        @test length(xs2) <= 10
        @test ys2 ≈ 2 .* xs2
    end

    @testset "Agarwal / Birsoy time transforms" begin
        T, S, r, Q = 1e-3, 1e-4, 30.0, 0.05
        tp = 5000.0

        # residual drawdown during recovery of a single-rate test, by superposition
        tr = 10.0 .^ range(0, 3, length=30)
        sr = theis(tp .+ tr, r, Q, T, S) .- theis(tp, r, Q, T, S) .+ theis(tr, r, Q, T, S)
        ta, sa = agarwal_time(tr, sr, tp)
        @test length(ta) == length(unique(ta))
        @test issorted(ta)
        @test ta ≈ tp .* tr ./ (tp .+ tr)

        # A schedule with one pumping step then recovery gives the same equivalent time
        ta2, sa2 = agarwal_time(tr, sr, [tp, tp + tr[end]], [Q, 0.0])
        @test ta2 ≈ ta
        @test sa2 ≈ sa

        # Birsoy time on a constant-rate schedule reduces to the ordinary (t, s/Q) pair
        t = 10.0 .^ range(1, 4, length=40)
        s = theis(t, r, Q, T, S)
        tb, sb = birsoy_time(t, s, [t[end]], [Q])
        @test tb ≈ sort(t)
        @test sb ≈ s[sortperm(t)] ./ Q
    end

    @testset "Hantush-Jacob (1955)" begin
        T, S, B, r, Q = 1e-3, 1e-4, 500.0, 30.0, 0.05
        t = 10.0 .^ range(1, 4, length=40)
        s = hantush_jacob(t, r, Q, T, S, B)
        @test all(>(0), s)
        @test issorted(s)
        # A very large leakage factor (B -> infinity) reduces to Theis
        @test hantush_jacob(t, r, Q, T, S, 1e8) ≈ theis(t, r, Q, T, S) rtol=1e-3

        fit = fit_model((x, p) -> hantush_jacob(x, r, Q, p...), t, s, guess_hantush_jacob(t, s, r, Q))
        @test fit.p.T ≈ T rtol=0.05
        @test fit.p.S ≈ S rtol=0.1
        @test fit.p.B ≈ B rtol=0.2
    end

    @testset "Warren-Root (1963) double porosity" begin
        r, Q = 30.0, 0.05
        T, Sf, Sm, λ = 1e-3, 1e-4, 1e-3, 0.1
        t = 10.0 .^ range(-3, 5, length=100)
        s = warren_root(t, r, Q, T, Sf, Sm, λ)
        # earliest times underflow to ~0 with tiny Stehfest sign noise; test where resolvable
        @test all(>(0), s[s .> 1e-6])
        # As lambda -> 0 the early-time response is Theis on Sf
        i_early = findfirst(>(1e-2), theis(t, r, Q, T, Sf))
        s_nolambda = warren_root(t, r, Q, T, Sf, Sm, 1e-12)
        @test s_nolambda[i_early] ≈ theis(t[i_early], r, Q, T, Sf) rtol=0.02

        # the guess can be a poor start for some regimes; it should at least be physical
        g = guess_warren_root(t, s, r, Q)
        @test keys(g) == (:T, :Sf, :Sm, :λ)
        @test g.T > 0 && g.Sf > 0 && g.λ > 0

        # The fit recovers the true parameters when started from them
        fit = fit_model((x, p) -> warren_root(x, r, Q, p...), t, s, (T=T, Sf=Sf, Sm=Sm, λ=λ))
        @test fit.p.T ≈ T rtol=1e-3
        @test fit.p.Sf ≈ Sf rtol=1e-3
        @test fit.p.Sm ≈ Sm rtol=1e-3
        @test fit.p.λ ≈ λ rtol=1e-3
    end

    @testset "Warren-Root + wellbore storage" begin
        Q, rw = 0.05, 0.1
        T, Sf, Sm, λ, Cd = 1e-3, 1e-4, 1e-3, 0.1, 50.0
        t = 10.0 .^ range(-3, 5, length=100)
        s = warren_root_wbs(t, Q, rw, T, Sf, Sm, λ, Cd)
        @test all(>(0), s)
        @test keys(guess_warren_root_wbs(t, s, Q, rw)) == (:T, :Sf, :Sm, :λ, :Cd)

        fit = fit_model((x, p) -> warren_root_wbs(x, Q, rw, p...), t, s,
            (T=T, Sf=Sf, Sm=Sm, λ=λ, Cd=Cd))
        @test fit.p.T ≈ T rtol=1e-3
        @test fit.p.Cd ≈ Cd rtol=1e-2
    end

    @testset "Boulton (1963) delayed yield" begin
        r, Q = 30.0, 0.05
        T, S, omega, phi = 1e-3, 1e-4, 5e-3, 1e-3
        t = 10.0 .^ range(-2, 5, length=80)
        s = boulton(t, r, Q, T, S, omega, phi)
        @test all(>(0), s[s .> 1e-6])
        @test issorted(s[s .> 1e-6])
        @test keys(guess_boulton(t, s, r, Q)) == (:T, :S, :omega, :phi)

        fit = fit_model((x, p) -> boulton(x, r, Q, p...), t, s, (T=T, S=S, omega=omega, phi=phi))
        @test fit.p.T ≈ T rtol=1e-3
        @test fit.p.omega ≈ omega rtol=1e-2
    end

    @testset "Papadopulos-Cooper (1967) large-diameter well" begin
        Q, rw = 0.05, 0.1
        T, S, Cd = 1e-3, 1e-4, 30.0
        t = 10.0 .^ range(-1, 4, length=60)
        s = papadopulos_cooper(t, Q, rw, T, S, Cd)
        @test all(>(0), s)
        @test keys(guess_papadopulos_cooper(t, s, Q, rw)) == (:T, :S, :Cd)

        fit = fit_model((x, p) -> papadopulos_cooper(x, Q, rw, p...), t, s, (T=T, S=S, Cd=Cd))
        @test fit.p.T ≈ T rtol=1e-3
        @test fit.p.S ≈ S rtol=1e-2
        @test fit.p.Cd ≈ Cd rtol=1e-2
    end

    @testset "Barker (1988) general radial flow" begin
        r, Q, rw = 30.0, 0.05, 0.1
        T, S = 1e-3, 1e-4

        # n = 2 (radial flow) reduces to Theis
        t = 10.0 .^ range(1, 4, length=40)
        @test barker(t, r, Q, rw, T, S, 2.0) ≈ theis(t, r, Q, T, S) rtol=1e-2

        n = 2.3
        s = barker(t, r, Q, rw, T, S, n)
        fit = fit_model((x, p) -> barker(x, r, Q, rw, p...), t, s, guess_barker(t, s, r, Q))
        @test fit.p.T ≈ T rtol=0.05
        @test fit.p.S ≈ S rtol=0.1
        @test fit.p.n ≈ n rtol=0.05
    end

    @testset "Gringarten-Ramey (1974) vertical fracture" begin
        Q = 0.05
        T, Sxf2 = 1e-3, 5e-3
        t = 10.0 .^ range(1, 4.3, length=60)
        s = gringarten(t, Q, T, Sxf2)
        @test all(>(0), s)
        @test issorted(s)

        fit = fit_model((x, p) -> gringarten(x, Q, p...), t, s, guess_gringarten(t, s, Q))
        @test fit.p.T ≈ T rtol=0.01
        @test fit.p.Sxf2 ≈ Sxf2 rtol=0.05
    end

    @testset "Agarwal, Al-Hussainy & Ramey (1970) wellbore storage + skin" begin
        r, Q, rw, rc = 30.0, 0.05, 0.1, 0.15
        T, S, skin = 1e-3, 1e-4, 3.0
        t = 10.0 .^ range(-1, 4, length=60)
        s = agarwal(t, r, Q, rw, rc, T, S, skin)
        @test all(>=(0), s)   # negative Laplace-inversion artifacts are clamped to 0
        @test keys(guess_agarwal(t, s, Q, rw)) == (:T, :S, :skin)

        fit = fit_model((x, p) -> agarwal(x, r, Q, rw, rc, p...), t, s, (T=T, S=S, skin=skin))
        @test fit.p.T ≈ T rtol=1e-2
        @test fit.p.S ≈ S rtol=0.1
        @test fit.p.skin ≈ skin rtol=0.2
    end

    @testset "Cooper-Bredehoeft-Papadopulos (1967) slug test" begin
        rw, rc = 0.1, 0.15
        T, S = 1e-3, 1e-2
        t = 10.0 .^ range(-1, 4, length=60)
        s = cooper_slug(t, rw, rc, T, S)
        @test all(x -> 0 < x < 1, s)            # normalized head ratio
        @test issorted(s, rev=true)              # monotonically decaying

        fit = fit_model((x, p) -> cooper_slug(x, rw, rc, p...), t, s, guess_cooper_slug(t, s, rw, rc))
        @test fit.p.T ≈ T rtol=1e-2
        @test fit.p.S ≈ S rtol=1e-2
    end

    @testset "Neuzil (1982) pulse test" begin
        rw, Ceff, Vs = 0.1, 5e-6, 1.0
        T, S = 1e-3, 1e-2
        t = 10.0 .^ range(-1, 4, length=60)
        s = neuzil_pulse(t, rw, Ceff, Vs, T, S)
        @test all(x -> 0 < x < 1, s)
        @test issorted(s, rev=true)

        # Same dimensionless kernel as the slug test, given the equivalent Cd and t0
        Sw = Vs * Ceff * 1000.0 * 9.80
        Cd = 0.5 * Sw / (S * pi * rw^2)
        t0 = 0.5 * Sw / (pi * T)
        @test s ≈ HyTool._slug(Cd, t ./ t0)

        fit = fit_model((x, p) -> neuzil_pulse(x, rw, Ceff, Vs, p...), t, s,
            guess_neuzil(t, s, rw, Ceff, Vs))
        @test fit.p.T ≈ T rtol=1e-2
        @test fit.p.S ≈ S rtol=1e-2
    end

    @testset "Hvorslev (1951) slug test" begin
        rc = 0.15
        T = 1e-3
        t = 10.0 .^ range(-1, 4, length=60)
        s = hvorslev(t, rc, T)
        @test all(x -> 0 <= x < 1, s)   # exp(-t/t0) underflows to exactly 0 at the latest times
        @test issorted(s, rev=true)
        @test s ≈ exp.(.-t .* (2T / rc^2))       # t0 = rc²/2T

        fit = fit_model((x, p) -> hvorslev(x, rc, p...), t, s, guess_hvorslev(t, s, rc))
        @test fit.p.T ≈ T rtol=1e-3
    end

    @testset "Papadopulos-Cooper (1967) aquifer, single storativity" begin
        r, Q, rw, rc = 30.0, 0.05, 0.1, 0.15
        T, S = 1e-3, 1e-4
        t = 10.0 .^ range(0, 4, length=60)
        s = papadopulos_cooper_aquifer(t, r, Q, rw, rc, T, S)
        @test all(>(0), s[s .> 1e-6])
        @test issorted(s[s .> 1e-6])

        fit = fit_model((x, p) -> papadopulos_cooper_aquifer(x, r, Q, rw, rc, p...), t, s,
            guess_papadopulos_cooper_aquifer(t, s, r, Q))
        @test fit.p.T ≈ T rtol=1e-2
        @test fit.p.S ≈ S rtol=1e-2
    end

    @testset "Papadopulos-Cooper (1967) aquifer, two storativities" begin
        r, Q, rc = 30.0, 0.05, 0.15
        T, S, Cd = 1e-3, 1e-4, 500.0
        t = 10.0 .^ range(0, 4, length=60)
        s = papadopulos_cooper_two_storativity(t, r, Q, rc, T, S, Cd)
        @test all(>(0), s[s .> 1e-6])
        @test keys(guess_papadopulos_cooper_two_storativity(t, s, r, Q)) == (:T, :S, :Cd)

        fit = fit_model((x, p) -> papadopulos_cooper_two_storativity(x, r, Q, rc, p...), t, s,
            (T=T, S=S, Cd=Cd))
        @test fit.p.T ≈ T rtol=1e-2
        @test fit.p.S ≈ S rtol=1e-1
    end

    @testset "Delay, Porel & Bernard (2004) fractal" begin
        r, Q = 30.0, 0.05
        T, S, alpha, gamma = 1e-3, 1e-4, 0.3, 0.2
        t = 10.0 .^ range(0, 4, length=60)
        s = delay_fractal(t, r, Q, T, S, alpha, gamma)
        @test all(isfinite, s)
        @test issorted(s[end - 10:end])   # monotonic once past the early-time sign change
        @test keys(guess_delay_fractal(t, s, r, Q)) == (:T, :S, :alpha, :gamma)

        # alpha = gamma = 0 reduces exactly to the Cooper-Jacob straight line
        s_cj = Q / (4pi * T) .* log.(4exp(-Base.MathConstants.eulergamma) .* T .* t ./ (r^2 * S))
        @test delay_fractal(t, r, Q, T, S, 0.0, 0.0) ≈ s_cj

        # parameters trade off, so check the fit quality rather than exact recovery
        fit = fit_model((x, p) -> delay_fractal(x, r, Q, p...), t, s,
            (T=T, S=S, alpha=alpha, gamma=gamma); warn=false)
        @test fit.rmse < 0.02 * (maximum(s) - minimum(s))
    end

    @testset "Jacob & Lohman (1952) constant-head test" begin
        rw = 0.1
        T, S, s0 = 1e-3, 1e-4, 5.0
        t = 10.0 .^ range(0, 4, length=60)
        q = jacob_lohman(t, rw, s0, T, S)
        @test all(>(0), q)
        @test issorted(q, rev=true)   # discharge declines as the test progresses

        fit = fit_model((x, p) -> jacob_lohman(x, rw, s0, p...), t, q, guess_jacob_lohman(t, q, rw, s0))
        @test fit.p.T ≈ T rtol=1e-2
        @test fit.p.S ≈ S rtol=1e-2
    end

    @testset "Eden & Hazel (1973) step-drawdown" begin
        t_end, Q = [3000.0, 6000.0, 9000.0], [0.01, 0.02, 0.03]
        t = collect(range(10.0, 9000.0, length=90))
        Hn, step = HyTool._reduced_time(t, t_end, Q)
        @test all(in(1:3), step)                 # 1-based step indices
        @test issorted(step)

        a, A = 0.001, [0.1, 0.15, 0.25]
        s = eden_hazel(t, t_end, Q, a, A)

        # s = a*Hn + A[step] is linear in (a, A): the fit is exact on noiseless data
        fit = fit_eden_hazel(t, s, t_end, Q)
        @test fit.a ≈ a rtol=1e-8
        @test fit.A ≈ A rtol=1e-8
        @test fit.T ≈ log(10) / (4pi * a) rtol=1e-8

        # well_loss_coefficients recovers (B, C) exactly when A was generated from them
        B_true, C_true = 50.0, 20.0
        A_from_loss = B_true .* Q .^ 2 .+ C_true .* Q
        B, C = well_loss_coefficients(Q, A_from_loss)
        @test B ≈ B_true rtol=1e-8
        @test C ≈ C_true rtol=1e-8
    end

    @testset "Two parallel boundaries (constant-head + no-flow)" begin
        # observation point inside the strip (well at the origin, constant-head boundary at
        # x = dd, no-flow boundary at x = dd - 1)
        t = 10.0 .^ range(-2, 2, length=40)
        sd = two_boundaries_dls(-0.25, 0.25, 0.5, t)
        @test all(>(0), sd)
        # Before the boundaries are felt: Theis (dimensionless 0.5·E1(1/(4td)))
        @test sd[1:8] ≈ 0.5 .* expint.(0.25 ./ t[1:8]) rtol=1e-6
        # Late time: the constant-head boundary imposes a steady state, below Theis
        @test sd[end] ≈ sd[end - 1] rtol=1e-4
        @test sd[end] < 0.5 * expint(0.25 / t[end])
    end

    @testset "Steady-state formulas" begin
        @testset "Thiem (1906)" begin
            Q, r1, r2 = 0.05, 5.0, 20.0
            T_true = 1e-2
            s1 = 1.0
            s2 = s1 - Q / (2 * pi * T_true) * log(r2 / r1)
            @test thiem_transmissivity(Q, s1, s2, r1, r2) ≈ T_true rtol=1e-10

            r = [5.0, 10.0, 20.0, 40.0]
            s = [Q / (2 * pi * T_true) * log(40.0 / ri) for ri in r]  # consistent synthetic set
            fit = thiem_fit(Q, r, s)
            @test fit.T ≈ T_true rtol=1e-6
            @test fit.Ri ≈ 40.0 rtol=1e-6
        end

        @testset "Moye (1967)" begin
            T = moye_transmissivity(0.05, 1.0, 10.0, 0.1)
            @test T > 0 && isfinite(T)
            @test T ≈ 0.05 * (1 + log(10.0 / (2 * 0.1))) / (2pi * 1.0) rtol=1e-12
        end

        @testset "Lei (1999) tunnel discharge" begin
            q = lei_discharge(1e-3, 100.0, 1.0)
            @test q > 0
            # Discharge is proportional to T at fixed geometry
            @test lei_discharge(2e-3, 100.0, 1.0) ≈ 2q
        end

        @testset "Two boundaries, steady discharge" begin
            q = two_boundaries_discharge(1e-3, 100.0, 50.0, 0.5)
            @test q > 0 && isfinite(q)
        end

        @testset "de Glee (1930)" begin
            Q, T_true, c_true = 0.05, 1e-3, 1e7
            r = [5.0, 10.0, 20.0, 40.0]
            s = Q / (2 * pi * T_true) .* besselk.(0, r ./ sqrt(T_true * c_true))
            fit = deglee_fit(Q, r, s)
            @test fit.T ≈ T_true rtol=1e-2
            @test fit.c ≈ c_true rtol=1e-2
        end
    end

end
