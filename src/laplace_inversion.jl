# Numerical inverse Laplace transforms, for the models that are only known in the Laplace domain.

"""
    stehfest(F, t; N = 12)

Numerical inverse Laplace transform by the Stehfest (1970) algorithm.
# Arguments
    - `F`: Laplace-domain function `F(p)`, `p` real
    - `t`: Time, scalar or vector (> 0)
    - `N`: Number of terms (even); larger is more accurate but more sensitive to round-off
# Output
    - `f(t)`, same shape as `t`
# Reference
    - Stehfest, H. (1970). Algorithm 368: Numerical inversion of Laplace transforms [D5].
        Communications of the ACM, 13(1), 47-49.
"""
function stehfest(F, t; N::Int=12)
    V = N == 12 ? _STEHFEST_12 : N == 16 ? _STEHFEST_16 : _stehfest_weights(N)
    f(ti) = log(2) / ti * sum(V[i] * F(i * log(2) / ti) for i in 1:N)
    return f.(t)
end

# The weights depend only on N; the two values used by the models are computed once.
function _stehfest_weights(N::Int)
    iseven(N) || throw(ArgumentError("N must be even, got $N"))
    half = N ÷ 2
    V = zeros(N)
    for i in 1:N
        vi = zero(BigFloat)
        for k in fld(i + 1, 2):min(i, half)
            K = big(k)
            vi += K^half * factorial(2K) / (factorial(big(half) - K) * factorial(K) *
                  factorial(K - 1) * factorial(big(i) - K) * factorial(2K - big(i)))
        end
        V[i] = Float64((-1.0)^(half + i) * vi)
    end
    return V
end
const _STEHFEST_12 = _stehfest_weights(12)
const _STEHFEST_16 = _stehfest_weights(16)

"""
    dehoog(F, t; alpha = 0.0, tol = 1e-9, M = 20)

Numerical inverse Laplace transform by the de Hoog, Knight & Stokes (1982) algorithm. Slower than
[`stehfest`](@ref) but accepts a complex `F` and stays accurate over many decades of time (`t` is
split into one segment per decade).
# Arguments
    - `F`: Laplace-domain function `F(p)`, `p` complex
    - `t`: Time, scalar or vector (> 0)
    - `alpha`: Largest pole of `F`
    - `tol`: Numerical tolerance
    - `M`: Number of terms (2M + 1 are used)
# Output
    - `f(t)`, same shape as `t`
# Reference
    - de Hoog, F.R., Knight, J.H., & Stokes, A.N. (1982). An improved method for numerical
        inversion of Laplace transforms. SIAM Journal on Scientific and Statistical Computing,
        3(3), 357-366.
"""
function dehoog(F, t::AbstractVector; alpha::Real=0.0, tol::Real=1e-9, M::Int=20)
    tf = float.(t)
    f = zeros(length(tf))
    logt = log10.(tf)
    for ilogt in floor(Int, minimum(logt)):ceil(Int, maximum(logt))
        idx = findall(x -> ilogt <= x < ilogt + 1, logt)
        isempty(idx) || (f[idx] .= _dehoog_segment(F, tf[idx], float(alpha), float(tol), M))
    end
    return f
end
dehoog(F, t::Real; kwargs...) = dehoog(F, [t]; kwargs...)[1]

function _dehoog_segment(F, tseg::Vector{Float64}, alpha::Float64, tol::Float64, M::Int)
    T = maximum(tseg) * 2
    gamma = alpha - log(tol) / (2T)
    nt = length(tseg)

    s = gamma .+ (im * pi / T) .* (0:(2M))
    a = ComplexF64.(F.(s))
    a[1] = a[1] / 2

    e = zeros(ComplexF64, 2M + 1, M + 1)
    q = zeros(ComplexF64, 2M, M + 1)
    q[:, 2] .= a[2:(2M + 1)] ./ a[1:(2M)]
    for r in 2:(M + 1)
        len_e = 2 * (M - r + 1) + 1
        e[1:len_e, r] .= q[2:(len_e + 1), r] .- q[1:len_e, r] .+ e[2:(len_e + 1), r - 1]
        if r < M + 1
            len_q = 2 * (M - r) + 2
            q[1:len_q, r + 1] .= q[2:(len_q + 1), r] .* e[2:(len_q + 1), r] ./ e[1:len_q, r]
        end
    end

    d = zeros(ComplexF64, 2M + 1)
    d[1] = a[1]
    d[2:2:(2M)] .= -q[1, 2:(M + 1)]
    d[3:2:(2M + 1)] .= -e[1, 2:(M + 1)]

    A = zeros(ComplexF64, 2M + 2, nt)
    B = zeros(ComplexF64, 2M + 2, nt)
    A[2, :] .= d[1]
    B[1, :] .= 1
    B[2, :] .= 1
    z = exp.(im * pi .* tseg ./ T)
    for n in 3:(2M + 2)
        A[n, :] .= A[n - 1, :] .+ d[n - 1] .* z .* A[n - 2, :]
        B[n, :] .= B[n - 1, :] .+ d[n - 1] .* z .* B[n - 2, :]
    end

    h2M = 0.5 .* (1 .+ (d[2M] - d[2M + 1]) .* z)
    R2Mz = -h2M .* (1 .- sqrt.(1 .+ d[2M + 1] .* z ./ h2M .^ 2))
    A[2M + 2, :] .= A[2M + 1, :] .+ R2Mz .* A[2M, :]
    B[2M + 2, :] .= B[2M + 1, :] .+ R2Mz .* B[2M, :]

    return (1 / T) .* exp.(gamma .* tseg) .* real.(A[2M + 2, :] ./ B[2M + 2, :])
end
