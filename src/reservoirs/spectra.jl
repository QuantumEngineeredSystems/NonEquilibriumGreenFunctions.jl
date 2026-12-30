"""
    AbstractSpectralDensity

Abstract supertype for fermionic lead hybridization spectra and bosonic bath
spectral densities.
"""
abstract type AbstractSpectralDensity end

"""
    WideBand(gamma::Real)

Frequency-independent wide-band spectral density with constant level width `gamma >= 0`.

Gives `spectral_density(spec, ω) = gamma` and causal retarded hybridization
`hybridization_retarded(spec, ω) = -im * gamma / 2`.
"""
struct WideBand{T <: Real} <: AbstractSpectralDensity
    gamma::T
    function WideBand{T}(gamma::T) where {T <: Real}
        (gamma >= zero(T) && isfinite(gamma)) ||
            throw(ArgumentError("WideBand gamma must be finite and non-negative, got $gamma"))
        return new{T}(gamma)
    end
end

WideBand(gamma::T) where {T <: Real} = WideBand{float(T)}(float(gamma))

"""
    LorentzianBand(gamma::Real, width::Real; center::Real = 0.0)

Lorentzian lead spectral density with peak level width `gamma >= 0`, half-width
at half-maximum `width > 0`, and band center `center`:

    Γ(ω) = gamma * width^2 / ((ω - center)^2 + width^2)

Its causal retarded hybridization is

    Σ^R(ω) = (gamma * width / 2) / (ω - center + im * width)

which satisfies `-2 * imag(Σ^R(ω)) == Γ(ω)` and admits an exact single-pseudomode
representation via [`pseudomodes`](@ref).
"""
struct LorentzianBand{T <: Real} <: AbstractSpectralDensity
    gamma::T
    width::T
    center::T
    function LorentzianBand{T}(gamma::T, width::T, center::T) where {T <: Real}
        (gamma >= zero(T) && isfinite(gamma)) ||
            throw(ArgumentError("LorentzianBand gamma must be finite and non-negative, got $gamma"))
        (width > zero(T) && isfinite(width)) ||
            throw(ArgumentError("LorentzianBand width must be finite and positive, got $width"))
        isfinite(center) ||
            throw(ArgumentError("LorentzianBand center must be finite, got $center"))
        return new{T}(gamma, width, center)
    end
end

function LorentzianBand(gamma::Real, width::Real; center::Real = 0.0)
    g, w, c = promote(float(gamma), float(width), float(center))
    return LorentzianBand{typeof(g)}(g, w, c)
end

"""
    OhmicDrude(gamma::Real, omega_cutoff::Real)

Ohmic bosonic bath spectral density with Drude-Lorentz cutoff `omega_cutoff > 0`
and damping strength `gamma >= 0`:

    J(ω) = gamma * ω / (1 + (ω / omega_cutoff)^2)   for ω >= 0, and 0 for ω < 0.

Its causal damping kernel is `γ̃(ω) = gamma * omega_cutoff / (omega_cutoff - im * ω)`,
satisfying `ω * real(γ̃(ω)) == J(ω)` for `ω >= 0`.
"""
struct OhmicDrude{T <: Real} <: AbstractSpectralDensity
    gamma::T
    omega_cutoff::T
    function OhmicDrude{T}(gamma::T, omega_cutoff::T) where {T <: Real}
        (gamma >= zero(T) && isfinite(gamma)) ||
            throw(ArgumentError("OhmicDrude gamma must be finite and non-negative, got $gamma"))
        (omega_cutoff > zero(T) && isfinite(omega_cutoff)) ||
            throw(ArgumentError("OhmicDrude omega_cutoff must be finite and positive, got $omega_cutoff"))
        return new{T}(gamma, omega_cutoff)
    end
end

function OhmicDrude(gamma::Real, omega_cutoff::Real)
    g, wc = promote(float(gamma), float(omega_cutoff))
    return OhmicDrude{typeof(g)}(g, wc)
end

"""
    UnderdampedMode(coupling::Real, omega0::Real, damping::Real)

Underdamped Brownian-oscillator bosonic spectral density with coupling strength
`coupling`, mode frequency `omega0 > 0`, and linewidth `damping > 0`:

    J(ω) = 2 * coupling^2 * damping * ω / ((ω^2 - omega0^2)^2 + (damping * ω)^2)   (ω >= 0)

Its causal damping kernel is

    γ̃(ω) = 2 * coupling^2 * (damping - im * ω) / (omega0^2 * (omega0^2 - ω^2 - im * damping * ω))

which is analytic in the upper half-plane and satisfies `ω * real(γ̃(ω)) == J(ω)`
for all `ω >= 0`.
"""
struct UnderdampedMode{T <: Real} <: AbstractSpectralDensity
    coupling::T
    omega0::T
    damping::T
    function UnderdampedMode{T}(coupling::T, omega0::T, damping::T) where {T <: Real}
        isfinite(coupling) ||
            throw(ArgumentError("UnderdampedMode coupling must be finite, got $coupling"))
        (omega0 > zero(T) && isfinite(omega0)) ||
            throw(ArgumentError("UnderdampedMode omega0 must be finite and positive, got $omega0"))
        (damping > zero(T) && isfinite(damping)) ||
            throw(ArgumentError("UnderdampedMode damping must be finite and positive, got $damping"))
        return new{T}(coupling, omega0, damping)
    end
end

function UnderdampedMode(coupling::Real, omega0::Real, damping::Real)
    g, w0, k = promote(float(coupling), float(omega0), float(damping))
    return UnderdampedMode{typeof(g)}(g, w0, k)
end

"""
    TabulatedSpectrum(frequencies::AbstractVector{<:Real}, values::AbstractVector{<:Real})

Tabulated non-negative spectral density on a strictly increasing frequency grid,
evaluated by piecewise-linear interpolation inside `[frequencies[1], frequencies[end]]`
and zero outside.
"""
struct TabulatedSpectrum{T <: Real, V <: AbstractVector{T}} <: AbstractSpectralDensity
    frequencies::V
    values::V
    function TabulatedSpectrum{T, V}(frequencies::V, values::V) where {T <: Real, V <: AbstractVector{T}}
        n = length(frequencies)
        n == length(values) ||
            throw(ArgumentError("TabulatedSpectrum frequencies and values must have equal length, got $n and $(length(values))"))
        n >= 2 ||
            throw(ArgumentError("TabulatedSpectrum requires at least 2 grid points, got $n"))
        all(isfinite, frequencies) ||
            throw(ArgumentError("TabulatedSpectrum frequencies must be finite"))
        all(v -> isfinite(v) && v >= zero(T), values) ||
            throw(ArgumentError("TabulatedSpectrum values must be finite and non-negative"))
        for i in 1:(n - 1)
            frequencies[i] < frequencies[i + 1] ||
                throw(ArgumentError("TabulatedSpectrum frequencies must be strictly increasing"))
        end
        return new{T, V}(frequencies, values)
    end
end

function TabulatedSpectrum(frequencies::AbstractVector{<:Real}, values::AbstractVector{<:Real})
    freqs = collect(Float64, frequencies)
    vals = collect(Float64, values)
    return TabulatedSpectrum{Float64, Vector{Float64}}(freqs, vals)
end

"""
    DiscreteBath(frequencies::AbstractVector{<:Real}, couplings::AbstractVector{<:Real})

Discrete reservoir representation consisting of sorted mode `frequencies` and
real mode `couplings`.
"""
struct DiscreteBath{T <: Real, V <: AbstractVector{T}} <: AbstractSpectralDensity
    frequencies::V
    couplings::V
    function DiscreteBath{T, V}(frequencies::V, couplings::V) where {T <: Real, V <: AbstractVector{T}}
        n = length(frequencies)
        n == length(couplings) ||
            throw(ArgumentError("DiscreteBath frequencies and couplings must have equal length, got $n and $(length(couplings))"))
        n >= 1 ||
            throw(ArgumentError("DiscreteBath requires at least one mode"))
        all(isfinite, frequencies) ||
            throw(ArgumentError("DiscreteBath frequencies must be finite"))
        all(isfinite, couplings) ||
            throw(ArgumentError("DiscreteBath couplings must be finite"))
        issorted(frequencies) ||
            throw(ArgumentError("DiscreteBath frequencies must be sorted in non-decreasing order"))
        return new{T, V}(frequencies, couplings)
    end
end

function DiscreteBath(frequencies::AbstractVector{<:Real}, couplings::AbstractVector{<:Real})
    freqs = collect(Float64, frequencies)
    coups = collect(Float64, couplings)
    return DiscreteBath{Float64, Vector{Float64}}(freqs, coups)
end

"""
    spectral_density(spec::AbstractSpectralDensity, ω::Real) -> Float64

Evaluate the non-negative spectral density (level width `Γ(ω)` for fermionic
leads or `J(ω)` for bosonic baths) at frequency `ω`.
"""
function spectral_density end

spectral_density(spec::WideBand, ::Real) = Float64(spec.gamma)

function spectral_density(spec::LorentzianBand, ω::Real)
    d = Float64(ω) - Float64(spec.center)
    w = Float64(spec.width)
    return Float64(spec.gamma) * (w * w) / (d * d + w * w)
end

function spectral_density(spec::OhmicDrude, ω::Real)
    w = Float64(ω)
    w >= 0.0 || return 0.0
    ratio = w / Float64(spec.omega_cutoff)
    return Float64(spec.gamma) * w / (1.0 + ratio * ratio)
end

function spectral_density(spec::UnderdampedMode, ω::Real)
    w = Float64(ω)
    w >= 0.0 || return 0.0
    g = Float64(spec.coupling)
    w0 = Float64(spec.omega0)
    k = Float64(spec.damping)
    diff = w * w - w0 * w0
    kw = k * w
    return 2.0 * (g * g) * kw / (diff * diff + kw * kw)
end

function spectral_density(spec::TabulatedSpectrum, ω::Real)
    w = Float64(ω)
    freqs = spec.frequencies
    vals = spec.values
    (w < freqs[1] || w > freqs[end]) && return 0.0
    w == freqs[end] && return Float64(vals[end])
    idx = searchsortedlast(freqs, w)
    w0 = Float64(freqs[idx])
    w1 = Float64(freqs[idx + 1])
    t = (w - w0) / (w1 - w0)
    return (1.0 - t) * Float64(vals[idx]) + t * Float64(vals[idx + 1])
end

function spectral_density(spec::DiscreteBath, ω::Real; broadening::Real = 1.0e-6)
    eta = Float64(broadening)
    (eta > 0.0 && isfinite(eta)) ||
        throw(ArgumentError("DiscreteBath broadening must be finite and positive, got $broadening"))
    w = Float64(ω)
    acc = 0.0
    freqs = spec.frequencies
    coups = spec.couplings
    @inbounds for i in eachindex(freqs, coups)
        d = w - Float64(freqs[i])
        g = Float64(coups[i])
        acc += 2.0 * (g * g) * eta / (d * d + eta * eta)
    end
    return acc
end

function xlogabsx(u::Float64)
    return iszero(u) ? 0.0 : u * log(abs(u))
end

function tabulated_hilbert_integral(
        freqs::AbstractVector{<:Real},
        vals::AbstractVector{<:Real},
        w::Float64,
    )
    n = length(freqs)
    f1 = Float64(vals[1])
    fn = Float64(vals[n])
    x1 = Float64(freqs[1])
    xn = Float64(freqs[n])
    acc = -(fn - f1)
    if !iszero(f1)
        acc += f1 * log(abs(w - x1))
    end
    if !iszero(fn)
        acc -= fn * log(abs(w - xn))
    end
    @inbounds for k in 1:(n - 1)
        xk = Float64(freqs[k])
        xk1 = Float64(freqs[k + 1])
        mk = (Float64(vals[k + 1]) - Float64(vals[k])) / (xk1 - xk)
        acc += mk * (xlogabsx(w - xk) - xlogabsx(w - xk1))
    end
    return acc
end

"""
    hybridization_retarded(spec::AbstractSpectralDensity, ω::Number) -> ComplexF64

Evaluate the causal retarded hybridization function `Σ^R(ω)` associated with
`spec`. On the real axis, `-2 * imag(Σ^R(ω)) == spectral_density(spec, ω)`.
"""
function hybridization_retarded end

function hybridization_retarded(spec::WideBand, ::Number)
    return ComplexF64(0.0, -0.5 * Float64(spec.gamma))
end

function hybridization_retarded(spec::LorentzianBand, ω::Number)
    g = Float64(spec.gamma)
    w = Float64(spec.width)
    c = Float64(spec.center)
    return ComplexF64(0.5 * g * w) / (ComplexF64(ω) - c + ComplexF64(0.0, w))
end

function hybridization_retarded(spec::TabulatedSpectrum, ω::Real)
    w = Float64(ω)
    re_part = tabulated_hilbert_integral(spec.frequencies, spec.values, w) / (2.0 * π)
    im_part = -0.5 * spectral_density(spec, w)
    return ComplexF64(re_part, im_part)
end

function hybridization_retarded(spec::DiscreteBath, ω::Number; broadening::Real = 1.0e-6)
    eta = Float64(broadening)
    (eta >= 0.0 && isfinite(eta)) ||
        throw(ArgumentError("DiscreteBath broadening must be finite and non-negative, got $broadening"))
    z = ComplexF64(ω) + ComplexF64(0.0, eta)
    acc = ComplexF64(0.0, 0.0)
    freqs = spec.frequencies
    coups = spec.couplings
    @inbounds for i in eachindex(freqs, coups)
        g = Float64(coups[i])
        acc += (g * g) / (z - Float64(freqs[i]))
    end
    return acc
end

"""
    damping_kernel(spec::AbstractSpectralDensity, ω::Number) -> ComplexF64

Evaluate the causal frequency-domain bosonic damping kernel `γ̃(ω)` (analytic in
the upper half-plane) associated with `spec`. For bosonic bath spectra on the
real axis, `ω * real(γ̃(ω)) == spectral_density(spec, ω)` for `ω >= 0`.
"""
function damping_kernel end

damping_kernel(spec::WideBand, ::Number) = ComplexF64(Float64(spec.gamma), 0.0)

function damping_kernel(spec::OhmicDrude, ω::Number)
    g = Float64(spec.gamma)
    wc = Float64(spec.omega_cutoff)
    return ComplexF64(g * wc) / (wc - im * ComplexF64(ω))
end

function damping_kernel(spec::UnderdampedMode, ω::Number)
    g = Float64(spec.coupling)
    w0 = Float64(spec.omega0)
    k = Float64(spec.damping)
    z = ComplexF64(ω)
    return (2.0 * (g * g) * (k - im * z)) / ((w0 * w0) * (w0 * w0 - z * z - im * k * z))
end

function tabulated_positive_damping_grid(spec::TabulatedSpectrum)
    freqs = spec.frequencies
    vals = spec.values
    n = length(freqs)
    Float64(freqs[n]) <= 0.0 && return (Float64[], Float64[])

    pos_freqs = Float64[]
    pos_gamma = Float64[]
    if Float64(freqs[1]) <= 0.0
        j0 = spectral_density(spec, 0.0)
        iszero(j0) || throw(
            ArgumentError(
                "damping_kernel requires J(0) == 0 for TabulatedSpectrum, got J(0) = $j0",
            ),
        )
        i_pos = searchsortedfirst(freqs, 0.0)
        if i_pos <= n && Float64(freqs[i_pos]) == 0.0
            i_pos += 1
        end
        i_pos <= n || return (pos_freqs, pos_gamma)
        slope = Float64(vals[i_pos]) / Float64(freqs[i_pos])
        push!(pos_freqs, 0.0)
        push!(pos_gamma, slope)
        @inbounds for i in i_pos:n
            f = Float64(freqs[i])
            push!(pos_freqs, f)
            push!(pos_gamma, Float64(vals[i]) / f)
        end
    else
        @inbounds for i in 1:n
            f = Float64(freqs[i])
            push!(pos_freqs, f)
            push!(pos_gamma, Float64(vals[i]) / f)
        end
    end
    return (pos_freqs, pos_gamma)
end

function tabulated_odd_hilbert_integral(
        freqs::AbstractVector{Float64},
        vals::AbstractVector{Float64},
        w::Float64,
    )::Float64
    iszero(w) && return 0.0
    n = length(freqs)
    f1 = vals[1]
    fn = vals[n]
    x1 = freqs[1]
    xn = freqs[n]
    acc = 0.0
    if !iszero(f1) && x1 > 0.0
        acc += f1 * (log(abs(w - x1)) - log(abs(w + x1)))
    end
    if !iszero(fn)
        acc -= fn * (log(abs(w - xn)) - log(abs(w + xn)))
    end
    @inbounds for k in 1:(n - 1)
        xk = freqs[k]
        xk1 = freqs[k + 1]
        mk = (vals[k + 1] - vals[k]) / (xk1 - xk)
        acc += mk * (
            (xlogabsx(w - xk) - xlogabsx(w - xk1)) -
                (xlogabsx(-w - xk) - xlogabsx(-w - xk1))
        )
    end
    return acc
end

function damping_kernel(spec::TabulatedSpectrum, ω::Real)
    w = Float64(ω)
    pos_freqs, pos_gamma = tabulated_positive_damping_grid(spec)
    length(pos_freqs) >= 2 || return ComplexF64(0.0, 0.0)
    absw = abs(w)
    re_part = if iszero(absw)
        pos_freqs[1] == 0.0 ? pos_gamma[1] : 0.0
    else
        spectral_density(spec, absw) / absw
    end
    im_part = tabulated_odd_hilbert_integral(pos_freqs, pos_gamma, w) / π
    return ComplexF64(re_part, im_part)
end

function damping_kernel(spec::DiscreteBath, ω::Number; broadening::Real = 1.0e-6)
    eta = Float64(broadening)
    (eta > 0.0 && isfinite(eta)) ||
        throw(ArgumentError("DiscreteBath broadening must be finite and positive, got $broadening"))
    z = ComplexF64(ω) + ComplexF64(0.0, eta)
    acc = ComplexF64(0.0, 0.0)
    freqs = spec.frequencies
    coups = spec.couplings
    @inbounds for i in eachindex(freqs, coups)
        wk = Float64(freqs[i])
        if wk > 0.0
            g = Float64(coups[i])
            acc += (2.0 * (g * g) / wk) * (im / (z - wk) + im / (z + wk))
        end
    end
    return acc
end

"""
    pseudomodes(spec::LorentzianBand)

Return the exact single-pseudomode representation `(; frequency, coupling, linewidth)`
of a [`LorentzianBand`](@ref) such that

    coupling^2 / (ω - frequency + im * linewidth / 2) == hybridization_retarded(spec, ω).
"""
function pseudomodes end

function pseudomodes(spec::LorentzianBand)
    frequency = Float64(spec.center)
    coupling = sqrt(0.5 * Float64(spec.gamma) * Float64(spec.width))
    linewidth = 2.0 * Float64(spec.width)
    return (; frequency, coupling, linewidth)
end

"""
    fermi_distribution(ω::Real, μ::Real, T::Real) -> Float64

Evaluate the Fermi-Dirac distribution `1 / (exp((ω - μ) / T) + 1)` with
overflow-safe asymptotics and exact `T == 0` step behavior (`0.5` at `ω == μ`).
"""
function fermi_distribution(ω::Real, μ::Real, T::Real)
    temp = Float64(T)
    (temp >= 0.0 && isfinite(temp)) ||
        throw(ArgumentError("Temperature must be finite and non-negative, got $T"))
    diff = Float64(ω) - Float64(μ)
    if iszero(temp)
        return diff < 0.0 ? 1.0 : (diff > 0.0 ? 0.0 : 0.5)
    end
    x = diff / temp
    if x >= 0.0
        e = exp(-x)
        return e / (1.0 + e)
    else
        e = exp(x)
        return 1.0 / (1.0 + e)
    end
end

"""
    bose_distribution(ω::Real, T::Real) -> Float64

Evaluate the Bose-Einstein distribution `1 / (exp(ω / T) - 1)` with cancellation-free
small-argument behavior and exact `T == 0` limit (`0.0` for `ω > 0`, `-1.0` for `ω < 0`).
"""
function bose_distribution(ω::Real, T::Real)
    temp = Float64(T)
    (temp >= 0.0 && isfinite(temp)) ||
        throw(ArgumentError("Temperature must be finite and non-negative, got $T"))
    w = Float64(ω)
    if iszero(temp)
        return w > 0.0 ? 0.0 : (w < 0.0 ? -1.0 : Inf)
    end
    iszero(w) && return Inf
    return inv(expm1(w / temp))
end

"""
    coth_half(ω::Real, T::Real) -> Float64

Evaluate `coth(ω / (2 * T)) = 1 + 2 * bose_distribution(ω, T)` with exact
`T == 0` limit `sign(ω)` and overflow-safe asymptotics.
"""
function coth_half(ω::Real, T::Real)
    temp = Float64(T)
    (temp >= 0.0 && isfinite(temp)) ||
        throw(ArgumentError("Temperature must be finite and non-negative, got $T"))
    w = Float64(ω)
    if iszero(temp)
        return sign(w)
    end
    iszero(w) && return Inf
    return coth(w / (2.0 * temp))
end

function matsubara_weight(w::Float64, tau::Float64, beta::Float64)
    bw = beta * w
    denom = -expm1(-bw)
    return (exp(-w * tau) + exp(-w * (beta - tau))) / denom
end

function validate_matsubara_args(M::Int, beta::Real)
    M >= 1 || throw(ArgumentError("matsubara_kernel requires M >= 1, got $M"))
    b = Float64(beta)
    (b > 0.0 && isfinite(b)) ||
        throw(ArgumentError("matsubara_kernel requires finite positive inverse temperature β, got $beta"))
    return b
end

"""
    matsubara_kernel(spec::AbstractSpectralDensity, M::Int, β::Real) -> Vector{Float64}

Compute the periodic symmetric imaginary-time bath correlation kernel

    K(τ) = (1 / π) ∫_0^∞ dω J(ω) cosh(ω * (β / 2 - τ)) / sinh(β * ω / 2)

on the uniform Euclidean time grid `τ_j = (j - 1) * β / M` for `j = 1:M`.
For spectral densities whose `τ = 0` integral diverges logarithmically (such as
[`OhmicDrude`](@ref)), the `j = 1` entry is regularized at the half-step
`τ_reg = β / (2 * M)` so that `K` is finite, positive, and symmetric with
`K[j] == K[M + 2 - j]` for `j = 2:M`.
"""
function matsubara_kernel(spec::AbstractSpectralDensity, M::Int, β::Real)
    beta = validate_matsubara_args(M, β)
    dtau = beta / M
    kernel = Vector{Float64}(undef, M)
    half = fld(M, 2) + 1
    for j in 1:half
        tau = j == 1 ? 0.5 * dtau : (j - 1) * dtau
        val, _ = quadgk(
            w -> spectral_density(spec, w) * matsubara_weight(w, tau, beta),
            0.0,
            Inf;
            rtol = 1.0e-9,
        )
        kernel[j] = val / π
    end
    for j in 2:half
        mirror = M + 2 - j
        if mirror <= M
            kernel[mirror] = kernel[j]
        end
    end
    return kernel
end

function matsubara_kernel(spec::OhmicDrude, M::Int, β::Real)
    beta = validate_matsubara_args(M, β)
    iszero(spec.gamma) && return zeros(Float64, M)
    dtau = beta / M
    wc = Float64(spec.omega_cutoff)
    kernel = Vector{Float64}(undef, M)
    half = fld(M, 2) + 1
    for j in 1:half
        tau = j == 1 ? 0.5 * dtau : (j - 1) * dtau
        val, _ = quadgk(
            w -> spectral_density(spec, w) * matsubara_weight(w, tau, beta),
            0.0,
            wc,
            Inf;
            rtol = 1.0e-9,
        )
        kernel[j] = val / π
    end
    for j in 2:half
        mirror = M + 2 - j
        if mirror <= M
            kernel[mirror] = kernel[j]
        end
    end
    return kernel
end

function matsubara_kernel(spec::UnderdampedMode, M::Int, β::Real)
    beta = validate_matsubara_args(M, β)
    iszero(spec.coupling) && return zeros(Float64, M)
    dtau = beta / M
    w0 = Float64(spec.omega0)
    kernel = Vector{Float64}(undef, M)
    half = fld(M, 2) + 1
    for j in 1:half
        tau = (j - 1) * dtau
        val, _ = quadgk(
            w -> spectral_density(spec, w) * matsubara_weight(w, tau, beta),
            0.0,
            w0,
            Inf;
            rtol = 1.0e-9,
        )
        kernel[j] = val / π
    end
    for j in 2:half
        mirror = M + 2 - j
        if mirror <= M
            kernel[mirror] = kernel[j]
        end
    end
    return kernel
end

function matsubara_kernel(spec::TabulatedSpectrum, M::Int, β::Real)
    beta = validate_matsubara_args(M, β)
    w_low = max(0.0, Float64(spec.frequencies[1]))
    w_high = Float64(spec.frequencies[end])
    w_high <= w_low && return zeros(Float64, M)
    if iszero(w_low) && spectral_density(spec, 0.0) > 0.0
        throw(ArgumentError("matsubara_kernel requires J(0) == 0 to avoid an infrared divergence"))
    end
    dtau = beta / M
    kernel = Vector{Float64}(undef, M)
    half = fld(M, 2) + 1
    for j in 1:half
        tau = (j - 1) * dtau
        val, _ = quadgk(
            w -> spectral_density(spec, w) * matsubara_weight(w, tau, beta),
            w_low,
            w_high;
            rtol = 1.0e-9,
        )
        kernel[j] = val / π
    end
    for j in 2:half
        mirror = M + 2 - j
        if mirror <= M
            kernel[mirror] = kernel[j]
        end
    end
    return kernel
end

function matsubara_kernel(spec::DiscreteBath, M::Int, β::Real)
    beta = validate_matsubara_args(M, β)
    dtau = beta / M
    kernel = zeros(Float64, M)
    half = fld(M, 2) + 1
    freqs = spec.frequencies
    coups = spec.couplings
    for j in 1:half
        tau = (j - 1) * dtau
        acc = 0.0
        @inbounds for i in eachindex(freqs, coups)
            wk = Float64(freqs[i])
            if wk > 0.0
                g = Float64(coups[i])
                acc += 2.0 * (g * g) * matsubara_weight(wk, tau, beta)
            end
        end
        kernel[j] = acc
    end
    for j in 2:half
        mirror = M + 2 - j
        if mirror <= M
            kernel[mirror] = kernel[j]
        end
    end
    return kernel
end

function matsubara_kernel(spec::WideBand, M::Int, β::Real)
    validate_matsubara_args(M, β)
    iszero(spec.gamma) && return zeros(Float64, M)
    throw(ArgumentError("matsubara_kernel requires a bosonic spectral density with J(0) == 0; WideBand has nonzero J(0)"))
end

function matsubara_kernel(spec::LorentzianBand, M::Int, β::Real)
    validate_matsubara_args(M, β)
    iszero(spec.gamma) && return zeros(Float64, M)
    throw(ArgumentError("matsubara_kernel requires a bosonic spectral density with J(0) == 0; LorentzianBand has nonzero J(0)"))
end
