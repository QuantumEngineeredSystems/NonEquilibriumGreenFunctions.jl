"""
    steady_state_greens(H, bath::BosonBath, ::CaldeiraLeggettExact; parameter = Dict{Any, Any}(), dims = ExactDimension()) -> CaldeiraLeggettGreens

Solve the exact steady-state Caldeira-Leggett Green's functions of a single harmonic
oscillator `H` coupled linearly to a thermal [`BosonBath`](@ref).
"""
function steady_state_greens(
        H,
        bath::BosonBath,
        ::CaldeiraLeggettExact;
        parameter = Dict{Any, Any}(),
        dims::AbstractDimensionPolicy = ExactDimension(),
    )
    op = coupling_operator(bath)
    omega0 = extract_harmonic_frequency(H, op, parameter)
    return CaldeiraLeggettGreens(op, omega0, bath)
end

function caldeira_leggett_susceptibility(::FullCoupling, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    gamma_hat = damping_kernel(G.bath, w)
    return inv(ComplexF64(G.omega0 * G.omega0 - w * w) - im * w * gamma_hat)
end

function caldeira_leggett_susceptibility(::WhiteNoiseMarkov, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    gamma0 = real(damping_kernel(G.bath, G.omega0))
    return inv(ComplexF64(G.omega0 * G.omega0 - w * w, -w * gamma0))
end

function caldeira_leggett_susceptibility(::CausalRWA, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    gamma_hat = damping_kernel(G.bath, w)
    z = ComplexF64(w) + 0.5 * im * gamma_hat
    return inv(ComplexF64(G.omega0 * G.omega0) - z * z)
end

function susceptibility(G::CaldeiraLeggettGreens, ω::Real)::ComplexF64
    return caldeira_leggett_susceptibility(coupling_frame(G.bath), G, Float64(ω))
end

function retarded(G::CaldeiraLeggettGreens, ω::Real)::ComplexF64
    return -susceptibility(G, ω)
end

function advanced(G::CaldeiraLeggettGreens, ω::Real)::ComplexF64
    return conj(retarded(G, ω))
end

function spectral_function(G::CaldeiraLeggettGreens, ω::Real)::Float64
    return 2.0 * imag(susceptibility(G, ω))
end

function caldeira_leggett_keldysh_zero(::FullCoupling, G::CaldeiraLeggettGreens, temp::Float64)::ComplexF64
    iszero(temp) && return ComplexF64(0.0, 0.0)
    gamma0 = real(damping_kernel(G.bath, 0.0))
    return ComplexF64(0.0, -4.0 * temp * gamma0 / (G.omega0^4))
end

function caldeira_leggett_keldysh_zero(::WhiteNoiseMarkov, G::CaldeiraLeggettGreens, temp::Float64)::ComplexF64
    iszero(temp) && return ComplexF64(0.0, 0.0)
    gamma0 = real(damping_kernel(G.bath, G.omega0))
    return ComplexF64(0.0, -4.0 * temp * gamma0 / (G.omega0^4))
end

function caldeira_leggett_keldysh_zero(::CausalRWA, G::CaldeiraLeggettGreens, temp::Float64)::ComplexF64
    iszero(temp) && return ComplexF64(0.0, 0.0)
    delta = 1.0e-7 * G.omega0
    return ComplexF64(0.0, -spectral_function(G, delta) * (2.0 * temp / delta))
end

function keldysh(G::CaldeiraLeggettGreens, ω::Real)::ComplexF64
    w = Float64(ω)
    temp = Float64(temperature(G.bath))
    iszero(w) && return caldeira_leggett_keldysh_zero(coupling_frame(G.bath), G, temp)
    return ComplexF64(0.0, -spectral_function(G, w) * coth_half(w, temp))
end

function lesser(G::CaldeiraLeggettGreens, ω::Real)::ComplexF64
    return 0.5 * (keldysh(G, ω) + ComplexF64(0.0, spectral_function(G, ω)))
end

function greater(G::CaldeiraLeggettGreens, ω::Real)::ComplexF64
    return 0.5 * (keldysh(G, ω) - ComplexF64(0.0, spectral_function(G, ω)))
end

function caldeira_leggett_self_energy_retarded(::FullCoupling, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    return -im * w * damping_kernel(G.bath, w)
end

function caldeira_leggett_self_energy_retarded(::WhiteNoiseMarkov, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    gamma0 = real(damping_kernel(G.bath, G.omega0))
    return ComplexF64(0.0, -w * gamma0)
end

function caldeira_leggett_self_energy_retarded(::CausalRWA, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    gamma_hat = damping_kernel(G.bath, w)
    return -im * w * gamma_hat + 0.25 * gamma_hat * gamma_hat
end

function KC.self_energy(G::CaldeiraLeggettGreens, ω::Real)
    w = Float64(ω)
    temp = Float64(temperature(G.bath))
    ret = caldeira_leggett_self_energy_retarded(coupling_frame(G.bath), G, w)
    kel = if iszero(w)
        if iszero(temp)
            ComplexF64(0.0, 0.0)
        elseif coupling_frame(G.bath) isa WhiteNoiseMarkov
            ComplexF64(0.0, -4.0 * temp * real(damping_kernel(G.bath, G.omega0)))
        else
            ComplexF64(0.0, -4.0 * temp * real(damping_kernel(G.bath, 0.0)))
        end
    else
        ComplexF64(0.0, 2.0 * imag(ret) * coth_half(w, temp))
    end
    les = 0.5 * (kel - ComplexF64(0.0, 2.0 * imag(ret)))
    return (; retarded = ret, lesser = les, keldysh = kel)
end

function caldeira_leggett_positive_breakpoints(G::CaldeiraLeggettGreens)::Vector{Float64}
    w0 = G.omega0
    pts = Float64[0.5 * w0, w0, 2.0 * w0, 10.0 * w0]
    temp = Float64(temperature(G.bath))
    if temp > 0.0
        push!(pts, temp, 4.0 * temp)
    end
    spec = spectrum(G.bath)
    if spec isa OhmicDrude
        push!(pts, Float64(spec.omega_cutoff))
    elseif spec isa UnderdampedMode
        push!(pts, Float64(spec.omega0))
    end
    positive = Float64[x for x in pts if isfinite(x) && x > 0.0]
    sort!(positive)
    out = Float64[]
    for x in positive
        if isempty(out) || x - out[end] > 1.0e-10
            push!(out, x)
        end
    end
    return out
end

function covariance(
        G::CaldeiraLeggettGreens;
        rtol::Real = 1.0e-9,
        atol::Real = 1.0e-12,
    )
    pts = caldeira_leggett_positive_breakpoints(G)
    inv_two_pi = inv(2.0 * π)
    x2_val, _ = quadgk(
        w -> -imag(keldysh(G, w)),
        0.0,
        pts...,
        Inf;
        rtol = Float64(rtol),
        atol = Float64(atol),
        maxevals = 40_000,
    )
    x2 = Float64(x2_val * inv_two_pi)

    if coupling_frame(G.bath) isa WhiteNoiseMarkov
        return (; x2, p2 = Inf)
    end

    p2_val, _ = quadgk(
        w -> (w * w) * (-imag(keldysh(G, w))),
        0.0,
        pts...,
        Inf;
        rtol = Float64(rtol),
        atol = Float64(atol),
        maxevals = 40_000,
    )
    p2 = Float64(p2_val * inv_two_pi)
    return (; x2, p2)
end
