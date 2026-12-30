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
    params = extract_caldeira_leggett_parameters(H, op, coupling_frame(bath), parameter)
    return CaldeiraLeggettGreens(op, params.omega0, params.mass, params.coupling_scale, bath)
end

function rwa_pole_integral(w::Float64, c::ComplexF64)::ComplexF64
    re_log = log(abs(w)) - log(c)
    im_log = w > 0.0 ? ComplexF64(0.0, -π) : ComplexF64(0.0, 0.0)
    return (w / (π * (w * w + c * c))) * (re_log + im_log + (π * w) / (2.0 * c))
end

function rwa_bath_self_energy(spec::OhmicDrude, w::Float64)::ComplexF64
    iszero(w) && return ComplexF64(0.0, 0.0)
    wc = ComplexF64(Float64(spec.omega_cutoff), 0.0)
    return Float64(spec.gamma) * (wc * wc) * rwa_pole_integral(w, wc)
end

function rwa_bath_self_energy(spec::UnderdampedMode, w::Float64)::ComplexF64
    iszero(w) && return ComplexF64(0.0, 0.0)
    g = Float64(spec.coupling)
    w0 = Float64(spec.omega0)
    k = Float64(spec.damping)
    disc = ComplexF64(k * k - 4.0 * w0 * w0, 0.0)
    s = sqrt(disc)
    c1 = 0.5 * (k + s)
    c2 = 0.5 * (k - s)
    if abs(c2 - c1) < 1.0e-6 * k
        c = ComplexF64(0.5 * k, 0.0)
        fc = rwa_pole_integral(w, c)
        denom = w * w + c * c
        dfdc = (-2.0 * c / denom) * fc +
            (w / (π * denom)) * (-inv(c) - (π * w) / (2.0 * c * c))
        return 2.0 * (g * g) * k * (-dfdc / (2.0 * c))
    end
    return (2.0 * (g * g) * k / (c2 * c2 - c1 * c1)) *
        (rwa_pole_integral(w, c1) - rwa_pole_integral(w, c2))
end

function rwa_bath_self_energy(spec::WideBand, w::Float64)::ComplexF64
    return w > 0.0 ? ComplexF64(0.0, -Float64(spec.gamma) * w) : ComplexF64(0.0, 0.0)
end

function rwa_bath_self_energy(spec::TabulatedSpectrum, w::Float64)::ComplexF64
    iszero(w) && return ComplexF64(0.0, 0.0)
    pos_freqs, pos_gamma = tabulated_positive_damping_grid(spec)
    length(pos_freqs) >= 2 || return ComplexF64(0.0, 0.0)
    re_part = (w / π) * tabulated_hilbert_integral(pos_freqs, pos_gamma, w)
    im_part = w > 0.0 ? -spectral_density(spec, w) : 0.0
    return ComplexF64(re_part, im_part)
end

function rwa_bath_self_energy(
        spec::DiscreteBath,
        w::Float64;
        broadening::Real = 1.0e-6,
    )::ComplexF64
    iszero(w) && return ComplexF64(0.0, 0.0)
    eta = Float64(broadening)
    z = ComplexF64(w, eta)
    acc = ComplexF64(0.0, 0.0)
    freqs = spec.frequencies
    coups = spec.couplings
    @inbounds for i in eachindex(freqs, coups)
        wk = Float64(freqs[i])
        if wk > 0.0
            g = Float64(coups[i])
            acc += (2.0 * (g * g) * z) / (wk * (z - wk))
        end
    end
    return acc
end

function rwa_positive_propagator(G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    pref = (G.coupling_scale * G.coupling_scale) / (2.0 * G.mass * G.omega0)
    sigma_a = pref * rwa_bath_self_energy(spectrum(G.bath), w)
    return inv(ComplexF64(G.omega0 - w, 0.0) + sigma_a)
end

function caldeira_leggett_susceptibility(::FullCoupling, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    gamma_hat = damping_kernel(G.bath, w)
    lam2 = G.coupling_scale * G.coupling_scale
    return inv(ComplexF64(G.mass * (G.omega0 * G.omega0 - w * w), 0.0) - im * w * lam2 * gamma_hat)
end

function caldeira_leggett_susceptibility(::WhiteNoiseMarkov, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    gamma0 = real(damping_kernel(G.bath, 0.0))
    lam2 = G.coupling_scale * G.coupling_scale
    return inv(ComplexF64(G.mass * (G.omega0 * G.omega0 - w * w), -w * lam2 * gamma0))
end

function caldeira_leggett_susceptibility(::CausalRWA, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    gp = rwa_positive_propagator(G, w)
    gm = conj(rwa_positive_propagator(G, -w))
    return (gp + gm) / (2.0 * G.mass * G.omega0)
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

function caldeira_leggett_keldysh(::FullCoupling, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    chi = caldeira_leggett_susceptibility(FullCoupling(), G, w)
    lam2 = G.coupling_scale * G.coupling_scale
    return ComplexF64(0.0, -2.0 * lam2 * abs2(chi) * noise_spectrum(G.bath, w))
end

function caldeira_leggett_keldysh(::WhiteNoiseMarkov, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    chi = caldeira_leggett_susceptibility(WhiteNoiseMarkov(), G, w)
    lam2 = G.coupling_scale * G.coupling_scale
    return ComplexF64(0.0, -2.0 * lam2 * abs2(chi) * noise_spectrum(G.bath, w))
end

function caldeira_leggett_keldysh(::CausalRWA, G::CaldeiraLeggettGreens, w::Float64)::ComplexF64
    lam2 = G.coupling_scale * G.coupling_scale
    denom = 2.0 * (G.mass * G.mass) * (G.omega0 * G.omega0)
    if iszero(w)
        s0 = noise_spectrum(G.bath, 0.0)
        return ComplexF64(0.0, -lam2 * s0 / (denom * (G.omega0 * G.omega0)))
    elseif w > 0.0
        gp = rwa_positive_propagator(G, w)
        return ComplexF64(0.0, -(lam2 / denom) * abs2(gp) * noise_spectrum(G.bath, w))
    else
        gm = rwa_positive_propagator(G, -w)
        return ComplexF64(0.0, -(lam2 / denom) * abs2(gm) * noise_spectrum(G.bath, -w))
    end
end

function keldysh(G::CaldeiraLeggettGreens, ω::Real)::ComplexF64
    return caldeira_leggett_keldysh(coupling_frame(G.bath), G, Float64(ω))
end

function lesser(G::CaldeiraLeggettGreens, ω::Real)::ComplexF64
    return 0.5 * (keldysh(G, ω) + ComplexF64(0.0, spectral_function(G, ω)))
end

function greater(G::CaldeiraLeggettGreens, ω::Real)::ComplexF64
    return 0.5 * (keldysh(G, ω) - ComplexF64(0.0, spectral_function(G, ω)))
end

function caldeira_leggett_self_energy(::FullCoupling, G::CaldeiraLeggettGreens, w::Float64)
    lam2 = G.coupling_scale * G.coupling_scale
    ret = -im * w * lam2 * damping_kernel(G.bath, w)
    kel = ComplexF64(0.0, -2.0 * lam2 * noise_spectrum(G.bath, w))
    les = 0.5 * (kel - ComplexF64(0.0, 2.0 * imag(ret)))
    return (; retarded = ret, lesser = les, keldysh = kel)
end

function caldeira_leggett_self_energy(::WhiteNoiseMarkov, G::CaldeiraLeggettGreens, w::Float64)
    lam2 = G.coupling_scale * G.coupling_scale
    gamma0 = real(damping_kernel(G.bath, 0.0))
    ret = ComplexF64(0.0, -w * lam2 * gamma0)
    kel = ComplexF64(0.0, -2.0 * lam2 * noise_spectrum(G.bath, w))
    les = 0.5 * (kel - ComplexF64(0.0, 2.0 * imag(ret)))
    return (; retarded = ret, lesser = les, keldysh = kel)
end

function caldeira_leggett_self_energy(::CausalRWA, G::CaldeiraLeggettGreens, w::Float64)
    chi = caldeira_leggett_susceptibility(CausalRWA(), G, w)
    ret = inv(chi) - ComplexF64(G.mass * (G.omega0 * G.omega0 - w * w), 0.0)
    gk = caldeira_leggett_keldysh(CausalRWA(), G, w)
    kel = gk / abs2(chi)
    les = 0.5 * (kel - ComplexF64(0.0, 2.0 * imag(ret)))
    return (; retarded = ret, lesser = les, keldysh = kel)
end

function KC.self_energy(G::CaldeiraLeggettGreens, ω::Real)
    return caldeira_leggett_self_energy(coupling_frame(G.bath), G, Float64(ω))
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
    elseif spec isa TabulatedSpectrum
        push!(pts, Float64(spec.frequencies[1]), Float64(spec.frequencies[end]))
    elseif spec isa DiscreteBath
        for f in spec.frequencies
            push!(pts, Float64(f))
        end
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

    p2_val, _ = quadgk(
        w -> (w * w) * (-imag(keldysh(G, w))),
        0.0,
        pts...,
        Inf;
        rtol = Float64(rtol),
        atol = Float64(atol),
        maxevals = 40_000,
    )
    p2 = Float64((G.mass * G.mass) * p2_val * inv_two_pi)
    return (; x2, p2)
end
