struct EquilibriumState
    is_equilibrium::Bool
    temperature::Float64
    chemical_potential::Float64
    mismatch::Float64
    reason::String
end

static_bias_value(bias::StaticBias) = Float64(chemical_potential(bias))

@inline function check_leads_equilibrium_tuple(
        ::Tuple{}, ::Float64, ::Float64
    )::Bool
    return true
end

@inline function check_leads_equilibrium_tuple(
        leads::Tuple, temp_ref::Float64, mu_ref::Float64
    )::Bool
    lead = first(leads)
    temp_k = Float64(temperature(lead))
    isapprox(temp_k, temp_ref; atol = 1.0e-12, rtol = 1.0e-12) || return false
    bias_k = chemical_potential(lead)
    bias_k isa StaticBias || return false
    mu_k = static_bias_value(bias_k)
    isapprox(mu_k, mu_ref; atol = 1.0e-12, rtol = 1.0e-12) || return false
    return check_leads_equilibrium_tuple(Base.tail(leads), temp_ref, mu_ref)
end

@inline function fast_equilibrium_params(leads::Tuple)::Tuple{Bool, Float64, Float64}
    isempty(leads) && return (false, 0.0, 0.0)
    first_lead = first(leads)
    temp_ref = Float64(temperature(first_lead))
    first_bias = chemical_potential(first_lead)
    first_bias isa StaticBias || return (false, temp_ref, 0.0)
    mu_ref = static_bias_value(first_bias)
    ok = check_leads_equilibrium_tuple(Base.tail(leads), temp_ref, mu_ref)
    return (ok, temp_ref, mu_ref)
end

function equilibrium_state(leads::Tuple)::EquilibriumState
    is_eq, temp_eq, mu_eq = fast_equilibrium_params(leads)
    is_eq && return EquilibriumState(true, temp_eq, mu_eq, 0.0, "equilibrium")
    isempty(leads) && return EquilibriumState(false, 0.0, 0.0, Inf, "no leads attached")
    first_lead = first(leads)
    temp_ref = Float64(temperature(first_lead))
    first_bias = chemical_potential(first_lead)
    if !(first_bias isa StaticBias)
        return EquilibriumState(
            false,
            temp_ref,
            0.0,
            Inf,
            "lead :$(reservoir_name(first_lead)) does not use StaticBias",
        )
    end
    mu_ref = static_bias_value(first_bias)
    for lead in leads
        temp_k = Float64(temperature(lead))
        if !isapprox(temp_k, temp_ref; atol = 1.0e-12, rtol = 1.0e-12)
            diff_t = abs(temp_k - temp_ref)
            return EquilibriumState(
                false,
                temp_ref,
                mu_ref,
                diff_t,
                "leads have unequal temperatures ($temp_ref vs $temp_k)",
            )
        end
        bias_k = chemical_potential(lead)
        if !(bias_k isa StaticBias)
            return EquilibriumState(
                false,
                temp_ref,
                mu_ref,
                Inf,
                "lead :$(reservoir_name(lead)) does not use StaticBias",
            )
        end
        mu_k = static_bias_value(bias_k)
        if !isapprox(mu_k, mu_ref; atol = 1.0e-12, rtol = 1.0e-12)
            diff_mu = abs(mu_k - mu_ref)
            return EquilibriumState(
                false,
                temp_ref,
                mu_ref,
                diff_mu,
                "leads have unequal chemical potentials ($mu_ref vs $mu_k)",
            )
        end
    end
    return EquilibriumState(true, temp_ref, mu_ref, 0.0, "equilibrium")
end

equilibrium_state(G::FermionQuadraticGreens)::EquilibriumState = equilibrium_state(G.leads)

function default_frequency_grid(G::FermionQuadraticGreens)
    h_scale = isempty(G.hamiltonian) ? 1.0 : Float64(norm(G.hamiltonian))
    t_max = 0.0
    mu_sum = 0.0
    n_static = 0
    for lead in G.leads
        t_max = max(t_max, Float64(temperature(lead)))
        bias = lead.chemical_potential
        if bias isa StaticBias
            mu_sum += static_bias_value(bias)
            n_static += 1
        end
    end
    center = n_static > 0 ? mu_sum / n_static : 0.0
    mu_spread = 0.0
    for lead in G.leads
        bias = lead.chemical_potential
        if bias isa StaticBias
            mu_spread = max(mu_spread, abs(static_bias_value(bias) - center))
        end
    end
    half_width = max(5.0, 2.0 * h_scale + 4.0 * t_max + 2.0 * mu_spread)
    return range(center - half_width, center + half_width; length = 81)
end

function default_frequency_grid(G::CaldeiraLeggettGreens)
    w0 = max(abs(G.omega0), 1.0)
    temp = max(Float64(temperature(G.bath)), 0.0)
    half_width = max(5.0 * w0, 6.0 * temp)
    return range(-half_width, half_width; length = 101)
end

function spectral_positivity_error(A::AbstractMatrix)::Float64
    all(isfinite, A) || return Inf
    herm_err = Float64(norm(A - adjoint(A)))
    min_ev = Float64(eigmin(Hermitian(A)))
    return max(herm_err, max(0.0, -min_ev))
end

function spectral_positivity_error(A::Number)::Float64
    isfinite(A) || return Inf
    imag_err = Float64(abs(imag(A)))
    neg_err = max(0.0, -Float64(real(A)))
    return max(imag_err, neg_err)
end

"""
    check_causality(G::AbstractGreensSolution; grid, atol = 1e-8) -> KeldyshContraction.InvariantCheckResult

Verify retarded causality of a Green's-function solution `G`.

Specifically checks:
- Hermitian positive semidefiniteness of `A(ω)` for [`FermionQuadraticGreens`](@ref) and
  non-negativity `A(ω) >= 0` on diagonal [`EOMGreensSolution`](@ref).
- Dissipative positivity `Im χ(ω) >= 0` for `ω >= 0` on [`CaldeiraLeggettGreens`](@ref).
- Lower-half-plane pole locations (`growth_rate(G) <= atol`) on [`NambuKeldyshGreens`](@ref).
"""
function KC.check_causality(
        G::FermionQuadraticGreens;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
    )::KC.InvariantCheckResult
    tol = Float64(atol)
    isempty(grid) && return KC.InvariantCheckResult(
        :causality, false, Inf, "frequency grid is empty"
    )
    max_err = 0.0
    for ω in grid
        err = spectral_positivity_error(spectral_function(G, ω))
        if !isfinite(err)
            return KC.InvariantCheckResult(
                :causality, false, Inf, "non-finite spectral function encountered at ω=$ω"
            )
        end
        max_err = max(max_err, err)
    end
    passed = max_err <= tol
    details = if passed
        "fermionic spectral function A(ω) is Hermitian PSD across $(length(grid)) frequencies within atol=$tol"
    else
        "fermionic spectral positivity violated: max error = $max_err"
    end
    return KC.InvariantCheckResult(:causality, passed, max_err, details)
end

function KC.check_causality(
        G::CaldeiraLeggettGreens;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
    )::KC.InvariantCheckResult
    tol = Float64(atol)
    max_err = 0.0
    n_checked = 0
    for ω in grid
        ω < 0 && continue
        n_checked += 1
        im_chi = Float64(imag(susceptibility(G, ω)))
        if !isfinite(im_chi)
            return KC.InvariantCheckResult(
                :causality, false, Inf, "non-finite susceptibility encountered at ω=$ω"
            )
        end
        max_err = max(max_err, max(0.0, -im_chi))
    end
    n_checked == 0 && return KC.InvariantCheckResult(
        :causality, false, Inf, "no non-negative frequencies in grid"
    )
    passed = max_err <= tol
    details = if passed
        "dissipative susceptibility Im χ(ω) >= 0 holds across $n_checked non-negative frequencies within atol=$tol"
    else
        "susceptibility positivity violated for ω >= 0: max(-Im χ(ω)) = $max_err"
    end
    return KC.InvariantCheckResult(:causality, passed, max_err, details)
end

function KC.check_causality(
        G::NambuKeldyshGreens;
        atol::Real = 1.0e-8,
    )::KC.InvariantCheckResult
    tol = Float64(atol)
    rate = growth_rate(G)
    isfinite(rate) || return KC.InvariantCheckResult(
        :causality, false, Inf, "non-finite dynamical growth rate"
    )
    err = max(0.0, rate)
    passed = err <= tol
    details = if passed
        "Nambu-Keldysh retarded poles lie in the lower half-plane (growth_rate = $rate <= $tol)"
    else
        "Nambu-Keldysh causality violated: unstable upper-half-plane pole with growth_rate = $rate"
    end
    return KC.InvariantCheckResult(:causality, passed, err, details)
end

function check_sum_rule(G::FermionQuadraticGreens; atol::Real = 1.0e-4)::KC.InvariantCheckResult
    tol = Float64(atol)
    n = size(G.hamiltonian, 1)
    if n == 0
        return KC.InvariantCheckResult(
            :sum_rule, true, 0.0, "empty system trivially satisfies spectral sum rule"
        )
    end
    scale = max(1.0, Float64(norm(G.hamiltonian)))
    pts = Float64[]
    append!(pts, eigvals(Hermitian(G.hamiltonian)))
    for lead in G.leads
        spec = spectrum(lead)
        if spec isa LorentzianBand
            c = Float64(spec.center)
            w = Float64(spec.width)
            push!(pts, c - w, c, c + w)
        elseif spec isa TabulatedSpectrum
            push!(pts, Float64(spec.frequencies[1]), Float64(spec.frequencies[end]))
        elseif spec isa DiscreteBath
            for f in spec.frequencies
                push!(pts, Float64(f))
            end
        end
    end
    lo = min(-scale, minimum(pts) - scale)
    hi = max(scale, maximum(pts) + scale)
    push!(pts, lo, hi)
    pts = deduplicate_breakpoints(pts)
    q_rtol = min(1.0e-7, tol / 100.0)
    q_atol = min(1.0e-9, tol / 100.0)
    integral, quad_err = quadgk(
        ω -> spectral_function(G, ω) / (2.0 * pi),
        -Inf,
        pts...,
        Inf;
        rtol = q_rtol,
        atol = q_atol,
        maxevals = 20_000,
    )
    target = Matrix{ComplexF64}(I, n, n)
    err = Float64(norm(integral - target))
    converged = isfinite(err) && isfinite(quad_err) && quad_err <= max(tol, 1.0e-2)
    passed = converged && err <= tol
    details = if passed
        "fermionic spectral sum rule ∫ A(ω)/(2π) dω == I holds within atol=$tol"
    else
        "fermionic spectral sum rule violated: ||∫ A(ω)/(2π) dω - I|| = $err"
    end
    return KC.InvariantCheckResult(:sum_rule, passed, isfinite(err) ? err : Inf, details)
end

function check_sum_rule(G::CaldeiraLeggettGreens; atol::Real = 1.0e-4)::KC.InvariantCheckResult
    tol = Float64(atol)
    q_rtol = min(1.0e-7, tol / 100.0)
    q_atol = min(1.0e-9, tol / 100.0)
    pts = caldeira_leggett_positive_breakpoints(G)
    val, quad_err = quadgk(
        ω -> Float64(ω) * Float64(imag(susceptibility(G, ω))),
        0.0,
        pts...,
        Inf;
        rtol = q_rtol,
        atol = q_atol,
        maxevals = 20_000,
    )
    lhs = (2.0 * G.mass / pi) * val
    err = abs(lhs - 1.0)
    scaled_quad_err = (2.0 * G.mass / pi) * quad_err
    converged = isfinite(lhs) && isfinite(scaled_quad_err) && scaled_quad_err <= max(tol, 1.0e-2)
    passed = converged && err <= tol
    details = if passed
        "Caldeira-Leggett f-sum rule (2m/π) ∫_0^∞ ω Im χ(ω) dω == 1 holds (value=$lhs, atol=$tol)"
    else
        "Caldeira-Leggett f-sum rule violated: (2m/π) ∫_0^∞ ω Im χ(ω) dω = $lhs (expected 1.0)"
    end
    return KC.InvariantCheckResult(:sum_rule, passed, isfinite(err) ? err : Inf, details)
end

"""
    check_fdt(G::AbstractGreensSolution; grid, atol = 1e-8) -> KeldyshContraction.InvariantCheckResult

Verify the equilibrium fluctuation-dissipation theorem on `G`.

Checks `G^<(ω) = -f(ω) (G^R(ω) - G^A(ω))` for equilibrated [`FermionQuadraticGreens`](@ref)
and `G^K(ω) = -i A(ω) coth(ω / 2T)` for [`CaldeiraLeggettGreens`](@ref).
"""
function KC.check_fdt(
        G::FermionQuadraticGreens;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
    )::KC.InvariantCheckResult
    tol = Float64(atol)
    eq = equilibrium_state(G)
    if !eq.is_equilibrium
        return KC.InvariantCheckResult(:fdt, false, eq.mismatch, eq.reason)
    end
    isempty(grid) && return KC.InvariantCheckResult(
        :fdt, false, Inf, "frequency grid is empty"
    )
    temp = eq.temperature
    mu = eq.chemical_potential
    temp < 0.0 && return KC.InvariantCheckResult(
        :fdt, false, Inf, "negative lead temperature T=$temp"
    )
    max_err = 0.0
    for ω in grid
        f = fermi_distribution(ω, mu, temp)
        diff = lesser(G, ω) + f * (retarded(G, ω) - advanced(G, ω))
        err = Float64(norm(diff))
        if !isfinite(err)
            return KC.InvariantCheckResult(
                :fdt, false, Inf, "non-finite FDT residual encountered at ω=$ω"
            )
        end
        max_err = max(max_err, err)
    end
    passed = max_err <= tol
    details = if passed
        "fermionic equilibrium FDT G^<(ω) = -f(ω)(G^R(ω) - G^A(ω)) holds within atol=$tol"
    else
        "fermionic equilibrium FDT violated: max ||G^< + f(G^R - G^A)|| = $max_err"
    end
    return KC.InvariantCheckResult(:fdt, passed, max_err, details)
end

function KC.check_fdt(
        G::CaldeiraLeggettGreens;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
    )::KC.InvariantCheckResult
    tol = Float64(atol)
    temp = Float64(temperature(G.bath))
    temp < 0.0 && return KC.InvariantCheckResult(
        :fdt, false, Inf, "negative bath temperature T=$temp"
    )
    max_err = 0.0
    n_checked = 0
    for ω in grid
        abs(ω) <= 1.0e-12 && continue
        n_checked += 1
        c = coth_half(ω, temp)
        diff = keldysh(G, ω) + im * spectral_function(G, ω) * c
        err = Float64(abs(diff))
        if !isfinite(err)
            return KC.InvariantCheckResult(
                :fdt, false, Inf, "non-finite FDT residual encountered at ω=$ω"
            )
        end
        max_err = max(max_err, err)
    end
    n_checked == 0 && return KC.InvariantCheckResult(
        :fdt, false, Inf, "no nonzero frequencies in grid"
    )
    passed = max_err <= tol
    details = if passed
        "bosonic equilibrium FDT G^K(ω) = -i A(ω) coth(ω / 2T) holds within atol=$tol"
    else
        "bosonic equilibrium FDT violated: max |G^K + i A coth(ω / 2T)| = $max_err"
    end
    return KC.InvariantCheckResult(:fdt, passed, max_err, details)
end

"""
    check_kms(G::AbstractGreensSolution; grid, atol = 1e-8) -> KeldyshContraction.InvariantCheckResult

Verify the Kubo-Martin-Schwinger detailed-balance relation on an equilibrium solution `G`.

Checks `G^<(ω) = -exp(-β (ω - μ)) G^>(ω)` for [`FermionQuadraticGreens`](@ref) and
`G^<(ω) = exp(-β ω) G^>(ω)` for [`CaldeiraLeggettGreens`](@ref).
"""
function KC.check_kms(
        G::FermionQuadraticGreens;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
    )::KC.InvariantCheckResult
    tol = Float64(atol)
    eq = equilibrium_state(G)
    if !eq.is_equilibrium
        return KC.InvariantCheckResult(:kms, false, eq.mismatch, eq.reason)
    end
    isempty(grid) && return KC.InvariantCheckResult(
        :kms, false, Inf, "frequency grid is empty"
    )
    temp = eq.temperature
    mu = eq.chemical_potential
    temp < 0.0 && return KC.InvariantCheckResult(
        :kms, false, Inf, "negative lead temperature T=$temp"
    )
    if iszero(temp)
        max_err = 0.0
        n_checked = 0
        for ω in grid
            delta = Float64(ω) - mu
            abs(delta) <= 1.0e-12 && continue
            n_checked += 1
            err = delta > 0.0 ? Float64(norm(lesser(G, ω))) : Float64(norm(greater(G, ω)))
            if !isfinite(err)
                return KC.InvariantCheckResult(
                    :kms, false, Inf, "non-finite KMS residual encountered at ω=$ω"
                )
            end
            max_err = max(max_err, err)
        end
        n_checked == 0 && return KC.InvariantCheckResult(
            :kms, false, Inf, "no frequencies away from chemical potential in grid"
        )
        passed = max_err <= tol
        details = if passed
            "zero-temperature fermionic KMS limit holds across $n_checked frequencies within atol=$tol"
        else
            "zero-temperature fermionic KMS limit violated: max error = $max_err"
        end
        return KC.InvariantCheckResult(:kms, passed, max_err, details)
    end
    beta = inv(temp)
    max_err = 0.0
    n_checked = 0
    for ω in grid
        x = beta * (Float64(ω) - mu)
        abs(x) < 30.0 || continue
        n_checked += 1
        gl = lesser(G, ω)
        gg = greater(G, ω)
        diff = x >= 0.0 ? (gl + exp(-x) * gg) : (exp(x) * gl + gg)
        err = Float64(norm(diff))
        if !isfinite(err)
            return KC.InvariantCheckResult(
                :kms, false, Inf, "non-finite KMS residual encountered at ω=$ω"
            )
        end
        max_err = max(max_err, err)
    end
    if n_checked == 0
        for ω in grid
            x = beta * (Float64(ω) - mu)
            n_checked += 1
            gl = lesser(G, ω)
            gg = greater(G, ω)
            diff = x >= 0.0 ? (gl + exp(-x) * gg) : (exp(x) * gl + gg)
            err = Float64(norm(diff))
            if !isfinite(err)
                return KC.InvariantCheckResult(
                    :kms, false, Inf, "non-finite KMS residual encountered at ω=$ω"
                )
            end
            max_err = max(max_err, err)
        end
    end
    passed = max_err <= tol
    details = if passed
        "fermionic KMS relation G^<(ω) = -exp(-β(ω - μ)) G^>(ω) holds across $n_checked frequencies within atol=$tol"
    else
        "fermionic KMS relation violated: max residual = $max_err"
    end
    return KC.InvariantCheckResult(:kms, passed, max_err, details)
end

function KC.check_kms(
        G::CaldeiraLeggettGreens;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
    )::KC.InvariantCheckResult
    tol = Float64(atol)
    temp = Float64(temperature(G.bath))
    temp < 0.0 && return KC.InvariantCheckResult(
        :kms, false, Inf, "negative bath temperature T=$temp"
    )
    if iszero(temp)
        max_err = 0.0
        n_checked = 0
        for ω in grid
            abs(ω) <= 1.0e-12 && continue
            n_checked += 1
            err = ω > 0 ? Float64(abs(lesser(G, ω))) : Float64(abs(greater(G, ω)))
            if !isfinite(err)
                return KC.InvariantCheckResult(
                    :kms, false, Inf, "non-finite KMS residual encountered at ω=$ω"
                )
            end
            max_err = max(max_err, err)
        end
        n_checked == 0 && return KC.InvariantCheckResult(
            :kms, false, Inf, "no nonzero frequencies in grid"
        )
        passed = max_err <= tol
        details = if passed
            "zero-temperature bosonic KMS limit holds across $n_checked frequencies within atol=$tol"
        else
            "zero-temperature bosonic KMS limit violated: max error = $max_err"
        end
        return KC.InvariantCheckResult(:kms, passed, max_err, details)
    end
    beta = inv(temp)
    max_err = 0.0
    n_checked = 0
    for ω in grid
        abs(ω) <= 1.0e-12 && continue
        x = beta * Float64(ω)
        abs(x) < 30.0 || continue
        n_checked += 1
        gl = lesser(G, ω)
        gg = greater(G, ω)
        diff = x >= 0.0 ? (gl - exp(-x) * gg) : (exp(x) * gl - gg)
        err = Float64(abs(diff))
        if !isfinite(err)
            return KC.InvariantCheckResult(
                :kms, false, Inf, "non-finite KMS residual encountered at ω=$ω"
            )
        end
        max_err = max(max_err, err)
    end
    if n_checked == 0
        for ω in grid
            abs(ω) <= 1.0e-12 && continue
            x = beta * Float64(ω)
            n_checked += 1
            gl = lesser(G, ω)
            gg = greater(G, ω)
            diff = x >= 0.0 ? (gl - exp(-x) * gg) : (exp(x) * gl - gg)
            err = Float64(abs(diff))
            if !isfinite(err)
                return KC.InvariantCheckResult(
                    :kms, false, Inf, "non-finite KMS residual encountered at ω=$ω"
                )
            end
            max_err = max(max_err, err)
        end
    end
    n_checked == 0 && return KC.InvariantCheckResult(
        :kms, false, Inf, "no nonzero frequencies in grid"
    )
    passed = max_err <= tol
    details = if passed
        "bosonic KMS relation G^<(ω) = exp(-β ω) G^>(ω) holds across $n_checked frequencies within atol=$tol"
    else
        "bosonic KMS relation violated: max residual = $max_err"
    end
    return KC.InvariantCheckResult(:kms, passed, max_err, details)
end

"""
    check_conservation(G::FermionQuadraticGreens; atol = 1e-6) -> KeldyshContraction.InvariantCheckResult

Verify steady-state particle-current conservation `|∑_α I_α| <= atol` across all leads
attached to `G`.
"""
function KC.check_conservation(
        G::FermionQuadraticGreens; atol::Real = 1.0e-6
    )::KC.InvariantCheckResult
    tol = Float64(atol)
    if isempty(G.leads)
        return KC.InvariantCheckResult(
            :conservation, true, 0.0, "no leads attached; net current is identically zero"
        )
    end
    total = 0.0
    for lead in G.leads
        total += Float64(particle_current(G, lead))
    end
    err = abs(total)
    passed = isfinite(err) && err <= tol
    details = if passed
        "steady-state current conservation |∑_α I_α| <= $tol holds (residual = $err)"
    else
        "steady-state current conservation violated: |∑_α I_α| = $err"
    end
    return KC.InvariantCheckResult(:conservation, passed, isfinite(err) ? err : Inf, details)
end

"""
    check_invariants(G::AbstractGreensSolution; kwargs...) -> KeldyshContraction.InvariantReport

Run all applicable physical invariant checks for `G` and return a
`KeldyshContraction.InvariantReport`.

Applies to [`FermionQuadraticGreens`](@ref), [`CaldeiraLeggettGreens`](@ref),
[`NambuKeldyshGreens`](@ref), and diagonal [`EOMGreensSolution`](@ref).
"""
function KC.check_invariants(
        G::FermionQuadraticGreens;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
        sum_rule_atol::Real = max(Float64(atol), 1.0e-4),
        conservation_atol::Real = max(Float64(atol), 1.0e-6),
    )::KC.InvariantReport
    checks = KC.InvariantCheckResult[
        KC.check_causality(G; grid, atol),
        check_sum_rule(G; atol = sum_rule_atol),
        KC.check_conservation(G; atol = conservation_atol),
    ]
    eq = equilibrium_state(G)
    if eq.is_equilibrium
        push!(checks, KC.check_fdt(G; grid, atol))
        push!(checks, KC.check_kms(G; grid, atol))
    end
    return KC.InvariantReport(all(c -> c.passed, checks), checks)
end

function KC.check_invariants(
        G::CaldeiraLeggettGreens;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
        sum_rule_atol::Real = max(Float64(atol), 1.0e-4),
    )::KC.InvariantReport
    frame = coupling_frame(G.bath)
    checks = KC.InvariantCheckResult[
        KC.check_causality(G; grid, atol),
    ]
    if frame isa FullCoupling || frame isa WhiteNoiseMarkov
        push!(checks, check_sum_rule(G; atol = sum_rule_atol))
    end
    if !(frame isa WhiteNoiseMarkov)
        push!(checks, KC.check_fdt(G; grid, atol))
        if temperature(G.bath) > 0
            push!(checks, KC.check_kms(G; grid, atol))
        end
    end
    return KC.InvariantReport(all(c -> c.passed, checks), checks)
end

function KC.check_invariants(
        G::NambuKeldyshGreens;
        atol::Real = 1.0e-8,
    )::KC.InvariantReport
    checks = KC.InvariantCheckResult[
        KC.check_causality(G; atol),
    ]
    return KC.InvariantReport(all(c -> c.passed, checks), checks)
end
