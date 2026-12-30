struct SelfEnergyEntry
    lead_index::Int
    col::Int
    is_hole::Bool
end

"""
    EOMGreensSolution{L <: Tuple, LC <: AbstractLesserClosure} <: AbstractGreensSolution

Numeric steady-state Green's-function solver lowered from a closed [`GreensEquations`](@ref)
hierarchy via [`steady_state_greens`](@ref).

# Fields
- `hamiltonian_matrix::Matrix{ComplexF64}`: evaluated symbolic coupling matrix `K` in
  `M(ω) = ω * I - K - Σ_eom(ω)`.
- `inhomogeneous::Vector{ComplexF64}`: evaluated inhomogeneous vector scaled by the root
  operator prefactor.
- `self_energy_map::Vector{Vector{SelfEnergyEntry}}`: per-equation lead self-energy
  couplings carrying lead index, column index, and particle/hole channel.
- `leads::L`: tuple of attached [`FermionLead`](@ref) reservoirs.
- `statistics::Int`: grading sign (`+1` fermionic, `-1` bosonic).
- `lesser_closure::LC`: lesser Green's-function reconstruction policy.
- `is_diagonal::Bool`: `true` when `B == A'`, enabling diagonal conjugate, spectral, and
  lesser identities.
- `is_exact_single_particle::Bool`: `true` for exact closed single-particle fermionic
  hierarchies where exact Keldysh lesser evaluation applies.
- `root_is_hole::Bool`: `true` when the root operator `A` is a single creation operator.
"""
struct EOMGreensSolution{L <: Tuple, LC <: AbstractLesserClosure} <: AbstractGreensSolution
    hamiltonian_matrix::Matrix{ComplexF64}
    inhomogeneous::Vector{ComplexF64}
    self_energy_map::Vector{Vector{SelfEnergyEntry}}
    leads::L
    statistics::Int
    lesser_closure::LC
    is_diagonal::Bool
    is_exact_single_particle::Bool
    root_is_hole::Bool
end

function register_average_entry!(
        term_avgs::Dict{SQA.QTerm{A}, ComplexF64},
        scalar_avgs::Dict{Any, Any},
        q::SQA.QAdd{A},
        val::ComplexF64,
        param_dict::Dict{Any, Any},
    ) where {A}
    length(q) == 1 || throw(
        ArgumentError("averages key `$q` must represent a single operator monomial"),
    )
    term, coeff = first(q)
    isempty(term.ops) && throw(
        ArgumentError("averages key `$q` must contain at least one operator"),
    )
    c_val = evaluate_numeric_coeff(coeff, param_dict)
    iszero(c_val) && throw(ArgumentError("averages key `$q` has zero coefficient"))
    v_norm = val / c_val
    term_avgs[term] = v_norm
    scalar_avgs[SQA.average(term_to_qadd(term))] = iszero(imag(v_norm)) ? real(v_norm) : v_norm

    adj_q = adjoint(term_to_qadd(term))
    if length(adj_q) == 1
        adj_term, adj_coeff = first(adj_q)
        if !isempty(adj_term.ops) && !haskey(term_avgs, adj_term)
            adj_c = evaluate_numeric_coeff(adj_coeff, param_dict)
            if !iszero(adj_c)
                adj_val = conj(v_norm) / adj_c
                term_avgs[adj_term] = adj_val
                scalar_avgs[SQA.average(term_to_qadd(adj_term))] =
                    iszero(imag(adj_val)) ? real(adj_val) : adj_val
            end
        end
    end
    return nothing
end

function normalize_averages(
        averages,
        param_dict::Dict{Any, Any},
        zero_alg::SQA.QAdd{A},
    ) where {A}
    term_avgs = Dict{SQA.QTerm{A}, ComplexF64}()
    scalar_avgs = Dict{Any, Any}()
    for entry in averages
        entry isa Pair || throw(
            ArgumentError(
                "averages must be an AbstractDict or iterable of Pair entries, got $(typeof(averages))",
            ),
        )
        key, raw_val = entry
        val = evaluate_numeric_coeff(raw_val, param_dict)
        if key isa SQA.QTerm
            register_average_entry!(term_avgs, scalar_avgs, term_to_qadd(key) + zero_alg, val, param_dict)
        elseif key isa SQA.Op
            register_average_entry!(term_avgs, scalar_avgs, +key + zero_alg, val, param_dict)
        elseif key isa SQA.QAdd
            register_average_entry!(term_avgs, scalar_avgs, key + zero_alg, val, param_dict)
        elseif SQA.is_average(key)
            q = SQA.undo_average(key) + zero_alg
            register_average_entry!(term_avgs, scalar_avgs, q, val, param_dict)
        else
            throw(
                ArgumentError(
                    "Unsupported averages key `$key` of type $(typeof(key)); expected Op, QAdd, QTerm, or average(op)",
                ),
            )
        end
    end
    return term_avgs, scalar_avgs
end

function evaluate_eom_coeff(
        coeff::SQA.Coeff,
        combined_rules::ExactScalars.SubstitutionRules,
    )::ComplexF64
    c_sub = isempty(combined_rules) ? coeff : SQA.substitute(coeff, combined_rules)
    num_c = ExactScalars.to_num(c_sub)
    re_vars = Symbolics.get_variables(real(num_c); is_atomic = SQA.is_average)
    im_vars = Symbolics.get_variables(imag(num_c); is_atomic = SQA.is_average)
    zero_avg_dict = Dict{Any, Any}()
    for v in re_vars
        SQA.is_average(v) && (zero_avg_dict[v] = 0.0)
    end
    for v in im_vars
        SQA.is_average(v) && (zero_avg_dict[v] = 0.0)
    end
    if !isempty(zero_avg_dict)
        zero_rules = ExactScalars.compile_rules(zero_avg_dict; conjugates = true)
        c_sub = SQA.substitute(c_sub, zero_rules)
    end
    return ExactScalars.evaluate(ComplexF64, c_sub)
end

function is_single_fermion_term(term::SQA.QTerm)::Bool
    length(term.ops) == 1 || return false
    op = term.ops[1]
    return is_fermion_destroy(op) || is_fermion_create(op)
end

function check_eom_is_diagonal(eqs::GreensEquations{A})::Bool where {A}
    isempty(eqs.tracked) && return false
    root_expr = eqs.root_coeff * term_to_qadd(eqs.tracked[1])
    return iszero(eqs.target - adjoint(root_expr))
end

function check_eom_exact_single_particle(eqs::GreensEquations)::Bool
    eqs.statistics == 1 || return false
    eqs.closure isa ExactClosure || return false
    isempty(eqs.open_terms) || return false
    isempty(eqs.unclosed_bath_terms) || return false
    isempty(eqs.tracked) && return false
    for term in eqs.tracked
        is_single_fermion_term(term) || return false
    end
    for eq in eqs.equations
        isempty(eq.dropped_terms) || return false
    end
    return true
end

"""
    steady_state_greens(eqs::GreensEquations; parameter = Dict{Any, Any}(), averages = Dict{Any, Any}(), lesser::AbstractLesserClosure = EquilibriumKMS()) -> EOMGreensSolution

Lower a closed symbolic [`GreensEquations`](@ref) hierarchy into a numeric
[`EOMGreensSolution`](@ref).

Substitutes scalar parameters from `parameter` and operator expectation values from
`averages`. Throws an `ArgumentError` if `eqs` has unclosed open terms or unclosed
composite bath couplings, if any attached lead does not use [`StaticBias`](@ref), or if a
symbolic parameter remains unbound. Unprovided operator expectation values default to `0.0`.
"""
function steady_state_greens(
        eqs::GreensEquations{A, L};
        parameter = Dict{Any, Any}(),
        averages = Dict{Any, Any}(),
        lesser::LC = EquilibriumKMS(),
    )::EOMGreensSolution{L, LC} where {A, L <: Tuple, LC <: AbstractLesserClosure}
    isempty(eqs.open_terms) || throw(
        ArgumentError(
            "Cannot solve open GreensEquations hierarchy with $(length(eqs.open_terms)) unclosed operator(s); call `close_equations` first",
        ),
    )
    isempty(eqs.unclosed_bath_terms) || throw(
        ArgumentError(
            "Cannot solve GreensEquations hierarchy with $(length(eqs.unclosed_bath_terms)) unclosed composite bath coupling(s); call `close_equations` with HubbardI() or Hartree() first",
        ),
    )
    for lead in eqs.leads
        chemical_potential(lead) isa StaticBias || throw(
            ArgumentError(
                "steady_state_greens requires StaticBias on lead :$(reservoir_name(lead))",
            ),
        )
    end

    param_dict = normalize_parameter_dict(parameter)
    zero_alg = 0 * eqs.target
    term_avgs, scalar_avgs = normalize_averages(averages, param_dict, zero_alg)

    combined_dict = merge(param_dict, scalar_avgs)
    combined_rules = ExactScalars.compile_rules(combined_dict; conjugates = true)
    root_scale = evaluate_eom_coeff(eqs.root_coeff, combined_rules)

    n = length(eqs.tracked)
    term_index = Dict{SQA.QTerm{A}, Int}()
    sizehint!(term_index, n)
    for (idx, term) in enumerate(eqs.tracked)
        term_index[term] = idx
    end

    hamiltonian_matrix = zeros(ComplexF64, n, n)
    inhomogeneous = zeros(ComplexF64, n)
    self_energy_map = Vector{Vector{SelfEnergyEntry}}(undef, n)

    for (row, eq) in enumerate(eqs.equations)
        acc = ComplexF64(0.0, 0.0)
        for (term, coeff) in eq.inhomogeneous
            c_val = evaluate_eom_coeff(coeff, combined_rules)
            iszero(c_val) && continue
            if isempty(term.ops)
                acc += c_val
            else
                acc += c_val * get(term_avgs, term, ComplexF64(0.0, 0.0))
            end
        end
        inhomogeneous[row] = root_scale * acc

        for (term, coeff) in eq.rhs_terms
            col = get(term_index, term, 0)
            col == 0 && throw(
                ArgumentError(
                    "Untracked operator `$(term_to_qadd(term))` found in closed equation for `$(term_to_qadd(eq.lhs_op))`",
                ),
            )
            hamiltonian_matrix[row, col] += evaluate_eom_coeff(coeff, combined_rules)
        end

        se_row = SelfEnergyEntry[]
        for se in eq.self_energy_terms
            col = get(term_index, se.op, 0)
            col == 0 && throw(
                ArgumentError(
                    "Self-energy operator `$(term_to_qadd(se.op))` is not in the tracked hierarchy",
                ),
            )
            push!(se_row, SelfEnergyEntry(se.lead_index, col, se.is_hole))
        end
        self_energy_map[row] = se_row
    end

    is_diag = check_eom_is_diagonal(eqs)
    is_exact_sp = check_eom_exact_single_particle(eqs)
    root_is_hole = !isempty(eqs.tracked) &&
        length(eqs.tracked[1].ops) == 1 &&
        is_fermion_create(eqs.tracked[1].ops[1])

    return EOMGreensSolution{L, LC}(
        hamiltonian_matrix,
        inhomogeneous,
        self_energy_map,
        eqs.leads,
        eqs.statistics,
        lesser,
        is_diag,
        is_exact_sp,
        root_is_hole,
    )
end

function require_diagonal_eom(G::EOMGreensSolution, fn_name::AbstractString)::Nothing
    G.is_diagonal || throw(
        ArgumentError(
            "$fn_name on EOMGreensSolution requires a diagonal Green's function (B == A'); for off-diagonal propagators ⟨⟨A; B⟩⟩_ω, only `retarded(G, ω)` is defined",
        ),
    )
    return nothing
end

@inline function lead_retarded_hybridization(
        ::Tuple{},
        ::Int,
        ::Real,
        ::Bool,
        ::Int = 1,
    )::ComplexF64
    throw(BoundsError((), 1))
end

@inline function lead_retarded_hybridization(
        leads::Tuple,
        target_idx::Int,
        ω::Real,
        is_hole::Bool,
        cur_idx::Int = 1,
    )::ComplexF64
    if cur_idx == target_idx
        lead = first(leads)
        if is_hole
            return -conj(hybridization(lead, -ω).retarded)
        end
        return hybridization(lead, ω).retarded
    end
    return lead_retarded_hybridization(Base.tail(leads), target_idx, ω, is_hole, cur_idx + 1)
end

@inline function lead_lesser_hybridization(
        ::Tuple{},
        ::Int,
        ::Real,
        ::Bool,
        ::Int = 1,
    )::ComplexF64
    throw(BoundsError((), 1))
end

@inline function lead_lesser_hybridization(
        leads::Tuple,
        target_idx::Int,
        ω::Real,
        is_hole::Bool,
        cur_idx::Int = 1,
    )::ComplexF64
    if cur_idx == target_idx
        lead = first(leads)
        if is_hole
            hyb_neg = hybridization(lead, -ω)
            gamma_neg = -2.0 * imag(hyb_neg.retarded)
            return ComplexF64(0.0, gamma_neg) - hyb_neg.lesser
        end
        return hybridization(lead, ω).lesser
    end
    return lead_lesser_hybridization(Base.tail(leads), target_idx, ω, is_hole, cur_idx + 1)
end

@inline function lead_retarded_and_lesser_hybridization(
        ::Tuple{},
        ::Int,
        ::Real,
        ::Bool,
        ::Int = 1,
    )::Tuple{ComplexF64, ComplexF64}
    throw(BoundsError((), 1))
end

@inline function lead_retarded_and_lesser_hybridization(
        leads::Tuple,
        target_idx::Int,
        ω::Real,
        is_hole::Bool,
        cur_idx::Int = 1,
    )::Tuple{ComplexF64, ComplexF64}
    if cur_idx == target_idx
        lead = first(leads)
        if is_hole
            hyb_neg = hybridization(lead, -ω)
            sigma_r = -conj(hyb_neg.retarded)
            gamma_neg = -2.0 * imag(hyb_neg.retarded)
            sigma_l = ComplexF64(0.0, gamma_neg) - hyb_neg.lesser
            return (sigma_r, sigma_l)
        end
        hyb = hybridization(lead, ω)
        return (hyb.retarded, hyb.lesser)
    end
    return lead_retarded_and_lesser_hybridization(
        Base.tail(leads), target_idx, ω, is_hole, cur_idx + 1
    )
end

function retarded(G::EOMGreensSolution, ω::Real)::ComplexF64
    n = size(G.hamiltonian_matrix, 1)
    if n == 1
        denom = ComplexF64(ω) - G.hamiltonian_matrix[1, 1]
        @inbounds for entry in G.self_energy_map[1]
            if entry.col == 1
                denom -= lead_retarded_hybridization(G.leads, entry.lead_index, ω, entry.is_hole)
            end
        end
        return G.inhomogeneous[1] / denom
    end
    mat = ComplexF64(ω) * I - G.hamiltonian_matrix
    if !isempty(G.leads)
        @inbounds for row in 1:n
            for entry in G.self_energy_map[row]
                mat[row, entry.col] -=
                    lead_retarded_hybridization(G.leads, entry.lead_index, ω, entry.is_hole)
            end
        end
    end
    return (mat \ G.inhomogeneous)[1]
end

function advanced(G::EOMGreensSolution, ω::Real)::ComplexF64
    require_diagonal_eom(G, "advanced")
    return conj(retarded(G, ω))
end

function spectral_function(G::EOMGreensSolution, ω::Real)::Float64
    require_diagonal_eom(G, "spectral_function")
    return -2.0 * imag(retarded(G, ω))
end

function lesser(G::EOMGreensSolution{L, EquilibriumKMS}, ω::Real)::ComplexF64 where {L <: Tuple}
    require_diagonal_eom(G, "lesser")
    is_eq, temp_eq, mu_eq = fast_equilibrium_params(G.leads)
    if !is_eq
        eq = equilibrium_state(G.leads)
        throw(
            ArgumentError("EquilibriumKMS lesser Green's function requires equilibrated leads: $(eq.reason)"),
        )
    end
    gr = retarded(G, ω)
    im_gr = imag(gr)
    if G.statistics == 1
        mu_eff = G.root_is_hole ? -mu_eq : mu_eq
        f_val = fermi_distribution(ω, mu_eff, temp_eq)
        return ComplexF64(0.0, -2.0 * f_val * im_gr)
    end
    iszero(im_gr) && return ComplexF64(0.0, 0.0)
    n_bose = bose_distribution(ω, temp_eq)
    return ComplexF64(0.0, 2.0 * n_bose * im_gr)
end

function has_any_self_energy_coupling(
        self_energy_map::Vector{Vector{SelfEnergyEntry}}
    )::Bool
    @inbounds for row in self_energy_map
        !isempty(row) && return true
    end
    return false
end

function eom_has_proportional_single_orbital_leads(G::EOMGreensSolution)::Bool
    n = size(G.hamiltonian_matrix, 1)
    n >= 1 || return false
    ref_entries = G.self_energy_map[1]
    isempty(ref_entries) && return false
    @inbounds for entry in ref_entries
        entry.col == 1 || return false
    end
    n == 1 && return true
    ref_set = Set{Tuple{Int, Bool}}()
    for entry in ref_entries
        push!(ref_set, (entry.lead_index, entry.is_hole))
    end
    for row in 2:n
        row_entries = G.self_energy_map[row]
        isempty(row_entries) && continue
        row_set = Set{Tuple{Int, Bool}}()
        for entry in row_entries
            entry.col == row || return false
            push!(row_set, (entry.lead_index, entry.is_hole))
        end
        row_set == ref_set || return false
    end
    return true
end

function eom_exact_single_particle_lesser(G::EOMGreensSolution, ω::Real)::ComplexF64
    n = size(G.hamiltonian_matrix, 1)
    scale = real(G.inhomogeneous[1])
    if n == 1
        denom = ComplexF64(ω) - G.hamiltonian_matrix[1, 1]
        sigma_l = ComplexF64(0.0, 0.0)
        @inbounds for entry in G.self_energy_map[1]
            if entry.col == 1
                sr, sl = lead_retarded_and_lesser_hybridization(
                    G.leads, entry.lead_index, ω, entry.is_hole
                )
                denom -= sr
                sigma_l += sl
            end
        end
        return ComplexF64(scale * abs2(inv(denom)) * sigma_l)
    end
    mat = ComplexF64(ω) * I - G.hamiltonian_matrix
    @inbounds for row in 1:n
        for entry in G.self_energy_map[row]
            mat[row, entry.col] -=
                lead_retarded_hybridization(G.leads, entry.lead_index, ω, entry.is_hole)
        end
    end
    e1 = zeros(ComplexF64, n)
    e1[1] = one(ComplexF64)
    u = transpose(mat) \ e1
    acc = ComplexF64(0.0, 0.0)
    @inbounds for row in 1:n
        for entry in G.self_energy_map[row]
            sigma_l = lead_lesser_hybridization(G.leads, entry.lead_index, ω, entry.is_hole)
            acc += u[row] * sigma_l * conj(u[entry.col])
        end
    end
    return ComplexF64(scale * acc)
end

function lesser(G::EOMGreensSolution{L, NgAnsatz}, ω::Real)::ComplexF64 where {L <: Tuple}
    require_diagonal_eom(G, "lesser")
    G.statistics == 1 || throw(
        ArgumentError("NgAnsatz lesser closure requires fermionic statistics (statistics == +1)"),
    )
    isempty(G.leads) && throw(
        ArgumentError("NgAnsatz lesser closure requires at least one attached lead"),
    )
    if G.is_exact_single_particle
        has_any_self_energy_coupling(G.self_energy_map) || throw(
            ArgumentError("NgAnsatz lesser closure requires at least one lead coupled to the tracked hierarchy"),
        )
        return eom_exact_single_particle_lesser(G, ω)
    end
    eom_has_proportional_single_orbital_leads(G) || throw(
        ArgumentError(
            "NgAnsatz requires proportional single-orbital lead couplings (or an exact closed single-particle hierarchy); spatially separated leads on interacting multi-orbital hierarchies are not supported",
        ),
    )
    sigma_r = ComplexF64(0.0, 0.0)
    sigma_l = ComplexF64(0.0, 0.0)
    @inbounds for entry in G.self_energy_map[1]
        sr, sl = lead_retarded_and_lesser_hybridization(
            G.leads, entry.lead_index, ω, entry.is_hole
        )
        sigma_r += sr
        sigma_l += sl
    end
    gamma_tot = -2.0 * imag(sigma_r)
    gamma_tot > 0.0 || return ComplexF64(0.0, 0.0)
    f_eff = imag(sigma_l) / gamma_tot
    gr = retarded(G, ω)
    return ComplexF64(0.0, -2.0 * f_eff * imag(gr))
end

function greater(G::EOMGreensSolution, ω::Real)::ComplexF64
    require_diagonal_eom(G, "greater")
    gr = retarded(G, ω)
    return lesser(G, ω) + (gr - conj(gr))
end

function keldysh(G::EOMGreensSolution, ω::Real)::ComplexF64
    require_diagonal_eom(G, "keldysh")
    gr = retarded(G, ω)
    return 2.0 * lesser(G, ω) + (gr - conj(gr))
end

function default_frequency_grid(G::EOMGreensSolution)
    h_scale = isempty(G.hamiltonian_matrix) ? 1.0 : Float64(norm(G.hamiltonian_matrix))
    t_max = 0.0
    mu_sum = 0.0
    n_static = 0
    for lead in G.leads
        t_max = max(t_max, Float64(temperature(lead)))
        bias = chemical_potential(lead)
        if bias isa StaticBias
            mu_sum += chemical_potential(bias)
            n_static += 1
        end
    end
    center = n_static > 0 ? mu_sum / n_static : 0.0
    mu_spread = 0.0
    for lead in G.leads
        bias = chemical_potential(lead)
        if bias isa StaticBias
            mu_spread = max(mu_spread, abs(chemical_potential(bias) - center))
        end
    end
    half_width = max(5.0, 2.0 * h_scale + 4.0 * t_max + 2.0 * mu_spread)
    return range(center - half_width, center + half_width; length = 81)
end

function KC.check_causality(
        G::EOMGreensSolution;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
    )::KC.InvariantCheckResult
    require_diagonal_eom(G, "check_causality")
    tol = Float64(atol)
    isempty(grid) && return KC.InvariantCheckResult(
        :causality, false, Inf, "frequency grid is empty",
    )
    max_err = 0.0
    for ω in grid
        a_val = spectral_function(G, ω)
        if !isfinite(a_val)
            return KC.InvariantCheckResult(
                :causality, false, Inf, "non-finite spectral function encountered at ω=$ω",
            )
        end
        max_err = max(max_err, max(0.0, -a_val))
    end
    passed = max_err <= tol
    details = if passed
        "EOM spectral function A(ω) >= 0 holds across $(length(grid)) frequencies within atol=$tol"
    else
        "EOM causality violated: max(-A(ω)) = $max_err"
    end
    return KC.InvariantCheckResult(:causality, passed, max_err, details)
end

function check_sum_rule(G::EOMGreensSolution; atol::Real = 1.0e-4)::KC.InvariantCheckResult
    require_diagonal_eom(G, "check_sum_rule")
    tol = Float64(atol)
    n = size(G.hamiltonian_matrix, 1)
    if n == 0
        return KC.InvariantCheckResult(
            :sum_rule, true, 0.0, "empty EOM hierarchy trivially satisfies spectral sum rule",
        )
    end
    scale = max(1.0, Float64(norm(G.hamiltonian_matrix)))
    pts = Float64[Float64(real(G.hamiltonian_matrix[i, i])) for i in 1:n]
    for ev in eigvals(G.hamiltonian_matrix)
        push!(pts, Float64(real(ev)))
    end
    has_hole = any(row -> any(e -> e.is_hole, row), G.self_energy_map)
    for lead in G.leads
        spec = spectrum(lead)
        if spec isa LorentzianBand
            c = Float64(spec.center)
            w = Float64(spec.width)
            push!(pts, c - w, c, c + w)
            if has_hole
                push!(pts, -c - w, -c, -c + w)
            end
        elseif spec isa TabulatedSpectrum
            f1 = Float64(spec.frequencies[1])
            fn = Float64(spec.frequencies[end])
            push!(pts, f1, fn)
            has_hole && push!(pts, -fn, -f1)
        elseif spec isa DiscreteBath
            for f in spec.frequencies
                ff = Float64(f)
                push!(pts, ff)
                has_hole && push!(pts, -ff)
            end
        end
    end
    lo = min(-scale, minimum(pts) - scale)
    hi = max(scale, maximum(pts) + scale)
    push!(pts, lo, hi)
    breakpoints = deduplicate_breakpoints(pts)

    q_rtol = min(1.0e-7, tol / 100.0)
    q_atol = min(1.0e-9, tol / 100.0)
    integral, quad_err = quadgk(
        ω -> spectral_function(G, ω) / (2.0 * pi),
        -Inf,
        breakpoints...,
        Inf;
        rtol = q_rtol,
        atol = q_atol,
        maxevals = 20_000,
    )
    target = G.inhomogeneous[1]
    err = Float64(abs(integral - target))
    converged = isfinite(err) && isfinite(quad_err) && quad_err <= max(tol, 1.0e-2)
    passed = converged && err <= tol
    details = if passed
        "EOM spectral sum rule ∫ A(ω)/(2π) dω == ⟨[A, B]_η⟩ holds within atol=$tol"
    else
        "EOM spectral sum rule violated: |∫ A(ω)/(2π) dω - $(target)| = $err"
    end
    return KC.InvariantCheckResult(:sum_rule, passed, isfinite(err) ? err : Inf, details)
end

function KC.check_invariants(
        G::EOMGreensSolution;
        grid::AbstractVector{<:Real} = default_frequency_grid(G),
        atol::Real = 1.0e-8,
        sum_rule_atol::Real = max(Float64(atol), 1.0e-4),
    )::KC.InvariantReport
    checks = KC.InvariantCheckResult[
        KC.check_causality(G; grid, atol),
        check_sum_rule(G; atol = sum_rule_atol),
    ]
    return KC.InvariantReport(all(c -> c.passed, checks), checks)
end
