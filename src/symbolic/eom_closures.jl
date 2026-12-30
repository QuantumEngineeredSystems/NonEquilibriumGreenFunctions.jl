function accumulate_rhs_term!(
        rhs_order::Vector{SQA.QTerm{A}},
        rhs_map::Dict{SQA.QTerm{A}, SQA.Coeff},
        term::SQA.QTerm{A},
        coeff::SQA.Coeff,
    ) where {A}
    iszero(coeff) && return nothing
    if haskey(rhs_map, term)
        rhs_map[term] = rhs_map[term] + coeff
    else
        push!(rhs_order, term)
        rhs_map[term] = coeff
    end
    return nothing
end

function finalize_rhs_pairs(
        rhs_order::Vector{SQA.QTerm{A}},
        rhs_map::Dict{SQA.QTerm{A}, SQA.Coeff},
    )::Vector{Pair{SQA.QTerm{A}, SQA.Coeff}} where {A}
    out = Pair{SQA.QTerm{A}, SQA.Coeff}[]
    for term in rhs_order
        coeff = rhs_map[term]
        iszero(coeff) && continue
        push!(out, term => coeff)
    end
    return out
end

function can_wick_pair(a::SQA.Op, b::SQA.Op)::Bool
    return (is_fermion_create(a) && is_fermion_destroy(b)) ||
        (is_fermion_destroy(a) && is_fermion_create(b))
end

function all_fermionic_ops(ops::Vector{<:SQA.Op})::Bool
    for op in ops
        (is_fermion_destroy(op) || is_fermion_create(op)) || return false
    end
    return true
end

function permutation_sign_5(a::Int, b::Int, c::Int, d::Int, e::Int)::Int
    t = (a, b, c, d, e)
    inv_count = 0
    @inbounds for u in 1:4, v in (u + 1):5
        t[u] > t[v] && (inv_count += 1)
    end
    return iseven(inv_count) ? 1 : -1
end

function product_without_pair(
        ops::Vector{SQA.Op{A}},
        i::Int,
        j::Int,
    )::SQA.QAdd{A} where {A}
    rem_qadd = one(SQA.QAdd{A})
    @inbounds for k in eachindex(ops)
        (k == i || k == j) && continue
        rem_qadd = rem_qadd * ops[k]
    end
    return rem_qadd
end

function any_term_tracked(
        q::SQA.QAdd{A},
        tracked_set::Set{SQA.QTerm{A}},
    )::Bool where {A}
    for (rem_term, rem_coeff) in q
        iszero(rem_coeff) && continue
        isempty(rem_term.ops) && continue
        rem_term in tracked_set && return true
    end
    return false
end

function wick_decouple_term!(
        rhs_order::Vector{SQA.QTerm{A}},
        rhs_map::Dict{SQA.QTerm{A}, SQA.Coeff},
        dropped::Vector{Pair{SQA.QTerm{A}, SQA.Coeff}},
        term::SQA.QTerm{A},
        coeff::SQA.Coeff,
        tracked_set::Set{SQA.QTerm{A}},
        allow_higher_order::Bool,
    ) where {A}
    ops = term.ops
    n_ops = length(ops)
    if n_ops == 3 && all_fermionic_ops(ops)
        o1, o2, o3 = ops[1], ops[2], ops[3]
        matched_any = false
        untracked_contribs = Pair{SQA.QTerm{A}, SQA.Coeff}[]
        for (oa, ob, rem, sgn) in ((o1, o2, o3, 1), (o1, o3, o2, -1), (o2, o3, o1, 1))
            can_wick_pair(oa, ob) || continue
            rem_term = op_to_term(rem)
            avg_coeff = SQA.Coeff(SQA.average(oa * ob))
            contrib = sgn * coeff * avg_coeff
            iszero(contrib) && continue
            if rem_term in tracked_set
                accumulate_rhs_term!(rhs_order, rhs_map, rem_term, contrib)
                matched_any = true
            else
                push!(untracked_contribs, rem_term => contrib)
            end
        end
        if matched_any
            append!(dropped, untracked_contribs)
        else
            push!(dropped, term => coeff)
        end
        return nothing
    end

    if allow_higher_order && n_ops == 5 && all_fermionic_ops(ops)
        matched_any = false
        untracked_contribs = Pair{SQA.QTerm{A}, SQA.Coeff}[]
        pair_tracked = zeros(Bool, 5, 5)

        # Single-pair Wick contractions onto tracked 3-operator terms.
        for i in 1:4, j in (i + 1):5
            oa = ops[i]
            ob = ops[j]
            can_wick_pair(oa, ob) || continue
            sgn = iseven(j - i - 1) ? 1 : -1
            rem_qadd = product_without_pair(ops, i, j)
            pair_tracked[i, j] = any_term_tracked(rem_qadd, tracked_set)
            avg_coeff = SQA.Coeff(SQA.average(oa * ob))
            for (rem_term, rem_coeff) in rem_qadd
                isempty(rem_term.ops) && continue
                contrib = sgn * coeff * rem_coeff * avg_coeff
                iszero(contrib) && continue
                if rem_term in tracked_set
                    accumulate_rhs_term!(rhs_order, rhs_map, rem_term, contrib)
                    matched_any = true
                else
                    push!(untracked_contribs, rem_term => contrib)
                end
            end
        end

        # Double-pair Wick cumulant correction onto tracked 1-operator terms:
        # every double-pair {(i, j), (p, q)} leaving o_m gets total quasi-free weight +1,
        # so subtract (c - 1) where c in {0, 1, 2} is how many single-pair remainders were kept.
        for i in 1:2, j in (i + 1):5
            can_wick_pair(ops[i], ops[j]) || continue
            for p in (i + 1):4
                p == j && continue
                for q in (p + 1):5
                    q == j && continue
                    can_wick_pair(ops[p], ops[q]) || continue
                    m = 15 - i - j - p - q
                    count_tracked = (pair_tracked[i, j] ? 1 : 0) + (pair_tracked[p, q] ? 1 : 0)
                    weight = 1 - count_tracked
                    weight == 0 && continue
                    rem_term = op_to_term(ops[m])
                    sgn = permutation_sign_5(i, j, p, q, m)
                    avg_ij = SQA.Coeff(SQA.average(ops[i] * ops[j]))
                    avg_pq = SQA.Coeff(SQA.average(ops[p] * ops[q]))
                    contrib = (weight * sgn) * coeff * avg_ij * avg_pq
                    iszero(contrib) && continue
                    if rem_term in tracked_set
                        accumulate_rhs_term!(rhs_order, rhs_map, rem_term, contrib)
                        matched_any = true
                    else
                        push!(untracked_contribs, rem_term => contrib)
                    end
                end
            end
        end

        if matched_any
            append!(dropped, untracked_contribs)
        else
            push!(dropped, term => coeff)
        end
        return nothing
    end

    if allow_higher_order && n_ops >= 7 && isodd(n_ops) && all_fermionic_ops(ops)
        matched_any = false
        untracked_contribs = Pair{SQA.QTerm{A}, SQA.Coeff}[]
        for i in 1:(n_ops - 1), j in (i + 1):n_ops
            oa = ops[i]
            ob = ops[j]
            can_wick_pair(oa, ob) || continue
            sgn = iseven(j - i - 1) ? 1 : -1
            rem_qadd = product_without_pair(ops, i, j)
            avg_coeff = SQA.Coeff(SQA.average(oa * ob))
            for (rem_term, rem_coeff) in rem_qadd
                isempty(rem_term.ops) && continue
                contrib = sgn * coeff * rem_coeff * avg_coeff
                iszero(contrib) && continue
                if rem_term in tracked_set
                    accumulate_rhs_term!(rhs_order, rhs_map, rem_term, contrib)
                    matched_any = true
                else
                    push!(untracked_contribs, rem_term => contrib)
                end
            end
        end
        if matched_any
            append!(dropped, untracked_contribs)
        else
            push!(dropped, term => coeff)
        end
        return nothing
    end

    push!(dropped, term => coeff)
    return nothing
end

function apply_hubbard_i_bath_closure!(
        se_terms::Vector{LeadSelfEnergyTerm{A}},
        dropped::Vector{Pair{SQA.QTerm{A}, SQA.Coeff}},
        term::SQA.QTerm{A},
        leads::Tuple,
    )::Bool where {A}
    found, is_hole, unpaired_idx = find_unpaired_fermion_op(term)
    found || return false
    unpaired_op = term.ops[unpaired_idx]
    ann_op = is_hole ? adjoint(unpaired_op) : unpaired_op
    for (alpha, lead) in enumerate(leads)
        if ann_op in coupling_operators(lead)
            entry = LeadSelfEnergyTerm{A}(alpha, term, is_hole)
            entry in se_terms || push!(se_terms, entry)
        end
    end
    # Record the Hubbard-I atomic-limit composite bath decoupling approximation
    # (neglecting bath-assisted fluctuation commutators on paired operators).
    push!(dropped, term => one(SQA.Coeff))
    return true
end

function apply_wick_closure(
        eqs::GreensEquations{A, L},
        method::M,
        allow_higher_order::Bool,
        truncate_to_single_op::Bool,
        close_composite_baths::Bool,
    )::GreensEquations{A, L, M} where {A, L <: Tuple, M <: AbstractClosureMethod}
    unclosed_bath_set = Set{SQA.QTerm{A}}(eqs.unclosed_bath_terms)

    kept_indices = Int[]
    for (idx, eq) in enumerate(eqs.equations)
        if !truncate_to_single_op || idx == 1 || length(eq.lhs_op.ops) == 1
            push!(kept_indices, idx)
        end
    end

    tracked = SQA.QTerm{A}[eqs.tracked[idx] for idx in kept_indices]
    tracked_set = Set{SQA.QTerm{A}}(tracked)
    new_equations = Vector{GreensEquation{A}}(undef, length(kept_indices))
    remaining_unclosed_bath = SQA.QTerm{A}[]

    for (out_idx, src_idx) in enumerate(kept_indices)
        eq = eqs.equations[src_idx]
        rhs_order = SQA.QTerm{A}[]
        rhs_map = Dict{SQA.QTerm{A}, SQA.Coeff}()
        dropped = copy(eq.dropped_terms)
        se_terms = copy(eq.self_energy_terms)

        for (term, coeff) in eq.rhs_terms
            iszero(coeff) && continue
            if term in tracked_set
                accumulate_rhs_term!(rhs_order, rhs_map, term, coeff)
            else
                wick_decouple_term!(
                    rhs_order,
                    rhs_map,
                    dropped,
                    term,
                    coeff,
                    tracked_set,
                    allow_higher_order,
                )
            end
        end

        if eq.lhs_op in unclosed_bath_set
            if close_composite_baths
                closed_ok = apply_hubbard_i_bath_closure!(se_terms, dropped, eq.lhs_op, eqs.leads)
                closed_ok || push!(remaining_unclosed_bath, eq.lhs_op)
            else
                push!(remaining_unclosed_bath, eq.lhs_op)
            end
        end

        new_equations[out_idx] = GreensEquation{A}(
            eq.lhs_op,
            eq.inhomogeneous,
            finalize_rhs_pairs(rhs_order, rhs_map),
            se_terms,
            dropped,
        )
    end

    open_terms = collect_open_terms(new_equations, tracked)
    return GreensEquations{A, L, M}(
        eqs.target,
        eqs.root_coeff,
        eqs.statistics,
        eqs.order,
        tracked,
        new_equations,
        open_terms,
        remaining_unclosed_bath,
        eqs.leads,
        method,
    )
end

function insert_replacement_pair!(
        rhs_order::Vector{SQA.QTerm{A}},
        rhs_map::Dict{SQA.QTerm{A}, SQA.Coeff},
        key::SQA.QTerm{A},
        val,
        ::SQA.QAdd{A},
    ) where {A}
    c = SQA.Coeff(val)
    isempty(key.ops) && return nothing
    accumulate_rhs_term!(rhs_order, rhs_map, key, c)
    return nothing
end

function insert_replacement_pair!(
        rhs_order::Vector{SQA.QTerm{A}},
        rhs_map::Dict{SQA.QTerm{A}, SQA.Coeff},
        key::SQA.QTerm,
        val,
        zero_alg::SQA.QAdd{A},
    ) where {A}
    q = term_to_qadd(key) + zero_alg
    c = SQA.Coeff(val)
    for (term, kc) in q
        isempty(term.ops) && continue
        accumulate_rhs_term!(rhs_order, rhs_map, term, kc * c)
    end
    return nothing
end

function insert_replacement_pair!(
        rhs_order::Vector{SQA.QTerm{A}},
        rhs_map::Dict{SQA.QTerm{A}, SQA.Coeff},
        key::SQA.Op,
        val,
        zero_alg::SQA.QAdd{A},
    ) where {A}
    q = +key + zero_alg
    c = SQA.Coeff(val)
    for (term, kc) in q
        isempty(term.ops) && continue
        accumulate_rhs_term!(rhs_order, rhs_map, term, kc * c)
    end
    return nothing
end

function insert_replacement_pair!(
        rhs_order::Vector{SQA.QTerm{A}},
        rhs_map::Dict{SQA.QTerm{A}, SQA.Coeff},
        key::SQA.QAdd,
        val,
        zero_alg::SQA.QAdd{A},
    ) where {A}
    q = key + zero_alg
    c = SQA.Coeff(val)
    for (term, kc) in q
        isempty(term.ops) && continue
        accumulate_rhs_term!(rhs_order, rhs_map, term, kc * c)
    end
    return nothing
end

"""
    close_equations(eqs::GreensEquations, method::AbstractClosureMethod) -> GreensEquations

Close a symbolic Green's-function hierarchy `eqs` using `method`.

- [`ExactClosure`](@ref): verifies that no open operators or unclosed composite bath
  couplings remain, throwing `ArgumentError` otherwise.
- [`Hartree`](@ref): truncates tracked equations to single-particle operators and
  Wick-contracts three-operator fermionic terms onto tracked operators.
- [`HubbardI`](@ref): preserves equations up to second order, applies atomic-limit lead
  self-energy decoupling to composite bath-coupled propagators, and Wick-contracts
  remaining higher-order open terms with exact disconnected cumulant subtraction. Throws
  `ArgumentError` if `eqs.order < 2` with open composite terms.
- [`DecouplingRule`](@ref): applies a user-provided replacement rule to each open term.

See also [`greens_equations`](@ref), [`hierarchy_report`](@ref), [`steady_state_greens`](@ref).
"""
function close_equations(
        eqs::GreensEquations{A, L},
        method::ExactClosure,
    )::GreensEquations{A, L, ExactClosure} where {A, L <: Tuple}
    if !isempty(eqs.open_terms)
        open_str = join(map(t -> string(term_to_qadd(t)), eqs.open_terms), ", ")
        throw(
            ArgumentError(
                "ExactClosure failed: $(length(eqs.open_terms)) open operator term(s) remain unclosed: $open_str",
            ),
        )
    end
    if !isempty(eqs.unclosed_bath_terms)
        bath_str = join(map(t -> string(term_to_qadd(t)), eqs.unclosed_bath_terms), ", ")
        throw(
            ArgumentError(
                "ExactClosure failed: $(length(eqs.unclosed_bath_terms)) composite operator(s) have unclosed bath couplings ($bath_str); apply an approximate closure such as HubbardI() or Hartree()",
            ),
        )
    end
    return GreensEquations{A, L, ExactClosure}(
        eqs.target,
        eqs.root_coeff,
        eqs.statistics,
        eqs.order,
        copy(eqs.tracked),
        copy(eqs.equations),
        SQA.QTerm{A}[],
        SQA.QTerm{A}[],
        eqs.leads,
        method,
    )
end

function close_equations(
        eqs::GreensEquations{A, L},
        method::Hartree,
    )::GreensEquations{A, L, Hartree} where {A, L <: Tuple}
    return apply_wick_closure(eqs, method, false, true, false)
end

function close_equations(
        eqs::GreensEquations{A, L},
        method::HubbardI,
    )::GreensEquations{A, L, HubbardI} where {A, L <: Tuple}
    if eqs.order < 2 && any(t -> length(t.ops) >= 3, eqs.open_terms)
        throw(
            ArgumentError(
                "HubbardI closure requires hierarchy order >= 2 when composite open terms are present (got order = $(eqs.order)); construct the hierarchy with `order = 2` or use `Hartree()` for order = 1",
            ),
        )
    end
    return apply_wick_closure(eqs, method, true, false, true)
end

function close_equations(
        eqs::GreensEquations{A, L},
        method::DecouplingRule{F},
    )::GreensEquations{A, L, DecouplingRule{F}} where {A, L <: Tuple, F}
    tracked = copy(eqs.tracked)
    tracked_set = Set{SQA.QTerm{A}}(tracked)
    zero_alg = 0 * eqs.target
    new_equations = Vector{GreensEquation{A}}(undef, length(eqs.equations))

    for (idx, eq) in enumerate(eqs.equations)
        rhs_order = SQA.QTerm{A}[]
        rhs_map = Dict{SQA.QTerm{A}, SQA.Coeff}()
        dropped = copy(eq.dropped_terms)

        for (term, coeff) in eq.rhs_terms
            iszero(coeff) && continue
            if term in tracked_set
                accumulate_rhs_term!(rhs_order, rhs_map, term, coeff)
            else
                push!(dropped, term => coeff)
                replacements = method.rule(term, coeff, tracked)
                for pair in replacements
                    pair isa Pair || throw(
                        ArgumentError(
                            "DecouplingRule must return an iterable of Pair entries, got $(typeof(pair))",
                        ),
                    )
                    insert_replacement_pair!(rhs_order, rhs_map, pair.first, pair.second, zero_alg)
                end
            end
        end

        new_equations[idx] = GreensEquation{A}(
            eq.lhs_op,
            eq.inhomogeneous,
            finalize_rhs_pairs(rhs_order, rhs_map),
            copy(eq.self_energy_terms),
            dropped,
        )
    end

    open_terms = collect_open_terms(new_equations, tracked)
    remaining_unclosed_bath = SQA.QTerm{A}[t for t in eqs.unclosed_bath_terms if t in tracked_set]
    return GreensEquations{A, L, DecouplingRule{F}}(
        eqs.target,
        eqs.root_coeff,
        eqs.statistics,
        eqs.order,
        tracked,
        new_equations,
        open_terms,
        remaining_unclosed_bath,
        eqs.leads,
        method,
    )
end
