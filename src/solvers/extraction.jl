function normalize_parameter_dict(parameter::AbstractDict)
    out = Dict{Any, Any}()
    isempty(parameter) && return out
    for (k, v) in parameter
        if k isa Complex{Symbolics.Num}
            rk = real(k)
            ik = imag(k)
            out[rk] = real(v)
            if !isempty(Symbolics.get_variables(ik))
                out[ik] = imag(v)
            end
        else
            out[k] = v
        end
    end
    return out
end

function normalize_parameter_dict(parameter)
    out = Dict{Any, Any}()
    for pair in parameter
        pair isa Pair || throw(
            ArgumentError(
                "parameter must be an AbstractDict or iterable of Pair entries, got $(typeof(parameter))",
            ),
        )
        k, v = pair
        if k isa Complex{Symbolics.Num}
            rk = real(k)
            ik = imag(k)
            out[rk] = real(v)
            if !isempty(Symbolics.get_variables(ik))
                out[ik] = imag(v)
            end
        else
            out[k] = v
        end
    end
    return out
end

"""
    evaluate_numeric_coeff(c, parameter = Dict{Any, Any}()) -> ComplexF64

Evaluate a scalar coefficient `c` (plain number, `Symbolics.Num`, `Complex{Symbolics.Num}`,
or `SecondQuantizedAlgebra.Coeff`) to `ComplexF64` after substituting `parameter`. Throws an
`ArgumentError` if any symbolic parameter remains unbound.
"""
evaluate_numeric_coeff(c::ComplexF64, ::Any) = c
evaluate_numeric_coeff(c::Float64, ::Any) = ComplexF64(c, 0.0)
evaluate_numeric_coeff(c::Symbolics.Num, parameter) = evaluate_numeric_coeff(SQA.Coeff(c), parameter)
function evaluate_numeric_coeff(c::Complex{Symbolics.Num}, parameter)
    return evaluate_numeric_coeff(SQA.Coeff(c), parameter)
end
evaluate_numeric_coeff(c::Real, ::Any) = ComplexF64(Float64(c), 0.0)
evaluate_numeric_coeff(c::Complex{<:Real}, ::Any) = ComplexF64(Float64(real(c)), Float64(imag(c)))

function evaluate_numeric_coeff(c::SQA.Coeff, parameter)
    param_dict = normalize_parameter_dict(parameter)
    c_sub = if isempty(param_dict)
        c
    else
        rules = ExactScalars.compile_rules(param_dict; conjugates = true)
        SQA.substitute(c, rules)
    end
    return ExactScalars.evaluate(ComplexF64, c_sub)
end

function evaluate_numeric_coeff(c, parameter)
    return evaluate_numeric_coeff(SQA.Coeff(c), parameter)
end

evaluate_numeric_coeff(c) = evaluate_numeric_coeff(c, Dict{Any, Any}())

function substitute_expression(expr::Union{SQA.QAdd, SQA.Op, SQA.Lindbladian}, parameter)
    param_dict = normalize_parameter_dict(parameter)
    return isempty(param_dict) ? expr : SQA.substitute(expr, param_dict)
end

substitute_expression(expr::Number, ::Any) = expr

function find_operator_index(operators::Union{Tuple, AbstractVector}, op::SQA.Op)::Int
    for i in eachindex(operators)
        operators[i] == op && return i
    end
    throw(ArgumentError("Operator `$op` is not present in the solution operator basis"))
end

function operator_list_from_expr(expr::SQA.QAdd)
    return SQA.get_operators(expr)
end

function operator_list_from_expr(op::SQA.Op)
    return SQA.Op[op]
end

function operator_list_from_expr(::Number)
    return SQA.Op[]
end

function same_fock_mode(a::SQA.Op, b::SQA.Op)::Bool
    return (SQA.is_destroy(a) || SQA.is_create(a)) &&
        (SQA.is_destroy(b) || SQA.is_create(b)) &&
        a.space_index == b.space_index &&
        SQA.operator_name(a) === SQA.operator_name(b) &&
        a.index == b.index
end

function same_phase_mode(a::SQA.Op, b::SQA.Op)::Bool
    return (SQA.is_position(a) || SQA.is_momentum(a)) &&
        (SQA.is_position(b) || SQA.is_momentum(b)) &&
        a.space_index == b.space_index &&
        a.index == b.index
end

"""
    extract_quadratic_fermion_hamiltonian(H, operators, parameter = Dict{Any, Any}()) -> Matrix{ComplexF64}

Extract the Hermitian single-particle matrix `h` from a quadratic symbolic fermionic
Hamiltonian `H` after substituting `parameter`.

In the annihilation basis `operators = [c_1, ..., c_N]`, the returned matrix satisfies
`H = sum(h[i, j] * c_i' * c_j) + const`. Pure scalar constant terms are ignored. Linear,
anomalous pairing (`c_i' * c_j'` or `c_i * c_j`), interacting (`degree > 2`), and
non-Hermitian terms throw an `ArgumentError`.
"""
function extract_quadratic_fermion_hamiltonian(
        H,
        operators::Union{Tuple, AbstractVector},
        parameter = Dict{Any, Any}(),
    )::Matrix{ComplexF64}
    return extract_quadratic_fermion_matrix(H, operators, parameter; check_hermitian = true)
end

function extract_quadratic_fermion_matrix(
        H,
        operators::Union{Tuple, AbstractVector},
        parameter = Dict{Any, Any}();
        check_hermitian::Bool = true,
    )::Matrix{ComplexF64}
    n = length(operators)
    h = zeros(ComplexF64, n, n)
    entries = quadratic_fermion_entries(
        ComplexF64, coeff -> evaluate_numeric_coeff(coeff, parameter), H, operators, parameter
    )
    for (i, j, c) in entries
        h[i, j] += c
    end

    if check_hermitian
        herm_err = norm(h - adjoint(h))
        scale = max(1.0, norm(h))
        herm_err <= 1.0e-10 * scale || throw(
            ArgumentError(
                "Extracted fermionic single-particle Hamiltonian is not Hermitian (||h - h'|| = $herm_err)",
            ),
        )
        return 0.5 .* (h .+ Matrix(adjoint(h)))
    end
    return h
end

# Matrix entries `(i, j, coefficient)` of a quadratic Hamiltonian, with each symbolic
# coefficient mapped to type `C` through `convert_coefficient`.
function quadratic_fermion_entries(
        ::Type{C},
        convert_coefficient::F,
        H,
        operators::Union{Tuple, AbstractVector},
        parameter,
    ) where {C, F}
    n = length(operators)
    n >= 1 || throw(ArgumentError("Fermionic operator basis must be non-empty"))
    destroy_idx = Dict{SQA.Op, Int}()
    create_idx = Dict{SQA.Op, Int}()
    for (i, op) in enumerate(operators)
        (op isa SQA.Op && is_fermion_destroy(op)) || throw(
            ArgumentError("Expected fermionic annihilation operator in basis, got `$op`"),
        )
        haskey(destroy_idx, op) && throw(
            ArgumentError("Duplicate fermionic operator `$op` in operator basis"),
        )
        destroy_idx[op] = i
        create_idx[adjoint(op)] = i
    end

    entries = Tuple{Int, Int, C}[]
    if H isa Number
        convert_coefficient(SQA.Coeff(H))
        return entries
    end
    H isa SQA.Op && throw(
        ArgumentError("ExactQuadratic requires a quadratic Hamiltonian; found linear term `$H`"),
    )
    H isa SQA.QAdd || throw(
        ArgumentError("Unsupported Hamiltonian type $(typeof(H)) for ExactQuadratic"),
    )

    H_sub = substitute_expression(H, parameter)
    for (term, coeff) in H_sub
        c = convert_coefficient(coeff)
        iszero(c) && continue
        ops = term.ops
        deg = length(ops)
        deg == 0 && continue
        if deg == 1
            throw(
                ArgumentError(
                    "ExactQuadratic requires a quadratic Hamiltonian; found linear term `$(ops[1])`",
                ),
            )
        elseif deg > 2
            throw(
                ArgumentError(
                    "ExactQuadratic requires a non-interacting quadratic Hamiltonian; found degree-$deg interacting term `$ops`",
                ),
            )
        end
        op1, op2 = ops[1], ops[2]
        if is_fermion_create(op1) && is_fermion_destroy(op2)
            i = get(create_idx, op1, 0)
            j = get(destroy_idx, op2, 0)
            (i == 0 || j == 0) && throw(
                ArgumentError("Operator product `$ops` contains operators outside the basis `$operators`"),
            )
            push!(entries, (i, j, c))
        elseif is_fermion_destroy(op1) && is_fermion_create(op2)
            j = get(destroy_idx, op1, 0)
            i = get(create_idx, op2, 0)
            (i == 0 || j == 0) && throw(
                ArgumentError("Operator product `$ops` contains operators outside the basis `$operators`"),
            )
            # Cross-site canonical sorting swaps c_i' * c_j into -c_j * c_i' for odd fermions.
            push!(entries, (i, j, -c))
        elseif (is_fermion_create(op1) && is_fermion_create(op2)) ||
                (is_fermion_destroy(op1) && is_fermion_destroy(op2))
            throw(
                ArgumentError(
                    "Anomalous fermionic pairing term `$ops` is not supported by ExactQuadratic",
                ),
            )
        else
            throw(
                ArgumentError(
                    "ExactQuadratic requires purely fermionic operators; found `$ops`",
                ),
            )
        end
    end

    return entries
end

function verify_hermitian_expression(H_sub::SQA.QAdd, parameter, scale::Float64)
    H_diff = H_sub - adjoint(H_sub)
    tol = 1.0e-10 * max(1.0, scale)
    for (_, coeff) in H_diff
        c = evaluate_numeric_coeff(coeff, parameter)
        abs(c) <= tol || throw(
            ArgumentError(
                "Harmonic oscillator Hamiltonian must be Hermitian (non-Hermitian residual = $c)",
            ),
        )
    end
    return nothing
end

function extract_harmonic_oscillator_core(H, op, parameter)
    H isa SQA.QAdd || throw(
        ArgumentError(
            "CaldeiraLeggettExact requires a quadratic single-mode harmonic oscillator Hamiltonian, got $(typeof(H))",
        ),
    )
    H_sub = substitute_expression(H, parameter)

    active_ops = SQA.Op[]
    scale = 0.0
    for (term, coeff) in H_sub
        c = evaluate_numeric_coeff(coeff, parameter)
        scale = max(scale, abs(c))
        iszero(c) && continue
        deg = length(term.ops)
        deg == 0 && continue
        if deg == 1
            throw(
                ArgumentError(
                    "CaldeiraLeggettExact requires a purely quadratic harmonic oscillator; found linear term `$(term.ops[1])`",
                ),
            )
        elseif deg > 2
            throw(
                ArgumentError(
                    "CaldeiraLeggettExact requires a harmonic oscillator; found anharmonic degree-$deg term `$(term.ops)`",
                ),
            )
        end
        for o in term.ops
            push!(active_ops, o)
        end
    end

    isempty(active_ops) && throw(
        ArgumentError("Harmonic oscillator Hamiltonian has no quadratic operator terms"),
    )

    verify_hermitian_expression(H_sub, parameter, scale)

    ref_op = active_ops[1]
    is_fock = SQA.is_destroy(ref_op) || SQA.is_create(ref_op)
    is_phase = SQA.is_position(ref_op) || SQA.is_momentum(ref_op)
    (is_fock || is_phase) || throw(
        ArgumentError(
            "CaldeiraLeggettExact requires bosonic Fock or PhaseSpace operators; found `$ref_op`",
        ),
    )

    coupling_ops = if op isa SQA.Op
        SQA.Op[op]
    elseif op isa SQA.QAdd
        SQA.get_operators(op)
    else
        throw(ArgumentError("Unsupported bath coupling operator type $(typeof(op))"))
    end

    if is_fock
        for o in active_ops
            same_fock_mode(ref_op, o) || throw(
                ArgumentError(
                    "CaldeiraLeggettExact supports a single bosonic mode; found incompatible operator `$o` alongside `$ref_op`",
                ),
            )
        end
        for o in coupling_ops
            same_fock_mode(ref_op, o) || throw(
                ArgumentError(
                    "Bath coupling operator `$op` does not act on the same bosonic mode as `$ref_op`",
                ),
            )
        end
        c_num = ComplexF64(0.0, 0.0)
        for (term, coeff) in H_sub
            c = evaluate_numeric_coeff(coeff, parameter)
            iszero(c) && continue
            length(term.ops) == 0 && continue
            op1, op2 = term.ops[1], term.ops[2]
            if (SQA.is_create(op1) && SQA.is_destroy(op2)) ||
                    (SQA.is_destroy(op1) && SQA.is_create(op2))
                c_num += c
            else
                throw(
                    ArgumentError(
                        "Anomalous bosonic pairing term `$(term.ops)` is not supported by CaldeiraLeggettExact",
                    ),
                )
            end
        end
        abs(imag(c_num)) <= 1.0e-10 * max(1.0, abs(real(c_num))) || throw(
            ArgumentError("Harmonic oscillator frequency must be real, got $c_num"),
        )
        omega0 = Float64(real(c_num))
        omega0 > 0.0 || throw(
            ArgumentError("Harmonic oscillator frequency must be strictly positive, got $omega0"),
        )
        return (; omega0, mass = 1.0, is_fock = true, ref_op)
    end

    for o in active_ops
        same_phase_mode(ref_op, o) || throw(
            ArgumentError(
                "CaldeiraLeggettExact supports a single phase-space mode; found incompatible operator `$o` alongside `$ref_op`",
            ),
        )
    end
    for o in coupling_ops
        same_phase_mode(ref_op, o) || throw(
            ArgumentError(
                "Bath coupling operator `$op` does not act on the same phase-space mode as `$ref_op`",
            ),
        )
    end

    c_xx = ComplexF64(0.0, 0.0)
    c_pp = ComplexF64(0.0, 0.0)
    c_xp = ComplexF64(0.0, 0.0)
    for (term, coeff) in H_sub
        c = evaluate_numeric_coeff(coeff, parameter)
        iszero(c) && continue
        length(term.ops) == 0 && continue
        op1, op2 = term.ops[1], term.ops[2]
        if SQA.is_position(op1) && SQA.is_position(op2)
            c_xx += c
        elseif SQA.is_momentum(op1) && SQA.is_momentum(op2)
            c_pp += c
        else
            c_xp += c
        end
    end

    tol_xx = 1.0e-10 * max(1.0, abs(real(c_xx)))
    tol_pp = 1.0e-10 * max(1.0, abs(real(c_pp)))
    tol_xp = 1.0e-10 * max(1.0, abs(real(c_xp)))
    (abs(imag(c_xx)) <= tol_xx && abs(imag(c_pp)) <= tol_pp && abs(imag(c_xp)) <= tol_xp) ||
        throw(ArgumentError("Phase-space harmonic oscillator Hamiltonian must be Hermitian"))

    cxx = Float64(real(c_xx))
    cpp = Float64(real(c_pp))
    cxp = Float64(real(c_xp))
    (cxx > 0.0 && cpp > 0.0) || throw(
        ArgumentError(
            "Phase-space harmonic oscillator must have positive x^2 and p^2 coefficients (got c_xx = $cxx, c_pp = $cpp)",
        ),
    )
    disc = cxx * cpp - 0.25 * cxp * cxp
    disc > 0.0 || throw(
        ArgumentError(
            "Phase-space harmonic oscillator quadratic form is not positive definite (discriminant = $disc)",
        ),
    )
    omega0 = 2.0 * sqrt(disc)
    mass = 1.0 / (2.0 * cpp)
    return (; omega0, mass, is_fock = false, ref_op)
end

function extract_fock_coupling_scale(
        ::Union{FullCoupling, WhiteNoiseMarkov},
        c_a::ComplexF64,
        c_adag::ComplexF64,
        omega0::Float64,
        op,
    )::Float64
    scale = max(abs(c_a), abs(c_adag))
    abs(c_adag - conj(c_a)) <= 1.0e-10 * scale || throw(
        ArgumentError(
            "CaldeiraLeggettExact requires a Hermitian linear quadrature coupling operator c*a + conj(c)*a'; got `$op`",
        ),
    )
    return abs(c_a) * sqrt(2.0 * omega0)
end

function extract_fock_coupling_scale(
        ::CausalRWA,
        c_a::ComplexF64,
        c_adag::ComplexF64,
        omega0::Float64,
        op,
    )::Float64
    scale = max(abs(c_a), abs(c_adag))
    is_hermitian = abs(c_adag - conj(c_a)) <= 1.0e-10 * scale
    is_pure = iszero(c_a) || iszero(c_adag)
    (is_hermitian || is_pure) || throw(
        ArgumentError(
            "CaldeiraLeggettExact with CausalRWA requires a linear coupling operator proportional to a, a', or c*a + conj(c)*a'; got `$op`",
        ),
    )
    return scale * sqrt(2.0 * omega0)
end

function extract_caldeira_leggett_parameters(
        H,
        op,
        frame::AbstractCouplingFrame,
        parameter = Dict{Any, Any}(),
    )
    core = extract_harmonic_oscillator_core(H, op, parameter)
    op_sub = substitute_expression(op, parameter)

    if core.is_fock
        c_a = ComplexF64(0.0, 0.0)
        c_adag = ComplexF64(0.0, 0.0)
        if op_sub isa SQA.Op
            if SQA.is_destroy(op_sub)
                c_a = ComplexF64(1.0, 0.0)
            elseif SQA.is_create(op_sub)
                c_adag = ComplexF64(1.0, 0.0)
            else
                throw(ArgumentError("Unsupported Fock bath coupling operator `$op`"))
            end
        elseif op_sub isa SQA.QAdd
            for (term, coeff) in op_sub
                c = evaluate_numeric_coeff(coeff, parameter)
                iszero(c) && continue
                length(term.ops) == 1 || throw(
                    ArgumentError(
                        "CaldeiraLeggettExact requires a linear bath coupling operator; found degree-$(length(term.ops)) term `$(term.ops)`",
                    ),
                )
                o = term.ops[1]
                same_fock_mode(core.ref_op, o) || throw(
                    ArgumentError(
                        "Bath coupling operator `$op` does not act on the same bosonic mode as `$(core.ref_op)`",
                    ),
                )
                if SQA.is_destroy(o)
                    c_a += c
                elseif SQA.is_create(o)
                    c_adag += c
                else
                    throw(ArgumentError("Unsupported Fock bath coupling operator `$o`"))
                end
            end
        else
            throw(ArgumentError("Unsupported bath coupling operator type $(typeof(op))"))
        end
        max(abs(c_a), abs(c_adag)) > 0.0 || throw(
            ArgumentError("Bath coupling operator must be nonzero"),
        )
        coupling_scale = extract_fock_coupling_scale(frame, c_a, c_adag, core.omega0, op)
        return (; omega0 = core.omega0, mass = core.mass, coupling_scale)
    end

    c_x = ComplexF64(0.0, 0.0)
    if op_sub isa SQA.Op
        SQA.is_position(op_sub) || throw(
            ArgumentError(
                "CaldeiraLeggettExact in PhaseSpace requires a position coupling operator proportional to x; got `$op`",
            ),
        )
        c_x = ComplexF64(1.0, 0.0)
    elseif op_sub isa SQA.QAdd
        for (term, coeff) in op_sub
            c = evaluate_numeric_coeff(coeff, parameter)
            iszero(c) && continue
            length(term.ops) == 1 || throw(
                ArgumentError(
                    "CaldeiraLeggettExact requires a linear bath coupling operator; found degree-$(length(term.ops)) term `$(term.ops)`",
                ),
            )
            o = term.ops[1]
            same_phase_mode(core.ref_op, o) || throw(
                ArgumentError(
                    "Bath coupling operator `$op` does not act on the same phase-space mode as `$(core.ref_op)`",
                ),
            )
            SQA.is_position(o) || throw(
                ArgumentError(
                    "CaldeiraLeggettExact in PhaseSpace requires a position coupling operator proportional to x; found `$o`",
                ),
            )
            c_x += c
        end
    else
        throw(ArgumentError("Unsupported bath coupling operator type $(typeof(op))"))
    end
    abs(imag(c_x)) <= 1.0e-10 * max(1.0, abs(real(c_x))) || throw(
        ArgumentError("Phase-space bath coupling operator must be Hermitian; got coefficient $c_x"),
    )
    coupling_scale = abs(Float64(real(c_x)))
    coupling_scale > 0.0 || throw(
        ArgumentError("Bath coupling operator must be nonzero"),
    )
    return (; omega0 = core.omega0, mass = core.mass, coupling_scale)
end

"""
    extract_harmonic_frequency(H, op, parameter = Dict{Any, Any}()) -> Float64

Extract the bare harmonic frequency `ω0 > 0` from a single-mode harmonic oscillator
Hamiltonian `H`.

Supports Fock form (`ω0 * a' * a + const`) and canonical phase-space form
(`(1/2) * ω0 * (x^2 + p^2)` or `(1/2) * p^2 + (1/2) * ω0^2 * x^2`). Throws an
`ArgumentError` on anharmonic terms (such as `x^4` or `a'^2 * a^2`), multi-mode
Hamiltonians, squeezing terms, non-Hermitian Hamiltonians, or non-positive frequencies.
"""
function extract_harmonic_frequency(H, op, parameter = Dict{Any, Any}())::Float64
    return extract_harmonic_oscillator_core(H, op, parameter).omega0
end

"""
    extract_nambu_lindbladian(L::SecondQuantizedAlgebra.Lindbladian, parameter = Dict{Any, Any}())

Extract the bosonic mode basis and quadratic Nambu-Keldysh matrices from a symbolic
`SecondQuantizedAlgebra.Lindbladian` after substituting `parameter`.

Returns a named tuple `(; operators, drift, diffusion, hamiltonian, pairing, damping)` in the
Nambu vector convention `v = [a_1, ..., a_N, a_1', ..., a_N']^T`:
- `hamiltonian`: `N x N` Hermitian normal matrix `h` from `a_i' * a_j`.
- `pairing`: `N x N` complex symmetric pairing matrix `g` from `(1/2) * (g_ij * a_i' * a_j' + h.c.)`.
- `damping`: `N`-element net damping vector `κ_loss - γ_gain`.
- `drift`: `2N x 2N` matrix `M` such that `G^R(ω) = inv(ω * I - M) * σ_z` and `d⟨v⟩/dt = (-im * M) * ⟨v⟩`, where `σ_z = Diagonal([ones(N); -ones(N)])`.
- `diffusion`: `2N x 2N` matrix `D` such that `(-im * M) * C + C * adjoint(-im * M) + D == 0`
  determines the steady-state Nambu covariance `C = ⟨v * v'⟩`, with mode occupations on the
  lower-right diagonal `⟨a_i' * a_i⟩ = real(C[N + i, N + i])`.

Throws an `ArgumentError` on nonlinear Hamiltonian terms (such as Kerr `a'^2 * a^2`), linear
drives, non-bosonic operators, or nonlinear/off-diagonal dissipator channels.
"""
function extract_nambu_lindbladian(L::SQA.Lindbladian, parameter = Dict{Any, Any}())
    L_sub = substitute_expression(L, parameter)
    H_sub = SQA.hamiltonian(L_sub)
    chans = SQA.channels(L_sub)

    H_sub isa SQA.QAdd || throw(
        ArgumentError("NambuKeldysh requires a polynomial QAdd Hamiltonian, got $(typeof(H_sub))"),
    )

    destroy_ops = SQA.Op{SQA.BuiltinAlgebras}[]
    for op in SQA.get_operators(H_sub)
        (SQA.is_destroy(op) || SQA.is_create(op)) || throw(
            ArgumentError("NambuKeldysh supports only bosonic Fock operators; found `$op`"),
        )
        a = SQA.is_destroy(op) ? op : adjoint(op)
        a in destroy_ops || push!(destroy_ops, a)
    end
    for (ch, _) in chans
        J = SQA.jump(ch)
        K = SQA.partner(ch)
        (J isa SQA.QAdd && K isa SQA.QAdd) || throw(
            ArgumentError("NambuKeldysh requires polynomial QAdd jump operators"),
        )
        for op in SQA.get_operators(J)
            (SQA.is_destroy(op) || SQA.is_create(op)) || throw(
                ArgumentError("NambuKeldysh supports only bosonic Fock jump operators; found `$op`"),
            )
            a = SQA.is_destroy(op) ? op : adjoint(op)
            a in destroy_ops || push!(destroy_ops, a)
        end
        for op in SQA.get_operators(K)
            (SQA.is_destroy(op) || SQA.is_create(op)) || throw(
                ArgumentError("NambuKeldysh supports only bosonic Fock jump operators; found `$op`"),
            )
            a = SQA.is_destroy(op) ? op : adjoint(op)
            a in destroy_ops || push!(destroy_ops, a)
        end
    end

    isempty(destroy_ops) && throw(
        ArgumentError("NambuKeldysh Lindbladian contains no bosonic modes"),
    )

    operators = destroy_ops
    n = length(operators)
    destroy_idx = Dict{SQA.Op, Int}()
    create_idx = Dict{SQA.Op, Int}()
    for (i, a) in enumerate(operators)
        destroy_idx[a] = i
        create_idx[adjoint(a)] = i
    end

    h = zeros(ComplexF64, n, n)
    g = zeros(ComplexF64, n, n)
    gbar = zeros(ComplexF64, n, n)

    for (term, coeff) in H_sub
        c = evaluate_numeric_coeff(coeff, parameter)
        iszero(c) && continue
        ops = term.ops
        deg = length(ops)
        deg == 0 && continue
        if deg == 1
            throw(
                ArgumentError(
                    "Linear drive term `$(ops[1])` is not supported by NambuKeldysh; displace the mode first",
                ),
            )
        elseif deg > 2
            throw(
                ArgumentError(
                    "NambuKeldysh requires a quadratic bosonic Hamiltonian; found nonlinear degree-$deg term `$ops`",
                ),
            )
        end
        op1, op2 = ops[1], ops[2]
        if SQA.is_create(op1) && SQA.is_destroy(op2)
            h[create_idx[op1], destroy_idx[op2]] += c
        elseif SQA.is_destroy(op1) && SQA.is_create(op2)
            h[create_idx[op2], destroy_idx[op1]] += c
        elseif SQA.is_create(op1) && SQA.is_create(op2)
            i = create_idx[op1]
            j = create_idx[op2]
            g[i, j] += c
            g[j, i] += c
        elseif SQA.is_destroy(op1) && SQA.is_destroy(op2)
            i = destroy_idx[op1]
            j = destroy_idx[op2]
            gbar[i, j] += c
            gbar[j, i] += c
        else
            throw(ArgumentError("Unsupported operator product `$ops` in NambuKeldysh Hamiltonian"))
        end
    end

    herm_err = norm(h - adjoint(h))
    herm_err <= 1.0e-10 * max(1.0, norm(h)) || throw(
        ArgumentError("NambuKeldysh Hamiltonian normal block is not Hermitian (||h - h'|| = $herm_err)"),
    )
    pair_err = norm(gbar - conj.(g))
    pair_err <= 1.0e-10 * max(1.0, norm(g)) || throw(
        ArgumentError(
            "NambuKeldysh Hamiltonian pairing block is not Hermitian (||gbar - conj(g)|| = $pair_err)",
        ),
    )
    h = 0.5 .* (h .+ Matrix(adjoint(h)))
    g = 0.5 .* (g .+ conj.(gbar))
    g = 0.5 .* (g .+ transpose(g))

    kappa = zeros(Float64, n)
    gamma_gain = zeros(Float64, n)

    for (ch, rate_coeff) in chans
        rate = evaluate_numeric_coeff(rate_coeff, parameter)
        iszero(rate) && continue
        isempty(SQA.scope(ch)) || throw(
            ArgumentError("Indexed summation scopes in dissipator channels are not supported by NambuKeldysh"),
        )
        J = SQA.jump(ch)
        K = SQA.partner(ch)
        (J isa SQA.QAdd && K isa SQA.QAdd) || throw(
            ArgumentError("NambuKeldysh requires polynomial QAdd jump operators"),
        )
        isequal(J, K) || throw(
            ArgumentError("Off-diagonal cross-channel dissipators are not supported by NambuKeldysh"),
        )

        nonzero_count = 0
        jump_op = operators[1]
        jump_amp = ComplexF64(0.0, 0.0)
        for (term, coeff) in J
            amp = evaluate_numeric_coeff(coeff, parameter)
            iszero(amp) && continue
            length(term.ops) == 1 || throw(
                ArgumentError(
                    "NambuKeldysh requires single-mode linear jump operators; found degree-$(length(term.ops)) jump term `$(term.ops)`",
                ),
            )
            nonzero_count += 1
            nonzero_count == 1 || throw(
                ArgumentError("Collective multi-operator jump `$J` is not supported by NambuKeldysh"),
            )
            jump_op = term.ops[1]
            jump_amp = amp
        end
        nonzero_count == 1 || continue

        eff_rate = rate * abs2(jump_amp)
        abs(imag(eff_rate)) <= 1.0e-10 * max(1.0, abs(real(eff_rate))) || throw(
            ArgumentError("Dissipator rate must be real, got $eff_rate"),
        )
        r = Float64(real(eff_rate))
        r >= 0.0 || throw(
            ArgumentError("Dissipator rate must be non-negative, got $r"),
        )
        if SQA.is_destroy(jump_op)
            kappa[destroy_idx[jump_op]] += r
        elseif SQA.is_create(jump_op)
            gamma_gain[create_idx[jump_op]] += r
        else
            throw(ArgumentError("Unsupported jump operator `$jump_op` in NambuKeldysh"))
        end
    end

    damping = kappa .- gamma_gain
    drift = zeros(ComplexF64, 2 * n, 2 * n)
    diffusion = zeros(ComplexF64, 2 * n, 2 * n)
    @inbounds for i in 1:n, j in 1:n
        drift[i, j] = h[i, j]
        drift[i, n + j] = g[i, j]
        drift[n + i, j] = -conj(g[i, j])
        drift[n + i, n + j] = -conj(h[i, j])
    end
    @inbounds for i in 1:n
        half_decay = ComplexF64(0.0, -0.5 * damping[i])
        drift[i, i] += half_decay
        drift[n + i, n + i] += half_decay
        diffusion[i, i] = ComplexF64(kappa[i], 0.0)
        diffusion[n + i, n + i] = ComplexF64(gamma_gain[i], 0.0)
    end

    return (;
        operators,
        drift,
        diffusion,
        hamiltonian = h,
        pairing = g,
        damping,
    )
end
