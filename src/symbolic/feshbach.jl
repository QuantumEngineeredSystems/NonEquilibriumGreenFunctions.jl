"""
    AbstractEliminationOrder

Abstract supertype for block-elimination strategies used by [`FeshbachResolvent`](@ref).

Concrete orders are [`ExactSchur`](@ref), [`ReplicaFirst`](@ref), and [`SidebandFirst`](@ref).
All three evaluate the exact same Feshbach-Schur effective operator ``M(\\varepsilon)`` and
derivative ``M'(\\varepsilon)`` up to floating-point rounding.
"""
abstract type AbstractEliminationOrder end

"""
    ExactSchur() <: AbstractEliminationOrder

Direct single-stage LU Schur complement over the entire eliminated complement ``Q`` of the
kept subspace ``P``.

See also [`ReplicaFirst`](@ref), [`SidebandFirst`](@ref), [`FeshbachResolvent`](@ref).
"""
struct ExactSchur <: AbstractEliminationOrder end

"""
    ReplicaFirst() <: AbstractEliminationOrder

Two-stage Feshbach-Schur elimination partitioning the eliminated subspace ``Q = R \\cup S``
into ambient/replica indices ``R`` and mediator indices ``S``. Eliminates ``R`` first into
the mediator self-energy ``\\Sigma_S(\\varepsilon) = F_{SR} (\\varepsilon I - F_{RR})^{-1} F_{RS}``
(using a diagonal fast path when ``F_{RR}`` is diagonal), then eliminates ``S``.

See also [`ExactSchur`](@ref), [`SidebandFirst`](@ref), [`FeshbachResolvent`](@ref).
"""
struct ReplicaFirst <: AbstractEliminationOrder end

"""
    SidebandFirst() <: AbstractEliminationOrder

Two-stage Feshbach-Schur elimination partitioning the eliminated subspace ``Q = R \\cup S``
into mediator/sideband indices ``S`` and remaining eliminated indices ``R``. Eliminates ``S``
first into the dressed ambient operator
``H_A(\\varepsilon) = F_{AA} + F_{AS} (\\varepsilon I - F_{SS})^{-1} F_{SA}`` on
``A = P \\cup R`` (using a diagonal fast path when ``F_{SS}`` is diagonal), then eliminates
``R``.

See also [`ExactSchur`](@ref), [`ReplicaFirst`](@ref), [`FeshbachResolvent`](@ref).
"""
struct SidebandFirst <: AbstractEliminationOrder end

"""
    AbstractPoleMethod

Abstract supertype for nonlinear eigenvalue solvers dispatched by [`poles`](@ref).

See also [`BranchNewton`](@ref).
"""
abstract type AbstractPoleMethod end

"""
    BranchNewton(; tol = 1.0e-12, maxiter = 60, max_step = 5.0) <: AbstractPoleMethod

Newton iteration on individual biorthogonal eigenvalue branches of ``M(\\varepsilon)`` to
solve the nonlinear eigenvalue equation ``\\varepsilon \\in \\sigma(M(\\varepsilon))``.

# Fields
- `tol::Float64`: step convergence tolerance.
- `maxiter::Int`: maximum Newton iterations per seed.
- `max_step::Float64`: maximum allowed complex step magnitude per iteration.

See also [`poles`](@ref), [`certified_poles`](@ref).
"""
struct BranchNewton <: AbstractPoleMethod
    tol::Float64
    maxiter::Int
    max_step::Float64

    function BranchNewton(tol::Float64, maxiter::Int, max_step::Float64)
        (isfinite(tol) && tol > 0.0) || throw(
            ArgumentError("BranchNewton tolerance must be finite and positive, got $tol"),
        )
        maxiter >= 1 || throw(
            ArgumentError("BranchNewton maxiter must be at least 1, got $maxiter"),
        )
        (isfinite(max_step) && max_step > 0.0) || throw(
            ArgumentError("BranchNewton max_step must be finite and positive, got $max_step"),
        )
        return new(tol, maxiter, max_step)
    end
end

function BranchNewton(; tol::Real = 1.0e-12, maxiter::Int = 60, max_step::Real = 5.0)
    return BranchNewton(Float64(tol), maxiter, Float64(max_step))
end

"""
    FeshbachResolvent{E <: AbstractEliminationOrder}

Feshbach-Schur projection of a linear generator matrix ``F`` (Hermitian or non-Hermitian)
onto a kept index subspace ``P``.

Defines the energy-dependent effective operator

```math
M(\\varepsilon) = F_{PP} + F_{PQ} (\\varepsilon I - F_{QQ})^{-1} F_{QP}
```

and projected resolvent ``G_P(\\varepsilon) = (\\varepsilon I - M(\\varepsilon))^{-1}``.

Callable as `res(ε)` to evaluate ``M(\\varepsilon)``. Use [`value_and_derivative`](@ref)
for ``(M(\\varepsilon), M'(\\varepsilon))``, [`self_energy`](@ref) for
``\\Sigma_P(\\varepsilon) = M(\\varepsilon) - F_{PP}``, [`retarded`](@ref) for
``G_P(\\varepsilon)``, [`poles`](@ref) and [`certified_poles`](@ref) for nonlinear
resolvent poles, [`residue`](@ref) for biorthogonal spectral residues, and
[`scattering_matrix`](@ref) for the Fisher-Lee scattering matrix.

# Fields
- `generator::Matrix{ComplexF64}`: full ``n \\times n`` matrix ``F``.
- `kept::Vector{Int}`: kept indices ``P``.
- `eliminated::Vector{Int}`: complement indices ``Q``.
- `mediator::Vector{Int}`: mediator/sideband indices ``S \\subseteq Q`` (empty for `ExactSchur`).
- `replicas::Vector{Int}`: remaining eliminated indices ``R = Q \\setminus S`` (empty for `ExactSchur`).
- `elimination::E`: elimination order policy.

See also [`feshbach_resolvent`](@ref), [`ExactSchur`](@ref), [`ReplicaFirst`](@ref),
[`SidebandFirst`](@ref).
"""
struct FeshbachResolvent{E <: AbstractEliminationOrder}
    generator::Matrix{ComplexF64}
    kept::Vector{Int}
    eliminated::Vector{Int}
    mediator::Vector{Int}
    replicas::Vector{Int}
    elimination::E
end

"""
    CertifiedPoles

Result of [`certified_poles`](@ref) using the Delves-Lyness argument principle on a circular
contour.

# Fields
- `poles::Vector{ComplexF64}`: poles found inside the contour, sorted by real part.
- `count::Int`: rounded winding count (zeros minus poles of ``\\det(\\varepsilon I - M(\\varepsilon))``).
- `integer_error::Float64`: deviation ``|s_0^{(2n)} - \\mathrm{count}|`` from the nearest integer.
- `doubling_error::Float64`: quadrature refinement difference ``|s_0^{(2n)} - s_0^{(n)}|``.
- `certified::Bool`: `true` only when the winding count is non-negative, integer and doubling
  errors are below `1e-6`, contour moments are consistent (no interior poles of ``M``), and
  every pole converged inside the contour.

See also [`certified_poles`](@ref), [`poles`](@ref).
"""
struct CertifiedPoles
    poles::Vector{ComplexF64}
    count::Int
    integer_error::Float64
    doubling_error::Float64
    certified::Bool
end

function Base.show(io::IO, P::FeshbachResolvent)
    n = size(P.generator, 1)
    k = length(P.kept)
    q = length(P.eliminated)
    print(io, "FeshbachResolvent(", P.elimination, ", dim=", n, ", kept=", k, ", eliminated=", q)
    if !isempty(P.mediator)
        print(io, ", mediator=", length(P.mediator), ", replicas=", length(P.replicas))
    end
    print(io, ")")
    return nothing
end

function Base.show(io::IO, cert::CertifiedPoles)
    print(
        io,
        "CertifiedPoles(count=",
        cert.count,
        ", certified=",
        cert.certified,
        ", integer_error=",
        cert.integer_error,
        ", doubling_error=",
        cert.doubling_error,
        ")",
    )
    return nothing
end

function partition_eliminated_indices(
        ::Int,
        ::BitVector,
        ::Vector{Int},
        ::AbstractVector{<:Integer},
        ::ExactSchur,
    )::Tuple{Vector{Int}, Vector{Int}}
    return (Int[], Int[])
end

function partition_eliminated_indices(
        n::Int,
        in_kept::BitVector,
        eliminated::Vector{Int},
        mediator::AbstractVector{<:Integer},
        ::Union{ReplicaFirst, SidebandFirst},
    )::Tuple{Vector{Int}, Vector{Int}}
    isempty(mediator) && throw(
        ArgumentError("Two-stage elimination requires a non-empty `mediator` index set"),
    )
    med_vec = Int[Int(i) for i in mediator]
    in_med = falses(n)
    for idx in med_vec
        (1 <= idx <= n) || throw(
            ArgumentError("Mediator index $idx is out of bounds for matrix size $n"),
        )
        in_med[idx] && throw(
            ArgumentError("Duplicate mediator index $idx"),
        )
        in_kept[idx] && throw(
            ArgumentError("Mediator index $idx must be disjoint from kept indices"),
        )
        in_med[idx] = true
    end
    replicas = Int[i for i in eliminated if !in_med[i]]
    return (med_vec, replicas)
end

"""
    feshbach_resolvent(F::AbstractMatrix, kept::AbstractVector{<:Integer}; elimination = ExactSchur(), mediator = Int[]) -> FeshbachResolvent
    feshbach_resolvent(H, ops::AbstractVector{<:SQA.Op}; keep, parameter = Dict{Any, Any}(), elimination = ExactSchur(), mediator = SQA.Op[]) -> FeshbachResolvent
    feshbach_resolvent(L::SQA.Lindbladian; keep, parameter = Dict{Any, Any}(), elimination = ExactSchur(), mediator = SQA.Op[]) -> FeshbachResolvent

Construct a [`FeshbachResolvent`](@ref) projecting a generator onto the kept subspace.

The matrix form projects a square matrix `F` onto `kept`. For [`ReplicaFirst`](@ref) and
[`SidebandFirst`](@ref), `mediator` specifies the mediator/sideband subset ``S \\subseteq Q``
disjoint from `kept`.

The symbolic Hamiltonian form extracts the single-particle matrix from a quadratic
(Hermitian or non-Hermitian) fermionic or bosonic Hamiltonian `H` in the
annihilation-operator basis `ops` after substituting `parameter`, then projects onto `keep`.

The `Lindbladian` form applies to quadratic bosonic `Lindbladian`s: it extracts the
``2N \\times 2N`` Nambu drift matrix via [`extract_nambu_lindbladian`](@ref) in the basis
``[a_1, \\dots, a_N, a_1^\\dagger, \\dots, a_N^\\dagger]`` and projects onto the Nambu
indices corresponding to `keep`.

See also [`FeshbachResolvent`](@ref), [`value_and_derivative`](@ref), [`poles`](@ref).
"""
function feshbach_resolvent(
        F::AbstractMatrix,
        kept::AbstractVector{<:Integer};
        elimination::AbstractEliminationOrder = ExactSchur(),
        mediator::AbstractVector{<:Integer} = Int[],
    )
    n, m = size(F)
    (n == m && n >= 1) || throw(
        ArgumentError("Generator matrix must be square and non-empty, got size ($n, $m)"),
    )
    isempty(kept) && throw(
        ArgumentError("Kept index set must be non-empty"),
    )
    kept_vec = Int[Int(i) for i in kept]
    in_kept = falses(n)
    for idx in kept_vec
        (1 <= idx <= n) || throw(
            ArgumentError("Kept index $idx is out of bounds for matrix size $n"),
        )
        in_kept[idx] && throw(
            ArgumentError("Duplicate kept index $idx"),
        )
        in_kept[idx] = true
    end
    eliminated = Int[i for i in 1:n if !in_kept[i]]
    med_vec, rep_vec = partition_eliminated_indices(n, in_kept, eliminated, mediator, elimination)
    gen = Matrix{ComplexF64}(F)
    return FeshbachResolvent(gen, kept_vec, eliminated, med_vec, rep_vec, elimination)
end

function extract_quadratic_boson_hamiltonian(
        H,
        operators::AbstractVector{<:SQA.Op},
        parameter = Dict{Any, Any}(),
    )::Matrix{ComplexF64}
    n = length(operators)
    n >= 1 || throw(ArgumentError("Bosonic operator basis must be non-empty"))
    destroy_idx = Dict{SQA.Op, Int}()
    create_idx = Dict{SQA.Op, Int}()
    for (i, op) in enumerate(operators)
        SQA.is_destroy(op) || throw(
            ArgumentError("Expected bosonic annihilation operator in basis, got `$op`"),
        )
        haskey(destroy_idx, op) && throw(
            ArgumentError("Duplicate bosonic operator `$op` in operator basis"),
        )
        destroy_idx[op] = i
        create_idx[adjoint(op)] = i
    end

    if H isa Number
        evaluate_numeric_coeff(H, parameter)
        return zeros(ComplexF64, n, n)
    end
    H isa SQA.Op && throw(
        ArgumentError(
            "Quadratic bosonic Hamiltonian extraction requires degree-2 terms; found linear term `$H`",
        ),
    )
    H isa SQA.QAdd || throw(
        ArgumentError("Unsupported Hamiltonian type $(typeof(H)) for bosonic Feshbach projection"),
    )

    H_sub = substitute_expression(H, parameter)
    h = zeros(ComplexF64, n, n)
    for (term, coeff) in H_sub
        c = evaluate_numeric_coeff(coeff, parameter)
        iszero(c) && continue
        ops = term.ops
        deg = length(ops)
        deg == 0 && continue
        if deg == 1
            throw(
                ArgumentError(
                    "Quadratic bosonic Hamiltonian extraction does not support linear term `$(ops[1])`",
                ),
            )
        elseif deg > 2
            throw(
                ArgumentError(
                    "Quadratic bosonic Hamiltonian extraction requires non-interacting terms; found degree-$deg term `$ops`",
                ),
            )
        end
        op1, op2 = ops[1], ops[2]
        if SQA.is_create(op1) && SQA.is_destroy(op2)
            i = get(create_idx, op1, 0)
            j = get(destroy_idx, op2, 0)
            (i == 0 || j == 0) && throw(
                ArgumentError(
                    "Operator product `$ops` contains operators outside the basis `$operators`",
                ),
            )
            h[i, j] += c
        elseif SQA.is_destroy(op1) && SQA.is_create(op2)
            j = get(destroy_idx, op1, 0)
            i = get(create_idx, op2, 0)
            (i == 0 || j == 0) && throw(
                ArgumentError(
                    "Operator product `$ops` contains operators outside the basis `$operators`",
                ),
            )
            h[i, j] += c
        elseif (SQA.is_create(op1) && SQA.is_create(op2)) ||
                (SQA.is_destroy(op1) && SQA.is_destroy(op2))
            throw(
                ArgumentError(
                    "Anomalous bosonic pairing term `$ops` requires Nambu projection via a Lindbladian",
                ),
            )
        else
            throw(
                ArgumentError(
                    "Quadratic bosonic extraction requires bosonic Fock operators; found `$ops`",
                ),
            )
        end
    end
    return h
end

function nambu_operator_index(operators::AbstractVector{<:SQA.Op}, op::SQA.Op)::Int
    if SQA.is_destroy(op)
        return find_operator_index(operators, op)
    elseif SQA.is_create(op)
        return length(operators) + find_operator_index(operators, adjoint(op))
    end
    throw(
        ArgumentError(
            "Operator `$op` is not a bosonic annihilation or creation operator in the Nambu basis",
        ),
    )
end

function feshbach_resolvent(
        H,
        ops::AbstractVector{<:SQA.Op};
        keep::AbstractVector{<:SQA.Op},
        parameter = Dict{Any, Any}(),
        elimination::AbstractEliminationOrder = ExactSchur(),
        mediator::AbstractVector{<:SQA.Op} = SQA.Op[],
    )
    isempty(ops) && throw(ArgumentError("Operator basis `ops` must be non-empty"))
    F = if all(is_fermion_destroy, ops)
        extract_quadratic_fermion_matrix(H, ops, parameter; check_hermitian = false)
    elseif all(SQA.is_destroy, ops)
        extract_quadratic_boson_hamiltonian(H, ops, parameter)
    else
        throw(
            ArgumentError(
                "Operator basis `ops` must consist exclusively of fermionic or bosonic annihilation operators",
            ),
        )
    end
    kept_idx = Int[find_operator_index(ops, op) for op in keep]
    med_idx = Int[find_operator_index(ops, op) for op in mediator]
    return feshbach_resolvent(F, kept_idx; elimination, mediator = med_idx)
end

function feshbach_resolvent(
        L::SQA.Lindbladian;
        keep::AbstractVector{<:SQA.Op},
        parameter = Dict{Any, Any}(),
        elimination::AbstractEliminationOrder = ExactSchur(),
        mediator::AbstractVector{<:SQA.Op} = SQA.Op[],
    )
    extracted = extract_nambu_lindbladian(L, parameter)
    ops = extracted.operators
    kept_idx = Int[nambu_operator_index(ops, op) for op in keep]
    med_idx = Int[nambu_operator_index(ops, op) for op in mediator]
    return feshbach_resolvent(extracted.drift, kept_idx; elimination, mediator = med_idx)
end

function is_diagonal_block(F::Matrix{ComplexF64}, idx::Vector{Int})::Bool
    m = length(idx)
    @inbounds for j in 1:m
        col = idx[j]
        for i in 1:m
            i == j && continue
            iszero(F[idx[i], col]) || return false
        end
    end
    return true
end

function shifted_block(
        ε::ComplexF64,
        F::Matrix{ComplexF64},
        idx::Vector{Int},
    )::Matrix{ComplexF64}
    m = length(idx)
    D = Matrix{ComplexF64}(undef, m, m)
    @inbounds for j in 1:m
        col = idx[j]
        for i in 1:m
            D[i, j] = -F[idx[i], col]
        end
        D[j, j] += ε
    end
    return D
end

function invert_shifted_diagonal(
        ε::ComplexF64,
        F::Matrix{ComplexF64},
        idx::Vector{Int},
    )::Vector{ComplexF64}
    m = length(idx)
    inv_diag = Vector{ComplexF64}(undef, m)
    tol = 1.0e-15 * max(1.0, abs(ε))
    @inbounds for i in 1:m
        r = idx[i]
        d = ε - F[r, r]
        if !isfinite(d) || abs(d) <= tol
            throw(SingularException(r))
        end
        inv_diag[i] = inv(d)
    end
    return inv_diag
end

function right_solve(fac, B::Matrix{ComplexF64})::Matrix{ComplexF64}
    return permutedims(transpose(fac) \ permutedims(B))
end

function feshbach_eval_with_derivative(
        P::FeshbachResolvent,
        ε::ComplexF64,
        ::ExactSchur,
    )::NamedTuple{(:value, :derivative), Tuple{Matrix{ComplexF64}, Matrix{ComplexF64}}}
    F = P.generator
    kept = P.kept
    elim = P.eliminated
    k = length(kept)
    F_PP = F[kept, kept]
    if isempty(elim)
        return (value = F_PP, derivative = zeros(ComplexF64, k, k))
    end
    F_PQ = F[kept, elim]
    F_QP = F[elim, kept]
    fac = lu(shifted_block(ε, F, elim))
    X = fac \ F_QP
    M = F_PP + F_PQ * X
    dM = -(F_PQ * (fac \ X))
    return (value = M, derivative = dM)
end

function feshbach_eval_value(
        P::FeshbachResolvent,
        ε::ComplexF64,
        ::ExactSchur,
    )::Matrix{ComplexF64}
    F = P.generator
    kept = P.kept
    elim = P.eliminated
    F_PP = F[kept, kept]
    isempty(elim) && return F_PP
    F_PQ = F[kept, elim]
    F_QP = F[elim, kept]
    fac = lu(shifted_block(ε, F, elim))
    return F_PP + F_PQ * (fac \ F_QP)
end

function feshbach_eval_with_derivative(
        P::FeshbachResolvent,
        ε::ComplexF64,
        ::ReplicaFirst,
    )::NamedTuple{(:value, :derivative), Tuple{Matrix{ComplexF64}, Matrix{ComplexF64}}}
    F = P.generator
    kept = P.kept
    S = P.mediator
    R = P.replicas
    F_PP = F[kept, kept]
    F_PS = F[kept, S]
    F_SP = F[S, kept]

    if isempty(R)
        fac_S = lu(shifted_block(ε, F, S))
        X_S = fac_S \ F_SP
        M = F_PP + F_PS * X_S
        dM = -(F_PS * (fac_S \ X_S))
        return (value = M, derivative = dM)
    end

    F_PR = F[kept, R]
    F_RP = F[R, kept]
    F_SR = F[S, R]
    F_RS = F[R, S]

    if is_diagonal_block(F, R)
        inv_DR = invert_shifted_diagonal(ε, F, R)
        DR_inv_FRS = inv_DR .* F_RS
        DR_inv_FRP = inv_DR .* F_RP
        Sigma_S = F_SR * DR_inv_FRS
        fac_K = lu(shifted_block(ε, F, S) .- Sigma_S)

        X_S = fac_K \ (F_SP + F_SR * DR_inv_FRP)
        X_R = DR_inv_FRP + DR_inv_FRS * X_S

        F_PR_DR_inv = F_PR .* transpose(inv_DR)
        Y_S = right_solve(fac_K, F_PS + F_PR_DR_inv * F_RS)
        Y_R = F_PR_DR_inv + (Y_S * F_SR) .* transpose(inv_DR)

        M = F_PP + F_PS * X_S + F_PR * X_R
        dM = -(Y_S * X_S + Y_R * X_R)
        return (value = M, derivative = dM)
    end

    fac_R = lu(shifted_block(ε, F, R))
    DR_inv_FRS = fac_R \ F_RS
    DR_inv_FRP = fac_R \ F_RP
    Sigma_S = F_SR * DR_inv_FRS
    fac_K = lu(shifted_block(ε, F, S) .- Sigma_S)

    X_S = fac_K \ (F_SP + F_SR * DR_inv_FRP)
    X_R = DR_inv_FRP + DR_inv_FRS * X_S

    F_PR_DR_inv = right_solve(fac_R, F_PR)
    Y_S = right_solve(fac_K, F_PS + F_PR_DR_inv * F_RS)
    Y_R = F_PR_DR_inv + right_solve(fac_R, Y_S * F_SR)

    M = F_PP + F_PS * X_S + F_PR * X_R
    dM = -(Y_S * X_S + Y_R * X_R)
    return (value = M, derivative = dM)
end

function feshbach_eval_value(
        P::FeshbachResolvent,
        ε::ComplexF64,
        ::ReplicaFirst,
    )::Matrix{ComplexF64}
    F = P.generator
    kept = P.kept
    S = P.mediator
    R = P.replicas
    F_PP = F[kept, kept]
    F_PS = F[kept, S]
    F_SP = F[S, kept]

    if isempty(R)
        fac_S = lu(shifted_block(ε, F, S))
        return F_PP + F_PS * (fac_S \ F_SP)
    end

    F_PR = F[kept, R]
    F_RP = F[R, kept]
    F_SR = F[S, R]
    F_RS = F[R, S]

    if is_diagonal_block(F, R)
        inv_DR = invert_shifted_diagonal(ε, F, R)
        DR_inv_FRS = inv_DR .* F_RS
        DR_inv_FRP = inv_DR .* F_RP
        Sigma_S = F_SR * DR_inv_FRS
        fac_K = lu(shifted_block(ε, F, S) .- Sigma_S)
        X_S = fac_K \ (F_SP + F_SR * DR_inv_FRP)
        X_R = DR_inv_FRP + DR_inv_FRS * X_S
        return F_PP + F_PS * X_S + F_PR * X_R
    end

    fac_R = lu(shifted_block(ε, F, R))
    DR_inv_FRS = fac_R \ F_RS
    DR_inv_FRP = fac_R \ F_RP
    Sigma_S = F_SR * DR_inv_FRS
    fac_K = lu(shifted_block(ε, F, S) .- Sigma_S)
    X_S = fac_K \ (F_SP + F_SR * DR_inv_FRP)
    X_R = DR_inv_FRP + DR_inv_FRS * X_S
    return F_PP + F_PS * X_S + F_PR * X_R
end

function feshbach_eval_with_derivative(
        P::FeshbachResolvent,
        ε::ComplexF64,
        ::SidebandFirst,
    )::NamedTuple{(:value, :derivative), Tuple{Matrix{ComplexF64}, Matrix{ComplexF64}}}
    F = P.generator
    kept = P.kept
    S = P.mediator
    R = P.replicas
    F_PP = F[kept, kept]
    F_PS = F[kept, S]
    F_SP = F[S, kept]

    if is_diagonal_block(F, S)
        inv_DS = invert_shifted_diagonal(ε, F, S)
        DS_inv_FSP = inv_DS .* F_SP
        H_PP = F_PP + F_PS * DS_inv_FSP

        if isempty(R)
            Y_S = F_PS .* transpose(inv_DS)
            return (value = H_PP, derivative = -(Y_S * DS_inv_FSP))
        end

        F_PR = F[kept, R]
        F_RP = F[R, kept]
        F_SR = F[S, R]
        F_RS = F[R, S]

        DS_inv_FSR = inv_DS .* F_SR
        H_PR = F_PR + F_PS * DS_inv_FSR
        H_RP = F_RP + F_RS * DS_inv_FSP
        fac_KR = lu(shifted_block(ε, F, R) .- F_RS * DS_inv_FSR)

        X_R = fac_KR \ H_RP
        X_S = DS_inv_FSP + DS_inv_FSR * X_R

        Y_R = right_solve(fac_KR, H_PR)
        Y_S = (F_PS + Y_R * F_RS) .* transpose(inv_DS)

        M = H_PP + H_PR * X_R
        dM = -(Y_R * X_R + Y_S * X_S)
        return (value = M, derivative = dM)
    end

    fac_S = lu(shifted_block(ε, F, S))
    DS_inv_FSP = fac_S \ F_SP
    H_PP = F_PP + F_PS * DS_inv_FSP

    if isempty(R)
        dM = -(F_PS * (fac_S \ DS_inv_FSP))
        return (value = H_PP, derivative = dM)
    end

    F_PR = F[kept, R]
    F_RP = F[R, kept]
    F_SR = F[S, R]
    F_RS = F[R, S]

    DS_inv_FSR = fac_S \ F_SR
    H_PR = F_PR + F_PS * DS_inv_FSR
    H_RP = F_RP + F_RS * DS_inv_FSP
    fac_KR = lu(shifted_block(ε, F, R) .- F_RS * DS_inv_FSR)

    X_R = fac_KR \ H_RP
    X_S = DS_inv_FSP + DS_inv_FSR * X_R

    Y_R = right_solve(fac_KR, H_PR)
    Y_S = right_solve(fac_S, F_PS + Y_R * F_RS)

    M = H_PP + H_PR * X_R
    dM = -(Y_R * X_R + Y_S * X_S)
    return (value = M, derivative = dM)
end

function feshbach_eval_value(
        P::FeshbachResolvent,
        ε::ComplexF64,
        ::SidebandFirst,
    )::Matrix{ComplexF64}
    F = P.generator
    kept = P.kept
    S = P.mediator
    R = P.replicas
    F_PP = F[kept, kept]
    F_PS = F[kept, S]
    F_SP = F[S, kept]

    if is_diagonal_block(F, S)
        inv_DS = invert_shifted_diagonal(ε, F, S)
        DS_inv_FSP = inv_DS .* F_SP
        H_PP = F_PP + F_PS * DS_inv_FSP
        isempty(R) && return H_PP

        F_PR = F[kept, R]
        F_RP = F[R, kept]
        F_SR = F[S, R]
        F_RS = F[R, S]

        DS_inv_FSR = inv_DS .* F_SR
        H_PR = F_PR + F_PS * DS_inv_FSR
        H_RP = F_RP + F_RS * DS_inv_FSP
        fac_KR = lu(shifted_block(ε, F, R) .- F_RS * DS_inv_FSR)
        return H_PP + H_PR * (fac_KR \ H_RP)
    end

    fac_S = lu(shifted_block(ε, F, S))
    DS_inv_FSP = fac_S \ F_SP
    H_PP = F_PP + F_PS * DS_inv_FSP
    isempty(R) && return H_PP

    F_PR = F[kept, R]
    F_RP = F[R, kept]
    F_SR = F[S, R]
    F_RS = F[R, S]

    DS_inv_FSR = fac_S \ F_SR
    H_PR = F_PR + F_PS * DS_inv_FSR
    H_RP = F_RP + F_RS * DS_inv_FSP
    fac_KR = lu(shifted_block(ε, F, R) .- F_RS * DS_inv_FSR)
    return H_PP + H_PR * (fac_KR \ H_RP)
end

"""
    value_and_derivative(P::FeshbachResolvent, ε::Number) -> NamedTuple{(:value, :derivative), Tuple{Matrix{ComplexF64}, Matrix{ComplexF64}}}

Evaluate the Feshbach-Schur effective operator ``M(\\varepsilon)`` and its exact energy
derivative ``M'(\\varepsilon)``.

Computes ``M'(\\varepsilon) = -F_{PQ} (\\varepsilon I - F_{QQ})^{-2} F_{QP}`` using the
elimination order stored in `P`.

See also [`FeshbachResolvent`](@ref), [`self_energy`](@ref), [`retarded`](@ref).
"""
function value_and_derivative(
        P::FeshbachResolvent,
        ε::Number,
    )::NamedTuple{(:value, :derivative), Tuple{Matrix{ComplexF64}, Matrix{ComplexF64}}}
    return feshbach_eval_with_derivative(P, ComplexF64(ε), P.elimination)
end

function (P::FeshbachResolvent)(ε::Number)::Matrix{ComplexF64}
    return feshbach_eval_value(P, ComplexF64(ε), P.elimination)
end

function KC.self_energy(P::FeshbachResolvent, ε::Number)::Matrix{ComplexF64}
    return P(ε) - P.generator[P.kept, P.kept]
end

function retarded(P::FeshbachResolvent, ε::Number)::Matrix{ComplexF64}
    return inv(ComplexF64(ε) * I - P(ε))
end

function feshbach_eigen_branch(
        M::Matrix{ComplexF64},
        ε::ComplexF64,
    )::Tuple{ComplexF64, Vector{ComplexF64}, Vector{ComplexF64}}
    k = size(M, 1)
    if k == 1
        return (M[1, 1], ComplexF64[1.0], ComplexF64[1.0])
    end
    F_r = eigen(M)
    w = F_r.values
    VR = F_r.vectors
    best_i = 1
    best_d = abs(w[1] - ε)
    @inbounds for j in 2:length(w)
        d = abs(w[j] - ε)
        if d < best_d
            best_d = d
            best_i = j
        end
    end
    v = VR[:, best_i]
    lu_v = lu(VR; check = false)
    u = if issuccess(lu_v)
        e_i = zeros(ComplexF64, k)
        e_i[best_i] = one(ComplexF64)
        transpose(lu_v) \ e_i
    else
        F_l = eigen(Matrix(transpose(M)))
        wl = F_l.values
        VL = F_l.vectors
        best_l = 1
        best_dl = abs(wl[1] - w[best_i])
        @inbounds for j in 2:length(wl)
            d = abs(wl[j] - w[best_i])
            if d < best_dl
                best_dl = d
                best_l = j
            end
        end
        VL[:, best_l]
    end
    return (w[best_i], v, u)
end

function branch_newton_root(
        P::FeshbachResolvent,
        ε0::ComplexF64,
        method::BranchNewton,
    )::Tuple{ComplexF64, Float64}
    ε = ε0
    ev = try
        value_and_derivative(P, ε)
    catch err
        err isa SingularException || rethrow()
        return (ε, Inf)
    end
    μ, v, u = feshbach_eigen_branch(ev.value, ε)
    res = abs(μ - ε)
    for _ in 1:method.maxiter
        uv = transpose(u) * v
        uv_scale = norm(u) * norm(v)
        if !isfinite(uv) || abs(uv) <= 1.0e-14 * max(1.0, uv_scale)
            break
        end
        denom = one(ComplexF64) - (transpose(u) * (ev.derivative * v)) / uv
        if !isfinite(denom) || abs(denom) <= 1.0e-14
            break
        end
        step = (ε - μ) / denom
        isfinite(step) || break
        step_mag = abs(step)
        if step_mag > method.max_step
            step *= method.max_step / step_mag
        end
        accepted = false
        for _ in 1:6
            ε_try = ε - step
            ev_try = try
                value_and_derivative(P, ε_try)
            catch err
                err isa SingularException || rethrow()
                step *= 0.5
                continue
            end
            ε = ε_try
            ev = ev_try
            accepted = true
            break
        end
        accepted || break
        μ, v, u = feshbach_eigen_branch(ev.value, ε)
        res = abs(μ - ε)
        abs(step) < method.tol && break
    end
    return (ε, res)
end

function solve_poles(
        P::FeshbachResolvent,
        method::BranchNewton,
        seeds::AbstractVector{<:Number},
    )::Vector{ComplexF64}
    seed_vec = if isempty(seeds)
        k = length(P.kept)
        mean_real = sum(real(P.generator[p, p]) for p in P.kept) / k
        ε0 = ComplexF64(mean_real, 0.0)
        M0 = try
            P(ε0)
        catch err
            err isa SingularException || rethrow()
            shift = 1.0e-3 * max(1.0, norm(P.generator))
            try
                P(ε0 - im * shift)
            catch err2
                err2 isa SingularException || rethrow()
                P(ε0 + im * shift)
            end
        end
        ComplexF64[ComplexF64(s) for s in eigvals(M0)]
    else
        ComplexF64[ComplexF64(s) for s in seeds]
    end

    found = ComplexF64[]
    for s in seed_vec
        r, res = branch_newton_root(P, s, method)
        if isfinite(res) && res < 1.0e-9 && all(x -> abs(r - x) > 1.0e-7, found)
            push!(found, r)
        end
    end
    return sort!(found; by = real)
end

"""
    poles(P::FeshbachResolvent; method = BranchNewton(), seeds = ComplexF64[]) -> Vector{ComplexF64}

Find nonlinear poles ``\\varepsilon`` of the projected resolvent
``(\\varepsilon I - M(\\varepsilon))^{-1}`` solving ``\\varepsilon \\in \\sigma(M(\\varepsilon))``.

When `seeds` is empty, initial guesses are taken from the eigenvalues of ``M(\\varepsilon_0)``
at the mean bare real energy ``\\varepsilon_0 = |P|^{-1} \\sum_{p \\in P} \\operatorname{Re} F_{pp}``
(perturbed slightly off the real axis if an eliminated eigenvalue coincides with ``\\varepsilon_0``).
Converged roots with residual below `1e-9` are deduplicated within `1e-7` and sorted by
real part.

See also [`BranchNewton`](@ref), [`certified_poles`](@ref), [`residue`](@ref).
"""
function poles(
        P::FeshbachResolvent;
        method::AbstractPoleMethod = BranchNewton(),
        seeds::AbstractVector{<:Number} = ComplexF64[],
    )::Vector{ComplexF64}
    return solve_poles(P, method, seeds)
end

function contour_moments_pair(
        P::FeshbachResolvent,
        center::ComplexF64,
        radius::Float64,
        n::Int,
        num_moments::Int,
    )::Tuple{Bool, ComplexF64, Vector{ComplexF64}}
    m2 = 2 * n
    s2 = zeros(ComplexF64, num_moments)
    s1_0 = zero(ComplexF64)
    inv_m2 = inv(Float64(m2))
    inv_n = inv(Float64(n))
    step_angle = Float64(π) * inv_n
    for k in 0:(m2 - 1)
        z = cis(step_angle * k)
        ε = center + radius * z
        ev = try
            value_and_derivative(P, ε)
        catch err
            err isa SingularException || rethrow()
            return (false, ComplexF64(NaN, NaN), fill(ComplexF64(NaN, NaN), num_moments))
        end
        A_mat = ε * I - ev.value
        fac = lu(A_mat; check = false)
        issuccess(fac) ||
            return (false, ComplexF64(NaN, NaN), fill(ComplexF64(NaN, NaN), num_moments))
        B_mat = one(ComplexF64) * I - ev.derivative
        t = tr(fac \ B_mat)
        isfinite(t) ||
            return (false, ComplexF64(NaN, NaN), fill(ComplexF64(NaN, NaN), num_moments))
        w_base = radius * z * t
        if iseven(k)
            s1_0 += w_base * inv_n
        end
        w2 = w_base * inv_m2
        zk = one(ComplexF64)
        @inbounds for j in 1:num_moments
            s2[j] += zk * w2
            zk *= z
        end
    end
    return (true, s1_0, s2)
end

"""
    certified_poles(P::FeshbachResolvent, center::Number, radius::Real; n = 64, polish = true, max_poles = 7) -> CertifiedPoles

Locate and certify all resolvent poles inside an open disk using the Delves-Lyness argument
principle and Newton's identities.

Searches the open disk ``|\\varepsilon - \\mathrm{center}| < \\mathrm{radius}`` for poles of
``(\\varepsilon I - M(\\varepsilon))^{-1}``. The contour moments

```math
s_k = \\frac{1}{2\\pi i} \\oint z^k \\operatorname{tr}\\!\\left[(\\varepsilon I - M(\\varepsilon))^{-1} (I - M'(\\varepsilon))\\right] d\\varepsilon
```

are evaluated on `2n` equally spaced trapezoidal nodes with
``z = (\\varepsilon - \\mathrm{center}) / \\mathrm{radius}``, reusing the `n` even nodes for
the doubling error estimate. Certification requires ``M(\\varepsilon)`` to be analytic on the
closed disk (no eigenvalue of ``F_{QQ}`` inside or on the contour). When `polish` is `true`,
each companion-matrix root is refined with [`BranchNewton`](@ref). Throws an `ArgumentError`
if the certified winding count exceeds `max_poles`.

See also [`CertifiedPoles`](@ref), [`poles`](@ref), [`BranchNewton`](@ref).
"""
function certified_poles(
        P::FeshbachResolvent,
        center::Number,
        radius::Real;
        n::Int = 64,
        polish::Bool = true,
        max_poles::Int = 7,
    )::CertifiedPoles
    c = ComplexF64(center)
    ρ = Float64(radius)
    (isfinite(ρ) && ρ > 0.0) || throw(
        ArgumentError("Contour radius must be finite and strictly positive, got $radius"),
    )
    n >= 4 || throw(
        ArgumentError("Contour quadrature node count n must be at least 4, got $n"),
    )
    max_poles >= 1 || throw(
        ArgumentError("max_poles must be at least 1, got $max_poles"),
    )

    q_eigs = if isempty(P.eliminated)
        ComplexF64[]
    else
        eigvals(P.generator[P.eliminated, P.eliminated])
    end
    has_interior_q_pole = any(q -> abs(q - c) <= ρ * (1.0 + 1.0e-9), q_eigs)

    num_moments = max_poles + 2
    quad_ok, s1_0, s2 = contour_moments_pair(P, c, ρ, n, num_moments)
    if !quad_ok || !isfinite(s2[1]) || !isfinite(s1_0) || abs(real(s2[1])) > 1.0e15
        return CertifiedPoles(ComplexF64[], 0, Inf, Inf, false)
    end
    cnt = round(Int, real(s2[1]))
    ierr = abs(s2[1] - cnt)
    derr = abs(s2[1] - s1_0)

    if cnt < 0
        return CertifiedPoles(ComplexF64[], cnt, ierr, derr, false)
    end
    if cnt > max_poles
        if ierr < 1.0e-6 && derr < 1.0e-6 && !has_interior_q_pole
            throw(
                ArgumentError(
                    "Winding count $cnt exceeds max_poles = $max_poles; shrink radius or increase max_poles",
                ),
            )
        end
        return CertifiedPoles(ComplexF64[], cnt, ierr, derr, false)
    end

    ok = (ierr < 1.0e-6) && (derr < 1.0e-6) && !has_interior_q_pole
    if cnt == 0
        if any(j -> abs(s2[j]) >= 1.0e-6, 2:num_moments)
            ok = false
        end
        return CertifiedPoles(ComplexF64[], 0, ierr, derr, ok)
    end

    e = zeros(ComplexF64, cnt + 1)
    e[1] = one(ComplexF64)
    for k in 1:cnt
        acc = zero(ComplexF64)
        for i in 1:k
            sign_i = isodd(i) ? 1.0 : -1.0
            acc += sign_i * e[k - i + 1] * s2[i + 1]
        end
        e[k + 1] = acc / k
    end

    C = zeros(ComplexF64, cnt, cnt)
    for k in 1:cnt
        sign_k = isodd(k) ? 1.0 : -1.0
        C[1, k] = sign_k * e[k + 1]
    end
    for k in 2:cnt
        C[k, k - 1] = one(ComplexF64)
    end
    raw_eigs = eigvals(C)
    roots = ComplexF64[c + ρ * ComplexF64(z) for z in raw_eigs]

    if polish
        newton = BranchNewton()
        for i in eachindex(roots)
            r = roots[i]
            x, res = branch_newton_root(P, r, newton)
            if isfinite(res) && res < 1.0e-9 && abs(x - c) < ρ && abs(x - r) < 0.05 * ρ
                roots[i] = x
            else
                ok = false
            end
        end
    else
        res_tol = 1.0e-6 * max(1.0, ρ)
        for r in roots
            if !(abs(r - c) < ρ)
                ok = false
                continue
            end
            M_r = try
                P(r)
            catch err
                err isa SingularException || rethrow()
                ok = false
                continue
            end
            min_res = minimum(abs(w - r) for w in eigvals(M_r))
            if !(isfinite(min_res) && min_res < res_tol)
                ok = false
            end
        end
    end

    if ok
        for j in (cnt + 2):num_moments
            k_pow = j - 1
            s_check = zero(ComplexF64)
            for r in roots
                s_check += ((r - c) / ρ)^k_pow
            end
            if abs(s2[j] - s_check) >= 1.0e-4
                ok = false
                break
            end
        end
    end

    sort!(roots; by = real)
    return CertifiedPoles(roots, cnt, ierr, derr, ok)
end

"""
    residue(P::FeshbachResolvent, λ::Number; tol = 1.0e-8) -> Matrix{ComplexF64}

Compute the biorthogonal spectral residue matrix of ``(\\varepsilon I - M(\\varepsilon))^{-1}``
at a simple (possibly degenerate) pole ``\\lambda``.

For a non-degenerate pole,

```math
\\operatorname{Res}_{\\varepsilon = \\lambda} (\\varepsilon I - M(\\varepsilon))^{-1} =
\\frac{v u^T}{u^T (I - M'(\\lambda)) v},
```

where ``M(\\lambda) v = \\mu v`` and ``u^T M(\\lambda) = \\mu u^T``. When ``m \\ge 2``
eigenvalues of ``M(\\lambda)`` lie within `tol * max(1, norm(M(λ)))` of ``\\lambda``, the
full rank-``m`` residue ``V (U (I - M'(\\lambda)) V)^{-1} U`` is returned. Throws an
`ArgumentError` at an exceptional point or defective eigenvalue where the biorthogonal
pairing or derivative normalization is singular.

See also [`poles`](@ref), [`certified_poles`](@ref), [`retarded`](@ref).
"""
function residue(P::FeshbachResolvent, λ::Number; tol::Real = 1.0e-8)::Matrix{ComplexF64}
    tol_f = Float64(tol)
    (isfinite(tol_f) && tol_f > 0.0) || throw(
        ArgumentError("Residue degeneracy tolerance must be finite and positive, got $tol"),
    )
    z = ComplexF64(λ)
    ev = value_and_derivative(P, z)
    M = ev.value
    dM = ev.derivative
    k = size(M, 1)
    if k == 1
        nrm = one(ComplexF64) - dM[1, 1]
        if !isfinite(nrm) || abs(nrm) <= 1.0e-12
            throw(
                ArgumentError(
                    "Cannot compute simple-pole residue at an exceptional point or defective eigenvalue λ=$λ",
                ),
            )
        end
        return fill(inv(nrm), 1, 1)
    end

    F_r = eigen(M)
    w = F_r.values
    VR = F_r.vectors
    thresh = tol_f * max(1.0, norm(M))
    idx_r = Int[j for j in eachindex(w) if abs(w[j] - z) <= thresh]
    if isempty(idx_r)
        best_i = 1
        best_d = abs(w[1] - z)
        @inbounds for j in 2:length(w)
            d = abs(w[j] - z)
            if d < best_d
                best_d = d
                best_i = j
            end
        end
        push!(idx_r, best_i)
    end

    m = length(idx_r)
    F_l = eigen(Matrix(transpose(M)))
    wl = F_l.values
    VL = F_l.vectors

    if m == 1
        best_i = idx_r[1]
        v = VR[:, best_i]
        target = w[best_i]
        best_l = 1
        best_dl = abs(wl[1] - target)
        @inbounds for j in 2:length(wl)
            d = abs(wl[j] - target)
            if d < best_dl
                best_dl = d
                best_l = j
            end
        end
        u = VL[:, best_l]
        uv = transpose(u) * v
        uv_scale = norm(u) * norm(v)
        nrm = transpose(u) * (v - dM * v)
        if !isfinite(uv) || !isfinite(nrm) ||
                abs(uv) <= 1.0e-12 * uv_scale ||
                abs(nrm) <= 1.0e-12 * uv_scale
            throw(
                ArgumentError(
                    "Cannot compute simple-pole residue at an exceptional point or defective eigenvalue λ=$λ",
                ),
            )
        end
        return (v * transpose(u)) ./ nrm
    end

    V_deg = VR[:, idx_r]
    l_dists = Float64[abs(wlj - z) for wlj in wl]
    idx_l = sortperm(l_dists)[1:m]
    U_deg = Matrix(transpose(VL[:, idx_l]))

    G = U_deg * V_deg
    sv_G = svdvals(G)
    if isempty(sv_G) || !all(isfinite, sv_G) || sv_G[end] <= 1.0e-10 * max(1.0, sv_G[1])
        throw(
            ArgumentError(
                "Cannot compute simple-pole residue at an exceptional point or defective eigenvalue λ=$λ",
            ),
        )
    end

    B = U_deg * (V_deg - dM * V_deg)
    sv_B = svdvals(B)
    if isempty(sv_B) || !all(isfinite, sv_B) || sv_B[end] <= 1.0e-10 * max(1.0, sv_B[1])
        throw(
            ArgumentError(
                "Cannot compute simple-pole residue at an exceptional point or defective eigenvalue λ=$λ",
            ),
        )
    end

    return V_deg * (B \ U_deg)
end

"""
    scattering_matrix(P::FeshbachResolvent, ε::Number, port_widths::AbstractVector{<:Real}) -> Matrix{ComplexF64}

Evaluate the Fisher-Lee scattering matrix on the kept modes at frequency `ε`.

Computes

```math
S(\\varepsilon) = I - i W G_P^R(\\varepsilon) W, \\qquad W = \\operatorname{diag}(\\sqrt{\\gamma_e}),
```

where `port_widths` gives the non-negative external port coupling widths ``\\gamma_e`` for
each kept index in `P.kept`. For Fisher-Lee unitarity ``S(\\varepsilon)^\\dagger S(\\varepsilon) = I``,
the radiative port damping ``-\\tfrac{i}{2}\\gamma_j`` must already be included in the kept
diagonal entries `P.generator[P.kept[j], P.kept[j]]` (with no additional intrinsic loss or gain).

See also [`retarded`](@ref), [`FeshbachResolvent`](@ref).
"""
function scattering_matrix(
        P::FeshbachResolvent,
        ε::Number,
        port_widths::AbstractVector{<:Real},
    )::Matrix{ComplexF64}
    k = length(P.kept)
    length(port_widths) == k || throw(
        ArgumentError(
            "port_widths length ($(length(port_widths))) must match kept subspace dimension ($k)",
        ),
    )
    w_diag = Vector{Float64}(undef, k)
    @inbounds for i in 1:k
        gamma = Float64(port_widths[i])
        (isfinite(gamma) && gamma >= 0.0) || throw(
            ArgumentError("Port width at index $i must be finite and non-negative, got $gamma"),
        )
        w_diag[i] = sqrt(gamma)
    end
    W = Diagonal(w_diag)
    return Matrix{ComplexF64}(I, k, k) - im * (W * retarded(P, ε) * W)
end
