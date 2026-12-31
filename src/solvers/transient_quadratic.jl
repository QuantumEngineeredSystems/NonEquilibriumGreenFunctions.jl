# Exact real-time evolution of quadratic fermions coupled to driven leads.
#
# A `LorentzianBand` lead is one pseudomode orbital attached to a flat bath of width `2W`, so
# every lead reduces to flat baths on an enlarged orbital set. With the pole expansion of the
# Fermi function the memory of each flat bath becomes a finite set of vectors
#
#     z_p(t) = ∫ dt' exp[∫_{t'}^{t} (i μ(s) - T ζ_p) ds] G^R(t, t') e_j,
#
# which close linear equations of motion together with the density matrix ρ = -i G^<(t, t).

"""
    AbstractInitialState

Abstract supertype for the state of system and leads at the start of
[`propagate_greens`](@ref).

See also [`PartitionFree`](@ref), [`Partitioned`](@ref).
"""
abstract type AbstractInitialState end

"""
    PartitionFree() <: AbstractInitialState

Start from the stationary state of the coupled system and leads, with time-dependent
parameters frozen at their values at the start of the time span and all leads unshifted.

See also [`Partitioned`](@ref), [`propagate_greens`](@ref).
"""
struct PartitionFree <: AbstractInitialState end

"""
    Partitioned(occupations::Pair...) <: AbstractInitialState

Start from decoupled system and leads, with the leads in equilibrium, and switch the coupling
on at the start of the time span. Each pair `op => n` sets the initial occupation `0 <= n <= 1`
of a system orbital. Orbitals that are not listed start empty.

See also [`PartitionFree`](@ref), [`propagate_greens`](@ref).
"""
struct Partitioned{O <: Tuple} <: AbstractInitialState
    occupations::O
    function Partitioned(occupations::Pair{<:SQA.Op, <:Real}...)
        for (op, n) in occupations
            0 <= n <= 1 || throw(ArgumentError("Occupation of `$op` must lie in [0, 1], got $n"))
        end
        return new{typeof(occupations)}(occupations)
    end
end

"""
    propagate_greens(H, leads, tspan, ::ExactQuadratic; initial = PartitionFree(),
        parameter = Dict{Any, Any}(), reltol = 1.0e-8, abstol = 1.0e-10) -> TransientGreens

Solve the exact real-time evolution of a quadratic fermionic Hamiltonian `H` coupled to one or
more [`FermionLead`](@ref) reservoirs over `tspan = (t_start, t_stop)`.

Values in `parameter` are numbers or functions of time. Lead biases may be
[`StaticBias`](@ref), [`StepBias`](@ref), or [`HarmonicBias`](@ref). Leads require a
[`WideBand`](@ref) or [`LorentzianBand`](@ref) spectrum and a positive temperature.

See also [`TransientGreens`](@ref), [`PartitionFree`](@ref), [`Partitioned`](@ref),
[`steady_state_greens`](@ref).
"""
function propagate_greens end

# Lead occupation reference: the chemical potential that fixes the filling of the lead states.
reference_potential(bias::StaticBias) = Float64(bias.mu)
reference_potential(bias::StepBias) = Float64(bias.initial)
reference_potential(bias::HarmonicBias) = Float64(bias.offset)

switch_times(::AbstractBiasPolicy) = Float64[]
switch_times(bias::StepBias) = Float64[bias.switch_time]

struct FlatBath
    orbital::Int
    lead::Int
    gamma::Float64
    temperature::Float64
end

struct Pseudomode
    orbital::Int
    system_orbital::Int
    lead::Int
    coupling::Float64
end

# Single-particle Hamiltonian of the enlarged orbital set, without the lead energy shifts.
struct DrivenHamiltonian{P, D <: Tuple}
    static::Matrix{ComplexF64}
    program::P
    drives::D
    indices::Vector{Tuple{Int, Int}}
end

struct TransientModel{L <: Tuple, D <: DrivenHamiltonian}
    system_size::Int
    leads::L
    hamiltonian::D
    baths::Vector{FlatBath}
    pseudomodes::Vector{Pseudomode}
    pole_energies::Vector{Vector{Float64}}
    pole_weights::Vector{Vector{Float64}}
end

"""
    TransientGreens

Real-time Green's-function solution returned by [`propagate_greens`](@ref).

Equal-time observables take one time and correlation functions take two:

- `occupation(G, t)` and `occupation(G, op, t)`
- `particle_current(G, lead, t)` and `particle_current(G, lead, op, t)`
- `retarded`, `advanced`, `lesser`, `greater`, and `keldysh` as `f(G, t, t′)` or
  `f(G, op, t, t′)`

Forms without `op` return matrices in the `operators` basis.

# Fields
- `operators::Vector{O}`: system fermionic annihilation operators defining the matrix basis.
- `leads::L`: tuple of [`FermionLead`](@ref) reservoirs coupled to the system.
- `tspan::Tuple{Float64, Float64}`: solved time span.

See also [`ExactQuadratic`](@ref), [`FermionQuadraticGreens`](@ref).
"""
struct TransientGreens{O <: SQA.Op, L <: Tuple, M <: TransientModel, S}
    operators::Vector{O}
    leads::L
    tspan::Tuple{Float64, Float64}
    model::M
    segments::Vector{S}
    reltol::Float64
    abstol::Float64
end

function Base.show(io::IO, G::TransientGreens)
    print(
        io, "TransientGreens(orbitals=", length(G.operators), ", leads=", length(G.leads),
        ", tspan=", G.tspan, ")",
    )
    return nothing
end

# Poles of the Padé approximant f(x) = 1/2 - Σ_p κ_p [1/(x - iζ_p) + 1/(x + iζ_p)], obtained
# from the continued fraction of tanh(x/2).
function fermi_poles(count::Int)
    size = 2 * count
    offdiagonal = [inv(sqrt((2m - 1) * (2m + 1))) for m in 1:(size - 1)]
    values, vectors = eigen(SymTridiagonal(zeros(size), offdiagonal))
    upper = (count + 1):size
    energies = 2.0 ./ values[upper]
    weights = abs2.(vectors[1, upper]) .* energies .^ 2 ./ 4.0
    return energies, weights
end

fermi_pole_count(energy_scale::Float64, temp::Float64) = 10 + ceil(Int, 4.0 * sqrt(energy_scale / temp))

function split_parameters(parameter)
    static = Dict{Any, Any}()
    symbols = Any[]
    drives = Any[]
    for (symbol, value) in parameter
        if value isa Number
            static[symbol] = value
        elseif symbol isa Complex{Symbolics.Num}
            push!(symbols, real(symbol))
            push!(drives, real ∘ value)
            if !isempty(Symbolics.get_variables(imag(symbol)))
                push!(symbols, imag(symbol))
                push!(drives, imag ∘ value)
            end
        else
            push!(symbols, symbol)
            push!(drives, value)
        end
    end
    return static, symbols, Tuple(drives)
end

function hamiltonian_matrix(H::DrivenHamiltonian, t::Float64)::Matrix{ComplexF64}
    h = copy(H.static)
    isempty(H.indices) && return h
    inputs = map(drive -> ComplexF64(drive(t)), H.drives)
    values = ExactScalars.evaluate(ComplexF64, H.program, inputs)
    for (k, (i, j)) in enumerate(H.indices)
        h[i, j] += values[k]
    end
    norm(h - adjoint(h)) <= 1.0e-10 * max(1.0, norm(h)) || throw(
        ArgumentError("The Hamiltonian is not Hermitian at t = $t"),
    )
    return h
end

function check_transient_lead(lead::FermionLead)
    spectrum(lead) isa Union{WideBand, LorentzianBand} || throw(
        ArgumentError(
            "propagate_greens requires a WideBand or LorentzianBand spectrum on lead :$(reservoir_name(lead)), got $(typeof(spectrum(lead)))",
        ),
    )
    temperature(lead) > 0 || throw(
        ArgumentError("propagate_greens requires a positive temperature on lead :$(reservoir_name(lead))"),
    )
    return nothing
end

function build_transient_model(H, operators, leads::Tuple, parameter, t_start::Float64)
    static_parameter, symbols, drives = split_parameters(parameter)
    entries = quadratic_fermion_entries(SQA.Coeff, identity, H, operators, static_parameter)

    system_size = length(operators)
    baths = FlatBath[]
    pseudomode_list = Pseudomode[]
    centers = Float64[]
    for (alpha, lead) in enumerate(leads)
        check_transient_lead(lead)
        spec = spectrum(lead)
        temp = Float64(temperature(lead))
        for op in coupling_operators(lead)
            orbital = find_operator_index(operators, op)
            if spec isa WideBand
                push!(baths, FlatBath(orbital, alpha, Float64(spec.gamma), temp))
            else
                mode = pseudomodes(spec)
                push!(centers, mode.frequency)
                mode_orbital = system_size + length(centers)
                push!(pseudomode_list, Pseudomode(mode_orbital, orbital, alpha, mode.coupling))
                push!(baths, FlatBath(mode_orbital, alpha, mode.linewidth, temp))
            end
        end
    end

    n = system_size + length(centers)
    static = zeros(ComplexF64, n, n)
    for (k, mode) in enumerate(pseudomode_list)
        static[mode.orbital, mode.orbital] = centers[k]
        static[mode.orbital, mode.system_orbital] = mode.coupling
        static[mode.system_orbital, mode.orbital] = mode.coupling
    end
    program = ExactScalars.compile_eval(SQA.Coeff[entry[3] for entry in entries], symbols)
    hamiltonian = DrivenHamiltonian(static, program, drives, [(i, j) for (i, j, _) in entries])

    h = hamiltonian_matrix(hamiltonian, t_start)
    potentials = [reference_potential(chemical_potential(lead)) for lead in leads]
    width = maximum(bath.gamma for bath in baths)
    energy_scale = width + maximum(abs, potentials) + maximum(abs, eigvals(Hermitian(h)))
    poles = [fermi_poles(fermi_pole_count(energy_scale, bath.temperature)) for bath in baths]
    return TransientModel(
        system_size, leads, hamiltonian, baths, pseudomode_list, first.(poles), last.(poles)
    )
end

lead_potential(model::TransientModel, lead::Int, t::Float64) =
    chemical_potential(chemical_potential(model.leads[lead]), t)

# Effective Hamiltonian h(t) - iΓ/2, with pseudomodes following the bias of their lead.
function effective_hamiltonian(model::TransientModel, t::Float64, lead_shift::F) where {F}
    h = hamiltonian_matrix(model.hamiltonian, t)
    for mode in model.pseudomodes
        h[mode.orbital, mode.orbital] += lead_shift(mode.lead)
    end
    for bath in model.baths
        h[bath.orbital, bath.orbital] -= 0.5im * bath.gamma
    end
    return h
end

function effective_hamiltonian(model::TransientModel, t::Float64)
    return effective_hamiltonian(
        model, t,
        lead -> lead_potential(model, lead, t) -
            reference_potential(chemical_potential(model.leads[lead])),
    )
end

# Columns of the state matrix [ρ z] that hold the memory vectors of each bath.
function memory_columns(model::TransientModel)
    first_column = size(model.hamiltonian.static, 1) + 1
    columns = UnitRange{Int}[]
    for energies in model.pole_energies
        push!(columns, first_column:(first_column + length(energies) - 1))
        first_column += length(energies)
    end
    return columns
end

function add_bath_source!(dρ, model::TransientModel, z)
    n = size(dρ, 1)
    column = 0
    for (bath, weights) in zip(model.baths, model.pole_weights)
        j = bath.orbital
        dρ[j, j] += 0.5 * bath.gamma
        for weight in weights
            column += 1
            amplitude = bath.gamma * bath.temperature * weight
            for i in 1:n
                dρ[i, j] += amplitude * z[i, column]
                dρ[j, i] += amplitude * conj(z[i, column])
            end
        end
    end
    return dρ
end

function initial_state(model::TransientModel, operators, t_start::Float64, ::PartitionFree)
    for lead in model.leads, t_switch in switch_times(chemical_potential(lead))
        t_switch >= t_start || throw(
            ArgumentError(
                "PartitionFree requires the bias of lead :$(reservoir_name(lead)) to switch at or after the start of tspan",
            ),
        )
    end
    h = effective_hamiltonian(model, t_start, Returns(0.0))
    maximum(imag, eigvals(h)) < -1.0e-12 * max(1.0, norm(h)) || throw(
        ArgumentError(
            "PartitionFree has no unique stationary state: some orbitals are decoupled from every lead",
        ),
    )
    n = size(h, 1)
    columns = memory_columns(model)
    state = zeros(ComplexF64, n, last(last(columns)))
    for (b, bath) in enumerate(model.baths)
        mu = reference_potential(chemical_potential(model.leads[bath.lead]))
        for (column, energy) in zip(columns[b], model.pole_energies[b])
            state[:, column] = inv(complex(mu, bath.temperature * energy) * I - h)[:, bath.orbital]
        end
    end
    source = add_bath_source!(zeros(ComplexF64, n, n), model, view(state, :, (n + 1):size(state, 2)))
    ρ = sylvester(-im .* h, im .* Matrix(adjoint(h)), source)
    state[:, 1:n] = 0.5 .* (ρ .+ adjoint(ρ))
    return state
end

function initial_state(model::TransientModel, operators, ::Float64, initial::Partitioned)
    n = size(model.hamiltonian.static, 1)
    columns = memory_columns(model)
    state = zeros(ComplexF64, n, last(last(columns)))
    for (op, occupied) in initial.occupations
        j = find_operator_index(operators, op)
        state[j, j] = occupied
    end
    for (b, bath) in enumerate(model.baths)
        j = bath.orbital
        j > model.system_size || continue
        # Isolated pseudomode in equilibrium with its own flat bath.
        mu = reference_potential(chemical_potential(model.leads[bath.lead]))
        energy = model.hamiltonian.static[j, j] - 0.5im * bath.gamma
        occupied = 0.5
        for (p, column) in enumerate(columns[b])
            z = inv(complex(mu, bath.temperature * model.pole_energies[b][p]) - energy)
            state[j, column] = z
            occupied += 2.0 * bath.temperature * model.pole_weights[b][p] * real(z)
        end
        state[j, j] = occupied
    end
    return state
end

# Right-hand side for [ρ z]. Times are clamped to the open interior of the segment, so that a
# bias switching at a segment boundary is evaluated on the correct side.
struct EqualTimeEvolution{M <: TransientModel}
    model::M
    columns::Vector{UnitRange{Int}}
    interior::Tuple{Float64, Float64}
end

function (evolution::EqualTimeEvolution)(dstate, state, ::Any, t)
    model = evolution.model
    time = clamp(t, evolution.interior...)
    h = effective_hamiltonian(model, time)
    n = size(h, 1)
    mul!(dstate, h, state, -im, false)
    dρ = view(dstate, :, 1:n)
    dρ .+= adjoint(copy(dρ))
    add_bath_source!(dρ, model, view(state, :, (n + 1):size(state, 2)))
    for (b, bath) in enumerate(model.baths)
        mu = lead_potential(model, bath.lead, time)
        for (column, energy) in zip(evolution.columns[b], model.pole_energies[b])
            rate = complex(-bath.temperature * energy, mu)
            for i in 1:n
                dstate[i, column] += rate * state[i, column]
            end
            dstate[bath.orbital, column] -= im
        end
    end
    return nothing
end

function segment_boundaries(leads::Tuple, t_start::Float64, t_stop::Float64)
    inner = Float64[]
    for lead in leads, t in switch_times(chemical_potential(lead))
        t_start < t < t_stop && push!(inner, t)
    end
    return [t_start; sort!(unique!(inner)); t_stop]
end

function propagate_greens(
        H,
        leads,
        tspan::Tuple{Real, Real},
        ::ExactQuadratic;
        initial::AbstractInitialState = PartitionFree(),
        parameter = Dict{Any, Any}(),
        reltol::Real = 1.0e-8,
        abstol::Real = 1.0e-10,
    )
    t_start, t_stop = Float64.(tspan)
    (isfinite(t_start) && isfinite(t_stop) && t_start < t_stop) || throw(
        ArgumentError("tspan must be finite and increasing, got $tspan"),
    )
    leads_tuple = normalize_fermion_leads(leads)
    isempty(leads_tuple) && throw(ArgumentError("ExactQuadratic requires at least one FermionLead"))
    operators = discover_fermion_operators(H, leads_tuple, first(split_parameters(parameter)))
    model = build_transient_model(H, operators, leads_tuple, parameter, t_start)

    state = initial_state(model, operators, t_start, initial)
    columns = memory_columns(model)
    boundaries = segment_boundaries(leads_tuple, t_start, t_stop)
    function solve_segment(start, k)
        t0, t1 = boundaries[k], boundaries[k + 1]
        evolution = EqualTimeEvolution(model, columns, (nextfloat(t0), prevfloat(t1)))
        return solve(ODEProblem(evolution, start, (t0, t1)), Tsit5(); reltol, abstol)
    end
    segments = [solve_segment(state, 1)]
    for k in 2:(length(boundaries) - 1)
        push!(segments, solve_segment(segments[end].u[end], k))
    end
    return TransientGreens(
        operators, leads_tuple, (t_start, t_stop), model, segments, Float64(reltol), Float64(abstol)
    )
end

function check_time(G::TransientGreens, t::Real)
    G.tspan[1] <= t <= G.tspan[2] || throw(
        ArgumentError("Time $t lies outside the solved time span $(G.tspan)"),
    )
    return nothing
end

function state_at(G::TransientGreens, t::Real)::Matrix{ComplexF64}
    check_time(G, t)
    k = findfirst(segment -> t <= segment.t[end], G.segments)::Int
    return G.segments[k](Float64(t))
end

function occupation(G::TransientGreens, t::Real)::Matrix{ComplexF64}
    system = 1:length(G.operators)
    return state_at(G, t)[system, system]
end

function occupation(G::TransientGreens, op::SQA.Op, t::Real)::Float64
    idx = find_operator_index(G.operators, op)
    return real(state_at(G, t)[idx, idx])
end

function find_lead_index(G::TransientGreens, lead::FermionLead)::Int
    idx = find_lead_index_in_tuple(G.leads, lead, 1)
    idx > 0 && return idx
    throw(ArgumentError("Lead :$(reservoir_name(lead)) is not attached to this TransientGreens"))
end

function lead_current(G::TransientGreens, lead_idx::Int, orbitals, t::Real)::Float64
    model = G.model
    state = state_at(G, t)
    current = 0.0
    for mode in model.pseudomodes
        mode.lead == lead_idx && mode.system_orbital in orbitals || continue
        current += 2.0 * mode.coupling * imag(state[mode.orbital, mode.system_orbital])
    end
    for (b, columns) in enumerate(memory_columns(model))
        bath = model.baths[b]
        j = bath.orbital
        bath.lead == lead_idx && j in orbitals || continue
        inflow = 0.5
        for (column, weight) in zip(columns, model.pole_weights[b])
            inflow += 2.0 * bath.temperature * weight * real(state[j, column])
        end
        current += bath.gamma * (inflow - real(state[j, j]))
    end
    return current
end

function particle_current(G::TransientGreens, lead::FermionLead, t::Real)::Float64
    return lead_current(G, find_lead_index(G, lead), eachindex(G.operators), t)
end

function particle_current(G::TransientGreens, lead::FermionLead, op::SQA.Op, t::Real)::Float64
    return lead_current(G, find_lead_index(G, lead), (find_operator_index(G.operators, op),), t)
end

# Evolution in the first time argument of G^R(t, t′) or G^<(t, t′) for t > t′. The last rows
# of the state accumulate the bias phase ∫ μ(s) ds of each lead; `memory` holds z_p(t′)†, and
# has no columns for the retarded function.
struct TwoTimeEvolution{M <: TransientModel}
    model::M
    memory::Matrix{ComplexF64}
    columns::Vector{UnitRange{Int}}
    t_prime::Float64
    interior::Tuple{Float64, Float64}
end

function (evolution::TwoTimeEvolution)(dstate, state, ::Any, t)
    model = evolution.model
    time = clamp(t, evolution.interior...)
    h = effective_hamiltonian(model, time)
    n = size(h, 1)
    fill!(dstate, 0)
    mul!(view(dstate, 1:n, :), h, view(state, 1:n, :), -im, false)
    isempty(evolution.memory) && return nothing
    for lead in eachindex(model.leads)
        dstate[n + lead, 1] = lead_potential(model, lead, time)
    end
    elapsed = t - evolution.t_prime
    for (b, bath) in enumerate(model.baths)
        phase = state[n + bath.lead, 1]
        for (p, column) in enumerate(evolution.columns[b])
            amplitude = im * bath.gamma * bath.temperature * model.pole_weights[b][p] *
                exp(-im * phase - bath.temperature * model.pole_energies[b][p] * elapsed)
            for m in axes(state, 2)
                dstate[bath.orbital, m] += amplitude * evolution.memory[m, column - n]
            end
        end
    end
    return nothing
end

function evolve_first_time(G::TransientGreens, initial::Matrix{ComplexF64}, memory, t::Float64, t_prime::Float64)
    model = G.model
    n = size(initial, 1)
    state = [initial; zeros(ComplexF64, length(model.leads), size(initial, 2))]
    columns = memory_columns(model)
    boundaries = segment_boundaries(model.leads, t_prime, t)
    for k in 1:(length(boundaries) - 1)
        t0, t1 = boundaries[k], boundaries[k + 1]
        interior = (nextfloat(t0), prevfloat(t1))
        evolution = TwoTimeEvolution(model, memory, columns, t_prime, interior)
        problem = ODEProblem(evolution, state, (t0, t1))
        segment = solve(problem, Tsit5(); G.reltol, G.abstol, save_everystep = false)
        state = segment.u[end]
    end
    return state[1:length(G.operators), :]
end

function retarded(G::TransientGreens, t::Real, t_prime::Real)::Matrix{ComplexF64}
    check_time(G, t)
    check_time(G, t_prime)
    n = size(G.model.hamiltonian.static, 1)
    n_system = length(G.operators)
    t < t_prime && return zeros(ComplexF64, n_system, n_system)
    initial = Matrix{ComplexF64}(-im * I, n, n_system)
    t == t_prime && return initial[1:n_system, :]
    return evolve_first_time(G, initial, zeros(ComplexF64, n_system, 0), Float64(t), Float64(t_prime))
end

function advanced(G::TransientGreens, t::Real, t_prime::Real)::Matrix{ComplexF64}
    return Matrix(adjoint(retarded(G, t_prime, t)))
end

function lesser(G::TransientGreens, t::Real, t_prime::Real)::Matrix{ComplexF64}
    check_time(G, t)
    t < t_prime && return -Matrix(adjoint(lesser(G, t_prime, t)))
    state = state_at(G, t_prime)
    n = size(state, 1)
    system = 1:length(G.operators)
    t == t_prime && return im .* state[system, system]
    memory = conj.(state[system, (n + 1):end])
    return evolve_first_time(G, im .* state[:, system], memory, Float64(t), Float64(t_prime))
end

function greater(G::TransientGreens, t::Real, t_prime::Real)::Matrix{ComplexF64}
    t < t_prime && return -Matrix(adjoint(greater(G, t_prime, t)))
    return lesser(G, t, t_prime) .+ retarded(G, t, t_prime)
end

function keldysh(G::TransientGreens, t::Real, t_prime::Real)::Matrix{ComplexF64}
    return lesser(G, t, t_prime) .+ greater(G, t, t_prime)
end

for component in (:retarded, :advanced, :lesser, :greater, :keldysh)
    @eval function $component(G::TransientGreens, op::SQA.Op, t::Real, t_prime::Real)::ComplexF64
        idx = find_operator_index(G.operators, op)
        return $component(G, t, t_prime)[idx, idx]
    end
end
