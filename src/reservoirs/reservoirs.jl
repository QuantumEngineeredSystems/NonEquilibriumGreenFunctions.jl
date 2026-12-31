"""
    AbstractBiasPolicy

Abstract supertype for chemical-potential bias protocols applied to a
[`FermionLead`](@ref).
"""
abstract type AbstractBiasPolicy end

"""
    StaticBias(mu::Real)

Time-independent chemical potential policy `μ(t) = mu`.
"""
struct StaticBias{T <: Real} <: AbstractBiasPolicy
    mu::T
    function StaticBias{T}(mu::T) where {T <: Real}
        isfinite(mu) || throw(ArgumentError("StaticBias mu must be finite, got $mu"))
        return new{T}(mu)
    end
end

StaticBias(mu::T) where {T <: Real} = StaticBias{float(T)}(float(mu))

(bias::StaticBias)(::Real) = Float64(bias.mu)

fermi_distribution(ω::Real, bias::StaticBias, T::Real) = fermi_distribution(ω, bias.mu, T)

"""
    StepBias(initial::Real, final::Real, switch_time::Real = 0.0)
    StepBias(initial::Real, final::Real; switch_time::Real = 0.0)

Quenched bias policy equal to `initial` for `t < switch_time` and `final` for
`t >= switch_time`.

The quench shifts the energies of the lead by `final - initial` and keeps the occupation of
its states, fixed by the chemical potential `initial`. A finite band therefore moves with
the bias, unlike under [`StaticBias`](@ref), which changes only the chemical potential.
"""
struct StepBias{T <: Real} <: AbstractBiasPolicy
    initial::T
    final::T
    switch_time::T
    function StepBias{T}(initial::T, final::T, switch_time::T) where {T <: Real}
        isfinite(initial) || throw(ArgumentError("StepBias initial must be finite, got $initial"))
        isfinite(final) || throw(ArgumentError("StepBias final must be finite, got $final"))
        isfinite(switch_time) || throw(ArgumentError("StepBias switch_time must be finite, got $switch_time"))
        return new{T}(initial, final, switch_time)
    end
end

function StepBias(initial::Real, final::Real, switch_time::Real)
    i, f, ts = promote(float(initial), float(final), float(switch_time))
    return StepBias{typeof(i)}(i, f, ts)
end

StepBias(initial::Real, final::Real; switch_time::Real = 0.0) = StepBias(initial, final, switch_time)

function (bias::StepBias)(t::Real)
    return Float64(t) < Float64(bias.switch_time) ? Float64(bias.initial) : Float64(bias.final)
end

"""
    HarmonicBias(offset::Real, amplitude::Real, frequency::Real, phase::Real = 0.0)

Time-periodic chemical-potential bias policy:

    μ(t) = offset + amplitude * cos(frequency * t + phase)

with non-negative drive `frequency >= 0`.

The drive shifts the energies of the lead by `μ(t) - offset` and keeps the occupation of its
states, fixed by the chemical potential `offset`. A finite band therefore moves with the bias.
"""
struct HarmonicBias{T <: Real} <: AbstractBiasPolicy
    offset::T
    amplitude::T
    frequency::T
    phase::T
    function HarmonicBias{T}(offset::T, amplitude::T, frequency::T, phase::T) where {T <: Real}
        isfinite(offset) || throw(ArgumentError("HarmonicBias offset must be finite, got $offset"))
        isfinite(amplitude) || throw(ArgumentError("HarmonicBias amplitude must be finite, got $amplitude"))
        (frequency >= zero(T) && isfinite(frequency)) ||
            throw(ArgumentError("HarmonicBias frequency must be finite and non-negative, got $frequency"))
        isfinite(phase) || throw(ArgumentError("HarmonicBias phase must be finite, got $phase"))
        return new{T}(offset, amplitude, frequency, phase)
    end
end

function HarmonicBias(offset::Real, amplitude::Real, frequency::Real, phase::Real = 0.0)
    o, a, w, p = promote(float(offset), float(amplitude), float(frequency), float(phase))
    return HarmonicBias{typeof(o)}(o, a, w, p)
end

function (bias::HarmonicBias)(t::Real)
    return Float64(bias.offset) +
        Float64(bias.amplitude) * cos(Float64(bias.frequency) * Float64(t) + Float64(bias.phase))
end

"""
    AbstractCouplingFrame

Abstract supertype for system-bath coupling frame policies of a [`BosonBath`](@ref).
"""
abstract type AbstractCouplingFrame end

"""
    FullCoupling()

Full non-RWA system-bath coupling retaining both rotating and counter-rotating
terms and obeying the exact symmetric quantum fluctuation-dissipation theorem.
"""
struct FullCoupling <: AbstractCouplingFrame end

"""
    CausalRWA()

Causal rotating-wave approximation coupling frame retaining only positive-frequency
bath modes while preserving analyticity in the upper half-plane.
"""
struct CausalRWA <: AbstractCouplingFrame end

"""
    WhiteNoiseMarkov()

Memoryless Markovian coupling frame with frequency-independent damping
`Re γ̃(0)` and classical white Johnson-Nyquist noise `2 * Re γ̃(0) * T`.
"""
struct WhiteNoiseMarkov <: AbstractCouplingFrame end

"""
    AbstractReservoir

Abstract supertype for macroscopic fermionic leads and bosonic thermal baths.
"""
abstract type AbstractReservoir end

normalize_coupling_operators(ops::Tuple) = ops
normalize_coupling_operators(ops::AbstractVector) = Tuple(ops)
normalize_coupling_operators(op) = (op,)

normalize_bias(bias::AbstractBiasPolicy) = bias
normalize_bias(mu::Real) = StaticBias(float(mu))

"""
    FermionLead(name::Symbol, ops, spectrum::AbstractSpectralDensity; temperature::Real, chemical_potential = 0.0)

Fermionic reservoir identified by `name`, coupled to system annihilation operators `ops`
with spectral density `spectrum`.

`ops` is normalized to a concrete `Tuple`, `temperature >= 0` sets the lead temperature,
and `chemical_potential` specifies the bias policy (real values are wrapped in
[`StaticBias`](@ref)).
"""
struct FermionLead{O <: Tuple, S <: AbstractSpectralDensity, T <: Real, B <: AbstractBiasPolicy} <: AbstractReservoir
    name::Symbol
    operators::O
    spectrum::S
    temperature::T
    chemical_potential::B
    function FermionLead{O, S, T, B}(
            name::Symbol,
            operators::O,
            spectrum::S,
            temperature::T,
            chemical_potential::B,
        ) where {O <: Tuple, S <: AbstractSpectralDensity, T <: Real, B <: AbstractBiasPolicy}
        isempty(operators) &&
            throw(ArgumentError("FermionLead requires at least one coupling operator"))
        n_ops = length(operators)
        for i in 1:(n_ops - 1), j in (i + 1):n_ops
            operators[i] == operators[j] && throw(
                ArgumentError(
                    "FermionLead coupling operators must be distinct; found duplicate `$(operators[i])`",
                ),
            )
        end
        (temperature >= zero(T) && isfinite(temperature)) ||
            throw(ArgumentError("FermionLead temperature must be finite and non-negative, got $temperature"))
        return new{O, S, T, B}(name, operators, spectrum, temperature, chemical_potential)
    end
end

function FermionLead(
        name::Symbol,
        ops,
        spectrum::AbstractSpectralDensity;
        temperature::Real,
        chemical_potential = 0.0,
    )
    normalized_ops = normalize_coupling_operators(ops)
    temp = float(temperature)
    bias = normalize_bias(chemical_potential)
    return FermionLead{typeof(normalized_ops), typeof(spectrum), typeof(temp), typeof(bias)}(
        name,
        normalized_ops,
        spectrum,
        temp,
        bias,
    )
end

"""
    BosonBath(op, spectrum::AbstractSpectralDensity; temperature::Real, frame::AbstractCouplingFrame = FullCoupling())

Bosonic thermal reservoir coupled to system operator `op` with spectral density
`spectrum`, temperature `temperature >= 0`, and coupling frame policy `frame`.
"""
struct BosonBath{O, S <: AbstractSpectralDensity, T <: Real, F <: AbstractCouplingFrame} <: AbstractReservoir
    operator::O
    spectrum::S
    temperature::T
    frame::F
    function BosonBath{O, S, T, F}(
            operator::O,
            spectrum::S,
            temperature::T,
            frame::F,
        ) where {O, S <: AbstractSpectralDensity, T <: Real, F <: AbstractCouplingFrame}
        (temperature >= zero(T) && isfinite(temperature)) ||
            throw(ArgumentError("BosonBath temperature must be finite and non-negative, got $temperature"))
        return new{O, S, T, F}(operator, spectrum, temperature, frame)
    end
end

function BosonBath(
        op,
        spectrum::AbstractSpectralDensity;
        temperature::Real,
        frame::AbstractCouplingFrame = FullCoupling(),
    )
    temp = float(temperature)
    return BosonBath{typeof(op), typeof(spectrum), typeof(temp), typeof(frame)}(
        op,
        spectrum,
        temp,
        frame,
    )
end

"""
    reservoir_name(lead::FermionLead) -> Symbol

Return the symbolic name of `lead`.
"""
reservoir_name(lead::FermionLead) = lead.name

"""
    coupling_operators(lead::FermionLead) -> Tuple

Return the tuple of system operators coupled to `lead`.
"""
coupling_operators(lead::FermionLead) = lead.operators

"""
    coupling_operator(bath::BosonBath)

Return the system operator coupled to `bath`.
"""
coupling_operator(bath::BosonBath) = bath.operator

"""
    spectrum(reservoir::AbstractReservoir) -> AbstractSpectralDensity

Return the spectral density of `reservoir`.
"""
spectrum(reservoir::AbstractReservoir) = reservoir.spectrum

"""
    temperature(reservoir::AbstractReservoir) -> Real

Return the temperature of `reservoir`.
"""
temperature(reservoir::AbstractReservoir) = reservoir.temperature

"""
    chemical_potential(lead::FermionLead) -> AbstractBiasPolicy
    chemical_potential(lead::FermionLead, t::Real) -> Float64
    chemical_potential(bias::StaticBias) -> Float64
    chemical_potential(bias::AbstractBiasPolicy, t::Real) -> Float64

Return the chemical-potential bias policy of `lead`, or evaluate a bias policy
at time `t`.
"""
chemical_potential(lead::FermionLead) = lead.chemical_potential
chemical_potential(lead::FermionLead, t::Real) = lead.chemical_potential(t)
chemical_potential(bias::StaticBias) = Float64(bias.mu)
chemical_potential(bias::AbstractBiasPolicy, t::Real) = bias(t)

"""
    coupling_frame(bath::BosonBath) -> AbstractCouplingFrame

Return the coupling frame policy of `bath`.
"""
coupling_frame(bath::BosonBath) = bath.frame

"""
    hybridization(lead::FermionLead, ω::Real) -> NamedTuple{(:retarded, :lesser), Tuple{ComplexF64, ComplexF64}}

Evaluate the steady-state retarded and lesser hybridization self-energies of a
statically biased [`FermionLead`](@ref) at frequency `ω`:

    Σ^R(ω) = hybridization_retarded(spectrum(lead), ω)
    Σ^<(ω) = im * (-2 * imag(Σ^R(ω))) * fermi_distribution(ω, μ, T).
"""
function hybridization(
        lead::FermionLead{O, S, T, <:StaticBias},
        ω::Real,
    ) where {O <: Tuple, S <: AbstractSpectralDensity, T <: Real}
    retarded = hybridization_retarded(lead.spectrum, ω)
    gamma = -2.0 * imag(retarded)
    lesser = ComplexF64(
        0.0,
        gamma * fermi_distribution(ω, lead.chemical_potential.mu, lead.temperature),
    )
    return (; retarded, lesser)
end

function hybridization(lead::FermionLead, ::Real)
    throw(
        ArgumentError(
            "Steady-state frequency-domain hybridization requires StaticBias, got $(typeof(lead.chemical_potential))",
        ),
    )
end

function damping_kernel(
        bath::BosonBath{O, S, T, FullCoupling},
        ω::Real,
    ) where {O, S <: AbstractSpectralDensity, T <: Real}
    return damping_kernel(bath.spectrum, ω)
end

function damping_kernel(
        bath::BosonBath{O, S, T, CausalRWA},
        ω::Real,
    ) where {O, S <: AbstractSpectralDensity, T <: Real}
    return damping_kernel(bath.spectrum, ω)
end

function damping_kernel(
        bath::BosonBath{O, S, T, WhiteNoiseMarkov},
        ::Real,
    ) where {O, S <: AbstractSpectralDensity, T <: Real}
    return ComplexF64(real(damping_kernel(bath.spectrum, 0.0)), 0.0)
end

function zero_frequency_noise(spec::OhmicDrude, temp::Float64)
    return iszero(temp) ? 0.0 : 2.0 * Float64(spec.gamma) * temp
end

function zero_frequency_noise(spec::UnderdampedMode, temp::Float64)
    iszero(temp) && return 0.0
    g = Float64(spec.coupling)
    w0 = Float64(spec.omega0)
    k = Float64(spec.damping)
    return 4.0 * (g * g) * k * temp / (w0^4)
end

function zero_frequency_noise(spec::TabulatedSpectrum, temp::Float64)
    iszero(temp) && return 0.0
    freqs = spec.frequencies
    vals = spec.values
    idx0 = searchsortedfirst(freqs, 0.0)
    if idx0 <= length(freqs) && Float64(freqs[idx0]) == 0.0 && iszero(vals[idx0]) && idx0 < length(freqs)
        slope = Float64(vals[idx0 + 1]) / Float64(freqs[idx0 + 1])
        return 2.0 * slope * temp
    end
    j0 = spectral_density(spec, 0.0)
    return iszero(j0) ? 0.0 : Inf
end

function zero_frequency_noise(spec::AbstractSpectralDensity, temp::Float64)
    j0 = spectral_density(spec, 0.0)
    iszero(j0) && return 0.0
    return iszero(temp) ? 0.0 : Inf
end

"""
    noise_spectrum(bath::BosonBath, ω::Real) -> Float64

Evaluate the symmetrized bath force-noise power spectrum `S(ω)` at frequency `ω`:
- [`FullCoupling`](@ref): exact quantum FDT `J(|ω|) * coth(|ω| / (2 * T))`
  (with the smooth `ω -> 0` Johnson-Nyquist limit `2 * Re γ̃(0) * T`).
- [`CausalRWA`](@ref): positive-frequency RWA noise (`0.0` for `ω < 0`).
- [`WhiteNoiseMarkov`](@ref): classical white noise `2 * Re γ̃(0) * T`.
"""
function noise_spectrum(
        bath::BosonBath{O, S, T, FullCoupling},
        ω::Real,
    ) where {O, S <: AbstractSpectralDensity, T <: Real}
    absw = abs(Float64(ω))
    temp = Float64(bath.temperature)
    iszero(absw) && return zero_frequency_noise(bath.spectrum, temp)
    return spectral_density(bath.spectrum, absw) * coth_half(absw, temp)
end

function noise_spectrum(
        bath::BosonBath{O, S, T, CausalRWA},
        ω::Real,
    ) where {O, S <: AbstractSpectralDensity, T <: Real}
    w = Float64(ω)
    w < 0.0 && return 0.0
    temp = Float64(bath.temperature)
    iszero(w) && return zero_frequency_noise(bath.spectrum, temp)
    return spectral_density(bath.spectrum, w) * coth_half(w, temp)
end

function noise_spectrum(
        bath::BosonBath{O, S, T, WhiteNoiseMarkov},
        ::Real,
    ) where {O, S <: AbstractSpectralDensity, T <: Real}
    return 2.0 * real(damping_kernel(bath.spectrum, 0.0)) * Float64(bath.temperature)
end

function matsubara_kernel(bath::BosonBath, M::Int)
    temp = Float64(bath.temperature)
    temp > 0.0 ||
        throw(ArgumentError("matsubara_kernel requires positive bath temperature, got $temp"))
    return matsubara_kernel(bath.spectrum, M, inv(temp))
end
