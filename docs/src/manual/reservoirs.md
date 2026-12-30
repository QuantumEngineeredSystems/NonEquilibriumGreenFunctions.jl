```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

# Reservoirs and spectral densities

A physical reservoir binds one or more system operators to a spectral density
([`AbstractSpectralDensity`](@ref)), a temperature, and either a chemical-potential bias policy
(for [`FermionLead`](@ref)) or a coupling frame (for [`BosonBath`](@ref)). For exact
definitions and sign conventions, see [Schwinger–Keldysh conventions](@ref keldysh-conventions).

## Choosing a spectral density

| Type | Physical regime | Retarded / damping kernel | Extras |
| :-- | :-- | :-- | :-- |
| [`WideBand`](@ref) | Flat Markovian metallic lead | Constant `-i γ / 2` | Zero memory time |
| [`LorentzianBand`](@ref) | Finite-bandwidth fermionic lead | Analytic single pole | Exact [`pseudomodes`](@ref) |
| [`OhmicDrude`](@ref) | Overdamped Ohmic bosonic bath | Analytic Drude–Lorentz | Exact [`matsubara_kernel`](@ref) |
| [`UnderdampedMode`](@ref) | Structured cavity or damped phonon | Analytic two-pole | Exact [`matsubara_kernel`](@ref) |
| [`TabulatedSpectrum`](@ref) | Numerical or self-consistent bath | Hilbert-transformed grid | Works for leads and baths |
| [`DiscreteBath`](@ref) | Finite star-bath modes | Sum of Lorentzian poles | Exact finite-bath discretization |

Compare the frequency profiles and Euclidean [`matsubara_kernel`](@ref) decay of an
[`OhmicDrude`](@ref) bath and an [`UnderdampedMode`](@ref) bath:

```@example reservoirs
using CairoMakie
using NonEquilibriumGreenFunctions

od = OhmicDrude(0.4, 4.0)
um = UnderdampedMode(0.6, 1.8, 0.5)

ωs = range(0.0, 6.0; length = 250)
β = 5.0
M = 32
τs = [(j - 1) * β / M for j in 1:M]

fig = Figure(; size = (780, 300))
ax1 = Axis(fig[1, 1]; xlabel = "ω", ylabel = "J(ω)", title = "Bosonic spectral densities")
lines!(ax1, ωs, [spectral_density(od, ω) for ω in ωs]; color = "#4063D8", linewidth = 2.2, label = "Ohmic–Drude")
lines!(ax1, ωs, [spectral_density(um, ω) for ω in ωs]; color = "#CB3C33", linewidth = 2.2, label = "Underdamped")
axislegend(ax1; position = :rb, framevisible = false)

ax2 = Axis(fig[1, 2]; xlabel = "Euclidean time τ", ylabel = "K(τ)", title = "Matsubara influence kernel (β = 5)")
scatterlines!(ax2, τs, matsubara_kernel(od, M, β); color = "#4063D8", markersize = 5, label = "Ohmic–Drude")
scatterlines!(ax2, τs, matsubara_kernel(um, M, β); color = "#CB3C33", markersize = 5, label = "Underdamped")
axislegend(ax2; position = :ct, framevisible = false)
fig
```

```@docs
AbstractSpectralDensity
WideBand
LorentzianBand
OhmicDrude
UnderdampedMode
TabulatedSpectrum
DiscreteBath
spectral_density
damping_kernel
hybridization_retarded
pseudomodes
fermi_distribution
bose_distribution
coth_half
matsubara_kernel
```

## Bias policies, coupling frames, and reservoirs

Bias policies ([`StaticBias`](@ref), [`StepBias`](@ref), [`HarmonicBias`](@ref)) describe
time-constant or driven lead chemical potentials. For bosonic baths, the coupling frame policy
makes the operator-to-kernel convention explicit rather than guessing from symbolic terms:

- [`FullCoupling`](@ref): full position coupling ``\lambda x`` with quantum FDT noise and exact ``f``-sum rule.
- [`CausalRWA`](@ref): one-sided UHP-analytic rotating-wave coupling accepting Hermitian quadratures or ``\lambda a``.
- [`WhiteNoiseMarkov`](@ref): frequency-independent damping ``\gamma_0 = \operatorname{Re}\tilde{\gamma}(0)`` with classical white noise ``2 \gamma_0 T``.

```@example reservoirs
h_dot = FermionSpace(:dot)
d = FermionDestroy(h_dot, :d)
lead = FermionLead(:left, d, LorentzianBand(0.5, 3.0); temperature = 0.2, chemical_potential = 0.1)
hybridization(lead, 0.5)
```

```@docs
AbstractBiasPolicy
StaticBias
StepBias
HarmonicBias
AbstractCouplingFrame
FullCoupling
CausalRWA
WhiteNoiseMarkov
AbstractReservoir
FermionLead
BosonBath
reservoir_name
coupling_operators
coupling_operator
spectrum
temperature
chemical_potential
coupling_frame
hybridization
noise_spectrum
```
