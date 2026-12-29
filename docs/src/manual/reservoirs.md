# Reservoirs and spectral densities

```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

Physical baths and leads separate their spectral shape ([`AbstractSpectralDensity`](@ref))
from their thermodynamic state and operator coupling ([`FermionLead`](@ref),
[`BosonBath`](@ref)).

## Spectral densities

```@docs
AbstractSpectralDensity
WideBand
LorentzianBand
OhmicDrude
UnderdampedMode
TabulatedSpectrum
DiscreteBath
spectral_density
hybridization_retarded
damping_kernel
pseudomodes
matsubara_kernel
```

## Distributions and policies

```@docs
fermi_distribution
bose_distribution
coth_half
AbstractBiasPolicy
StaticBias
StepBias
HarmonicBias
AbstractCouplingFrame
FullCoupling
CausalRWA
WhiteNoiseMarkov
```

## Physical reservoirs

```@docs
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
