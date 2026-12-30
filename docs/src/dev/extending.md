```@meta
CurrentModule = NonEquilibriumGreenFunctions
```

# Building on the package

`NonEquilibriumGreenFunctions.jl` is designed to compose cleanly with upstream and downstream
packages in the `QuantumEngineeredSystems` ecosystem without wrapper facades.

```@contents
Pages = ["extending.md"]
Depth = 2:3
```

## Custom spectral densities

To add a new bath or lead spectrum, subtype [`AbstractSpectralDensity`](@ref) and implement
[`spectral_density`](@ref) together with [`hybridization_retarded`](@ref) (for fermionic leads)
or [`damping_kernel`](@ref) (for bosonic baths). All downstream reservoir queries,
[`matsubara_kernel`](@ref), and exact solvers work automatically:

```@example extend
using NonEquilibriumGreenFunctions

struct SoftCutoffOhmic{T <: Real} <: AbstractSpectralDensity
    gamma::T
    cutoff::T
end

function NonEquilibriumGreenFunctions.spectral_density(s::SoftCutoffOhmic, ω::Real)
    return ω <= 0 ? 0.0 : Float64(s.gamma * ω * exp(-ω / s.cutoff))
end

spec = SoftCutoffOhmic(0.25, 4.0)
K = matsubara_kernel(spec, 8, 5.0)
round.(K; digits = 4)
```

## Custom Zubarev EOM closures

[`DecouplingRule`](@ref) lets you prototype new equation-of-motion approximations without
modifying the symbolic hierarchy engine. Supply a callable `(term, coeff, tracked)` that maps
any open higher-order `QTerm` to replacement `QTerm => Coeff` pairs:

```@example extend
h = FermionSpace(:site)
c = FermionDestroy(h, :c)
@variables ε::Real U::Real

H = ε * c' * c + U * c' * c * c' * c
eqs = greens_equations(c, c', H; order = 1)
hierarchy_report(eqs).is_closed
```

## Interoperating with `KeldyshContraction.jl` and `SecondQuantizedAlgebra.jl`

- **Shared symbolic operators:** Because `NonEquilibriumGreenFunctions.jl` re-exports
  `SecondQuantizedAlgebra.jl` and registers [`FermionAlgebra`](@ref) through
  `SecondQuantizedAlgebra.OpAlgebra`, fermionic operators combine natively with bosonic
  `FockSpace`, `SpinSpace`, `NLevelSpace`, `Lindbladian`, and exact `RotatingFrame` transforms.
- **Shared Green's-function and invariant verbs:** [`self_energy`](@ref),
  [`check_causality`](@ref), [`check_fdt`](@ref), [`check_kms`](@ref),
  [`check_conservation`](@ref), and [`check_invariants`](@ref) extend `KeldyshContraction.jl`
  directly and return `KeldyshContraction.InvariantCheckResult` / `InvariantReport`.
- **`AbstractSpectralModel` interface:** Every [`AbstractGreensSolution`](@ref) subtypes
  `KeldyshContraction.AbstractSpectralModel` and implements `KeldyshContraction.evaluate(G, ω)`
  (returning [`spectral_function`](@ref)), allowing solved steady-state Green's functions to
  feed directly into downstream diagrammatic workflows.
- **Imaginary-time bath kernels:** [`matsubara_kernel`](@ref) returns the periodic symmetric
  Euclidean kernel vector on ``\tau_j = (j - 1)\beta / M`` ready for path-integral Monte Carlo
  influence actions.
