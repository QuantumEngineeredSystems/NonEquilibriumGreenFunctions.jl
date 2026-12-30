<p align="center">
  <img src="docs/src/assets/logo.svg" alt="NonEquilibriumGreenFunctions.jl logo" width="160"/>
</p>

# NonEquilibriumGreenFunctions.jl

[![Docs Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://quantumengineeredsystems.github.io/NonEquilibriumGreenFunctions.jl/dev/)
[![CI](https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/actions/workflows/CI.yml)
[![Quality](https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/actions/workflows/Quality.yml/badge.svg?branch=main)](https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/actions/workflows/Quality.yml)
[![Benchmarks](https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl/actions/workflows/BenchmarkTracking.yml/badge.svg?branch=main)](https://quantumengineeredsystems.github.io/NonEquilibriumGreenFunctions.jl/benchmarks/)
[![Code Style: Runic](https://img.shields.io/badge/code%20style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)
[![JET](https://img.shields.io/badge/tested%20with-JET.jl-233f9a)](https://github.com/aviatesk/JET.jl)

**NonEquilibriumGreenFunctions.jl** is an expression-first Julia package for non-equilibrium Green's functions in open quantum systems. Built directly on [SecondQuantizedAlgebra.jl](https://github.com/qojulia/SecondQuantizedAlgebra.jl) (re-exported) and [KeldyshContraction.jl](https://github.com/oameye/KeldyshContraction.jl), it lets you write a microscopic Hamiltonian or `Lindbladian` once, attach physical fermionic leads or colored bosonic baths, derive and close symbolic Zubarev equations of motion, project non-Hermitian generators via Feshbach–Schur resolvents, and verify every solution against shared physical invariants.

## Installation

Requires Julia `>= 1.13`. During pre-release development, add directly from GitHub:

```julia-repl
pkg> add https://github.com/QuantumEngineeredSystems/NonEquilibriumGreenFunctions.jl
```

## Quick start

### Biased fermionic transport (`ExactQuadratic`)

```julia
using NonEquilibriumGreenFunctions

h = FermionSpace(:dot)
d = FermionDestroy(h, :d)
@variables ε::Real

H = ε * d' * d
spec = LorentzianBand(0.25, 4.0)
left = FermionLead(:left, d, spec; temperature = 0.1, chemical_potential = 0.35)
right = FermionLead(:right, d, spec; temperature = 0.1, chemical_potential = -0.35)

G = steady_state_greens(H, (left, right), ExactQuadratic(); parameter = Dict(ε => 0.1))
particle_current(G, left)      # Meir-Wingreen current entering from left lead
check_invariants(G)            # causality, spectral sum rule, current conservation
```

### Colored bosonic bath (`CaldeiraLeggettExact`)

```julia
hp = PhaseSpace(:osc)
x, p = Position(hp, :x), Momentum(hp, :p)
H_osc = 0.5 * p^2 + 0.5 * 1.2^2 * x^2

bath = BosonBath(x, OhmicDrude(0.35, 3.5); temperature = 0.3, frame = FullCoupling())
G_cl = steady_state_greens(H_osc, bath, CaldeiraLeggettExact())

susceptibility(G_cl, 1.0)      # exact retarded position susceptibility
covariance(G_cl)               # (x2 = ..., p2 = ...)
matsubara_kernel(bath, 32)     # periodic Euclidean kernel on τ_j = (j - 1) β / M
check_invariants(G_cl)         # causality, f-sum rule, FDT, KMS
```

### Symbolic Zubarev EOM (`Hartree`, `HubbardI`)

```julia
h_up, h_dn = FermionSpace(:up), FermionSpace(:dn)
d_up, d_dn = FermionDestroy(h_up, :d_up), FermionDestroy(h_dn, :d_dn)
@variables U::Real

H_and = ε * (d_up' * d_up + d_dn' * d_dn) + U * d_up' * d_up * d_dn' * d_dn
lead = FermionLead(:lead, (d_up, d_dn), WideBand(0.4); temperature = 0.1, chemical_potential = 0.0)

eqs_open = greens_equations(d_up, d_up', H_and, lead; order = 2)
eqs_hi = close_equations(eqs_open, HubbardI())
G_hi = steady_state_greens(
    eqs_hi;
    parameter = Dict(ε => -0.8, U => 2.0),
    averages = Dict(d_dn' * d_dn => 0.4),
)
check_sum_rule(G_hi)
```

### Generic Feshbach–Schur resolvent projection

```julia
γ_port = [0.25, 0.25]
F = ComplexF64[
    1.0 - 0.5im * γ_port[1]  0.15                     0.18  0.0
    0.15                     1.2 - 0.5im * γ_port[2]  0.0   0.16
    0.18                     0.0                      3.5   0.35
    0.0                      0.16                     0.35  4.0
]

P = feshbach_resolvent(F, [1, 2]; elimination = ReplicaFirst(), mediator = [3])
cert = certified_poles(P, 1.1 - 0.1im, 0.6; n = 64)   # Delves-Lyness certified poles
Z = residue(P, cert.poles[1])                         # biorthogonal spectral residue
S = scattering_matrix(P, 1.1, γ_port)                 # unitary Fisher-Lee scattering matrix
```

## Highlights

- **Fermionic operator algebra:** `FermionAlgebra`, `FermionSpace`, `FermionDestroy`, and `FermionCreate` built on `SecondQuantizedAlgebra.OpAlgebra`, combining natively with bosonic modes, spins, `Lindbladian`s, and exact `RotatingFrame` transforms.
- **Unified physical reservoirs:** `WideBand`, `LorentzianBand`, `OhmicDrude`, `UnderdampedMode`, `TabulatedSpectrum`, and `DiscreteBath` paired with `FermionLead` and `BosonBath`, explicit bias policies (`StaticBias`, `StepBias`, `HarmonicBias`), coupling frames (`FullCoupling`, `CausalRWA`, `WhiteNoiseMarkov`), `pseudomodes`, and `matsubara_kernel`.
- **Exact steady-state anchors & 0 B scalar hot paths:** `ExactQuadratic()`, `CaldeiraLeggettExact()`, and `NambuKeldysh()` with tuple-specialized lead loops and zero-allocation scalar / 1-orbital / 1-mode evaluators.
- **Symbolic Zubarev EOM:** Exact single-operator lead elimination (particle and hole channels), `ExactClosure()`, `Hartree()`, `HubbardI()` (with 5-operator cumulant subtraction), custom `DecouplingRule`, `Latexify` output, and numeric lowering via `EquilibriumKMS()` or `NgAnsatz()`.
- **Feshbach–Schur resolvents:** `ExactSchur()`, `ReplicaFirst()`, and `SidebandFirst()` projections for dense matrices, quadratic `SecondQuantizedAlgebra` Hamiltonians, and bosonic `Lindbladian`s, with exact `value_and_derivative`, `BranchNewton` poles, Delves–Lyness `certified_poles`, rank-$m$ biorthogonal `residue`, and Fisher–Lee `scattering_matrix`.
- **Shared invariants:** Extends `KeldyshContraction.jl` directly (`self_energy`, `evaluate`, `check_causality`, `check_fdt`, `check_kms`, `check_conservation`, `check_invariants`) plus `check_sum_rule`.

## Documentation & development

- [**Manual, Theory & Worked Examples**](https://quantumengineeredsystems.github.io/NonEquilibriumGreenFunctions.jl/dev/)
- [**Roadmap**](docs/ROADMAP.md) & [**Architecture ADR 0001**](docs/adr/0001-architecture-and-seams.md)

```bash
make deps
make test
make quality
make docs
make format
```
