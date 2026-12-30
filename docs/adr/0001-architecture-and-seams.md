# ADR 0001: Architecture, Dependencies, and Ecosystem Seams

## Context
Open-quantum-system calculations in `QuantumEngineeredSystems` span symbolic operator algebra (`SecondQuantizedAlgebra.jl`), perturbative Keldysh field theory (`KeldyshContraction.jl`), Floquet expansions (`FloquetExpansions.jl`), cumulant hierarchies (`QuantumCumulants.jl`), global nonlinear root finding (`HarmonicBalance.jl`, `HomotopyContinuation.jl`), exact Fock/HEOM solvers (`QuantumToolbox.jl`, `HierarchicalEOM.jl`), and imaginary-time Monte Carlo (`PathIntegralMonteCarlo.jl`).

## Decisions
1. **Single core package first, extensions later**: `NonEquilibriumGreenFunctions.jl` starts with zero package extensions and two direct symbolic dependencies: `SecondQuantizedAlgebra.jl` (`@reexport`, branch `feat/lib-exact-coefficients`) and `KeldyshContraction.jl` (`feat/api-coherence-invariants-display` until merged to `main`).
2. **Upstream-ready internal modules**: Fermionic operator algebra (`FermionAlgebra`, `FermionSpace`, `FermionDestroy`, `FermionCreate`) is implemented via `SecondQuantizedAlgebra.OpAlgebra` in `src/algebra/fermions.jl` so it can be upstreamed verbatim later without changing downstream code.
3. **Zero namespace collisions with `KeldyshContraction.jl`**: Shared verbs (`self_energy`, `check_causality`, `check_fdt`, `check_kms`, `check_conservation`) are imported from `KeldyshContraction` and extended on `NonEquilibriumGreenFunctions` types. Once shared across more packages, these abstract verbs graduate to `QuestBase.jl`.
4. **Mathematically honest verbs, concrete policy types, zero `Union{Nothing, T}`**: Every solver verb corresponds to a distinct mathematical object (`steady_state_greens`, `floquet_greens`, `propagate_greens`, `pumped_charge`, `linearize_fluctuations`, `greens_equations`, `feshbach_resolvent`). Optional choices are concrete policy structs (`FullCoupling()`, `CausalRWA()`, `WhiteNoiseMarkov()`).
5. **No fake facades over peer packages**: External referees (`QuantumToolbox.jl`, `HierarchicalEOM.jl`, `PathIntegralMonteCarlo.jl`) retain their native APIs and connect via focused lowering helpers (`to_numeric`, `to_heom_bath`, `matsubara_kernel`).
