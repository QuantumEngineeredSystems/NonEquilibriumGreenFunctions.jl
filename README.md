# NonEquilibriumGreenFunctions.jl

Expression-first non-equilibrium Green's functions and open-quantum-system solvers for Julia.

`NonEquilibriumGreenFunctions.jl` builds directly on `SecondQuantizedAlgebra.jl` (re-exported) and `KeldyshContraction.jl`. Write a microscopic Hamiltonian or Lindbladian once, attach physical fermionic leads or colored bosonic baths, derive and close symbolic Zubarev Green's-function equations of motion, project non-Hermitian generators with `feshbach_resolvent`, and evaluate exact and approximate Green's functions verified by shared physical invariants.

## Architecture & Roadmap

See [docs/ROADMAP.md](docs/ROADMAP.md) and [docs/adr/0001-architecture-and-seams.md](docs/adr/0001-architecture-and-seams.md) for the phased build plan and ecosystem seams (`SecondQuantizedAlgebra.jl`, `KeldyshContraction.jl`, `FloquetExpansions.jl`, `QuantumCumulants.jl`, `HarmonicBalance.jl`, `HomotopyContinuation.jl`, `QuantumToolbox.jl`, `HierarchicalEOM.jl`, and `PathIntegralMonteCarlo.jl`).

## Development

```bash
make deps
make test
make quality
make format
```
