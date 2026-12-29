# NonEquilibriumGreenFunctions.jl

Expression-first non-equilibrium Green's functions and open-quantum-system solvers for Julia.

`NonEquilibriumGreenFunctions.jl` builds directly on `SecondQuantizedAlgebra.jl` (re-exported) and `KeldyshContraction.jl`. Write a microscopic Hamiltonian or Lindbladian once, attach physical fermionic leads or colored bosonic baths, and compute Green's functions, spectra, currents, and susceptibilities across exact and approximate methods.

## Architecture & Roadmap

See [docs/ROADMAP.md](docs/ROADMAP.md) and [docs/adr/0001-architecture-and-seams.md](docs/adr/0001-architecture-and-seams.md) for the phased build plan and ecosystem seams (`SecondQuantizedAlgebra.jl`, `KeldyshContraction.jl`, `FloquetExpansions.jl`, `QuantumCumulants.jl`, `HarmonicBalance.jl`, `HomotopyContinuation.jl`, `QuantumToolbox.jl`, `HierarchicalEOM.jl`, and `PathIntegralMonteCarlo.jl`).

## Development

```bash
make deps
make test
make quality
make format
```
