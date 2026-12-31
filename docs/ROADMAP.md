# NonEquilibriumGreenFunctions.jl Roadmap

We build in small, self-contained phases: establish a clean, type-stable core first, add package extensions once the core contracts are solid, and upstream reusable pieces (`FermionAlgebra` to `SecondQuantizedAlgebra.jl`, shared reservoir/verb protocols to `QuestBase.jl`, dissipative bath hooks to `PathIntegralMonteCarlo.jl`) one by one.

## Phase 1: Clean Base Core (Shipped)
Goal: A minimal, zero-extension, fully tested core with strict CI and quality gates (`Aqua`, `ExplicitImports`, `CheckConcreteStructs`, `JET`, `Runic`, `typos`).

- **Fermionic operator algebra (`src/algebra/fermions.jl`)**: `FermionAlgebra <: SecondQuantizedAlgebra.OpAlgebra`, `FermionSpace`, `FermionDestroy`, `FermionCreate` with exact anticommutation normal ordering, multi-site grading, `RotatingFrame` support, and LaTeX printing. Cleanly isolated for later upstreaming to `SecondQuantizedAlgebra.jl`.
- **Unified reservoir & spectral-density layer (`src/reservoirs/`)**:
  - `AbstractSpectralDensity`: `WideBand`, `LorentzianBand`, `OhmicDrude`, `UnderdampedMode`, `TabulatedSpectrum`, `DiscreteBath`.
  - Concrete bias & coupling-frame policies: `StaticBias`, `StepBias`, `HarmonicBias`; `FullCoupling`, `CausalRWA`, `WhiteNoiseMarkov`.
  - `AbstractReservoir`: `FermionLead`, `BosonBath`, plus `spectral_density`, `hybridization`, `damping_kernel`, `noise_spectrum`, `fermi_distribution`, `bose_distribution`, `pseudomodes`, `matsubara_kernel`.
- **Green's-function containers, accessors & physical invariants (`src/greens/`)**:
  - `AbstractGreensSolution` (subtyping `KeldyshContraction.AbstractSpectralModel`), `FermionQuadraticGreens`, `CaldeiraLeggettGreens`, `NambuKeldyshGreens`, `retarded`, `advanced`, `lesser`, `greater`, `keldysh`, `self_energy`, `spectral_function`, `susceptibility`, `occupation`, `particle_current`, `energy_current`, `transmission`.
  - Physical invariant verifiers extending `KeldyshContraction`: `check_causality`, `check_sum_rule`, `check_fdt`, `check_kms`, `check_conservation`.
- **Exact linear anchors (`src/solvers/`)**:
  - `steady_state_greens(H, leads, ExactQuadratic(); parameter)` (extracting single-particle $h$ directly from symbolic `SecondQuantizedAlgebra` Hamiltonians, computing Landauer/Meir-Wingreen currents, transmission, occupations, and spectral functions).
  - `steady_state_greens(H, bath, CaldeiraLeggettExact(); parameter)` (exact retarded susceptibility, FDT noise, `FullCoupling` vs `CausalRWA`, exact $\langle x^2 \rangle$ and $\langle p^2 \rangle$).
  - `steady_state_greens(L, NambuKeldysh(); parameter)` (quadratic bosonic `Lindbladian` retarded Nambu Green's function, Lyapunov covariance, stability growth rate).

## Phase 2: Symbolic Zubarev EOM & Generic `FeshbachResolvent` (Shipped)
- `greens_equations(A, B, H, reservoirs; order)`, `close_equations(eqs, method)`, `hierarchy_report(eqs)`, `Latexify` output, and exact linear lead elimination into retarded self-energies.
- `feshbach_resolvent(generator, kept; elimination = ReplicaFirst() | SidebandFirst() | ExactSchur())` with `value_and_derivative`, `retarded`, `poles`, `certified_poles`, `residue`, and Fisher-Lee `scattering_matrix`.

## Phase 3: Transients, Floquet-Keldysh, and Compiled 2PI Kadanoff-Baym
- `propagate_greens(H, leads, tspan, ExactQuadratic(); initial = PartitionFree() | Partitioned())` returning `TransientGreens`, with time-dependent parameters and biases for `WideBand` and `LorentzianBand` leads.
- `floquet_greens(G_periodic, leads, TienGordon() | FloquetKeldysh() | FloquetHartree())` and `pumped_charge(H_loop, leads, BrouwerPumping())`.
- `propagate_greens(H, reservoirs, tspan, KadanoffBaym(Σ_compiled, grid))` consuming `KeldyshContraction.compile(Σ, grid::ContourGrid)` directly.

- Bridge from `SecondQuantizedAlgebra` Hamiltonians to `KeldyshContraction` actions, so that one symbolic `H` drives both the quadratic and the diagrammatic solvers.

## Phase 4: Correlated Impurity Ladders
- Exact referees first: `ExactDiagonalization()` (using `DiscreteBath`) for fermionic impurities and `DrummondWallsExact()` for the driven-dissipative Kerr mode.
- `Hartree()`, `HubbardI()`, `KeldyshPT2()`, `Lacroix(; lesser = EquilibriumKMS() | NgAnsatz())`, `Lavagna(...)`, `KotliarRuckenstein()`, `GaussianRPA()`, and unified fermionic/bosonic `NCA()` / `OCA(; poles)`.
- Method-ladder registry (`ladder`, `compare_ladder`) benchmarking every rung against controlled referees.
- `check_friedel_sum_rule(G)` alongside the existing invariant verifiers.

## Phase 5: Package Extensions & Upstream Graduations
- Thin weak-dependency extensions (zero fake facades):
  - `NonEquilibriumGreenFunctionsHierarchicalEOMExt` (`to_heom_bath` with verified Lorentz/Drude-Lorentz normalizations).
  - `NonEquilibriumGreenFunctionsFloquetExpansionsExt` (`PeriodicGenerator` -> `floquet_greens` and `feshbach_resolvent`).
  - `NonEquilibriumGreenFunctionsHarmonicBalanceExt` (`linearize_fluctuations` from certified periodic orbits).
  - `NonEquilibriumGreenFunctionsPIMCExt` (`matsubara_kernel` -> `PathIntegralMonteCarlo.TabulatedInfluence`).
- Upstream graduations (one PR at a time):
  - Upstream `FermionAlgebra` / `FermionSpace` (+ Jordan-Wigner `to_numeric`) to `SecondQuantizedAlgebra.jl`.
  - Graduate shared open-system/verb traits (`AbstractReservoir`, `retarded`, `self_energy`, `check_*`) to `QuestBase.jl`.
  - Add `NoInfluence` / `TabulatedInfluence` + `QuarticTrap` to `PathIntegralMonteCarlo.jl`.
  - Companion `PerturbativeMasterEquations.jl` for `STCL` (2/4/6) and eigenbasis `Redfield`.
