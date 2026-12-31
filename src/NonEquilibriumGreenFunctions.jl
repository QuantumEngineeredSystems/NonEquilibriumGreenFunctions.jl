"""
    NonEquilibriumGreenFunctions

Expression-first non-equilibrium Green's functions and open-quantum-system solvers built on
`SecondQuantizedAlgebra` and `KeldyshContraction`.
"""
module NonEquilibriumGreenFunctions

using Reexport: @reexport
import SecondQuantizedAlgebra
@reexport using SecondQuantizedAlgebra

import SecondQuantizedAlgebra as SQA
import KeldyshContraction as KC
import ExactScalars
import Symbolics
import Latexify

using KeldyshContraction:
    self_energy,
    check_causality,
    check_fdt,
    check_kms,
    check_conservation,
    check_invariants
using LinearAlgebra:
    Diagonal,
    Hermitian,
    I,
    SingularException,
    SymTridiagonal,
    eigen,
    eigmin,
    eigvals,
    issuccess,
    lu,
    mul!,
    norm,
    svdvals,
    sylvester,
    tr
using OrdinaryDiffEqTsit5: ODEProblem, Tsit5, solve
using PrecompileTools: @compile_workload, @setup_workload
using QuadGK: quadgk

# Fermionic operator algebra
export FermionAlgebra,
    FERMION_DESTROY,
    FERMION_CREATE,
    FermionAlgebras,
    FermionSpace,
    FermionDestroy,
    FermionCreate,
    is_fermion_destroy,
    is_fermion_create

# Spectral densities and thermal kernels
export AbstractSpectralDensity,
    WideBand,
    LorentzianBand,
    OhmicDrude,
    UnderdampedMode,
    TabulatedSpectrum,
    DiscreteBath,
    spectral_density,
    damping_kernel,
    hybridization_retarded,
    pseudomodes,
    fermi_distribution,
    bose_distribution,
    coth_half,
    matsubara_kernel

# Reservoir types and policies
export AbstractBiasPolicy,
    StaticBias,
    StepBias,
    HarmonicBias,
    AbstractCouplingFrame,
    FullCoupling,
    CausalRWA,
    WhiteNoiseMarkov,
    AbstractReservoir,
    FermionLead,
    BosonBath,
    reservoir_name,
    coupling_operators,
    coupling_operator,
    spectrum,
    temperature,
    chemical_potential,
    coupling_frame,
    hybridization,
    noise_spectrum

# Green's-function types, methods, accessors, and invariants
export AbstractGreensMethod,
    AbstractGreensSolution,
    ExactQuadratic,
    CaldeiraLeggettExact,
    NambuKeldysh,
    FermionQuadraticGreens,
    CaldeiraLeggettGreens,
    NambuKeldyshGreens,
    TransientGreens,
    AbstractInitialState,
    PartitionFree,
    Partitioned,
    steady_state_greens,
    propagate_greens,
    retarded,
    advanced,
    lesser,
    greater,
    keldysh,
    self_energy,
    spectral_function,
    susceptibility,
    occupation,
    particle_current,
    energy_current,
    transmission,
    covariance,
    growth_rate,
    check_sum_rule,
    check_causality,
    check_fdt,
    check_kms,
    check_conservation,
    check_invariants

# Symbolic Zubarev Green's-function equations of motion
export AbstractClosureMethod,
    ExactClosure,
    Hartree,
    HubbardI,
    DecouplingRule,
    AbstractLesserClosure,
    EquilibriumKMS,
    NgAnsatz,
    LeadSelfEnergyTerm,
    GreensEquation,
    GreensEquations,
    HierarchyReport,
    EOMGreensSolution,
    greens_equations,
    close_equations,
    hierarchy_report

# Feshbach-Schur projection and nonlinear resolvent analysis
export AbstractEliminationOrder,
    ExactSchur,
    ReplicaFirst,
    SidebandFirst,
    AbstractPoleMethod,
    BranchNewton,
    FeshbachResolvent,
    CertifiedPoles,
    feshbach_resolvent,
    value_and_derivative,
    poles,
    certified_poles,
    residue,
    scattering_matrix

public evaluate_numeric_coeff,
    extract_quadratic_fermion_hamiltonian,
    extract_harmonic_frequency,
    extract_nambu_lindbladian

include("algebra/fermions.jl")
include("reservoirs/spectra.jl")
include("reservoirs/reservoirs.jl")
include("greens/types.jl")
include("greens/invariants.jl")
include("solvers/extraction.jl")
include("solvers/exact_quadratic.jl")
include("solvers/transient_quadratic.jl")
include("solvers/caldeira_leggett.jl")
include("solvers/nambu_keldysh.jl")
include("symbolic/eom_hierarchy.jl")
include("symbolic/eom_closures.jl")
include("symbolic/eom_solver.jl")
include("symbolic/eom_display.jl")
include("symbolic/feshbach.jl")

@setup_workload begin
    @compile_workload begin
        h = FermionSpace(:dot)
        c = FermionDestroy(h, :c)
        lead = FermionLead(:L, c, WideBand(0.5); temperature = 0.2, chemical_potential = 0.0)
        G = steady_state_greens(0.1 * c' * c, lead, ExactQuadratic())
        retarded(G, 0.0)
        lesser(G, 0.0)
        eqs = greens_equations(c, c', 0.1 * c' * c, lead)
        G_eom = steady_state_greens(eqs)
        retarded(G_eom, 0.0)
        P = feshbach_resolvent(ComplexF64[0.1 0.2; 0.2 1.0], [1])
        value_and_derivative(P, 0.0)
        retarded(P, 0.0)
    end
end

end
