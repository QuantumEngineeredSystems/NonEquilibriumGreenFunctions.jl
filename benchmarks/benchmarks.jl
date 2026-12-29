using BenchmarkTools: BenchmarkGroup, @benchmarkable
using NonEquilibriumGreenFunctions

const SUITE = BenchmarkGroup()

let
    h = FermionSpace(:dot)
    d = FermionDestroy(h, :d)
    @variables ε::Real
    H = ε * d' * d
    spec = LorentzianBand(0.25, 5.0)
    left = FermionLead(:left, d, spec; temperature = 0.1, chemical_potential = 0.2)
    right = FermionLead(:right, d, spec; temperature = 0.1, chemical_potential = -0.2)
    G = steady_state_greens(H, (left, right), ExactQuadratic(); parameter = Dict(ε => 0.1))

    SUITE["reservoirs"] = BenchmarkGroup()
    SUITE["reservoirs"]["hybridization_lorentzian"] = @benchmarkable hybridization($left, 0.3)
    SUITE["reservoirs"]["matsubara_kernel_64"] = @benchmarkable matsubara_kernel(
        $(OhmicDrude(0.2, 10.0)), 64, 5.0
    )

    SUITE["solvers"] = BenchmarkGroup()
    SUITE["solvers"]["exact_quadratic_retarded"] = @benchmarkable retarded($G, 0.3)
    SUITE["solvers"]["exact_quadratic_current"] = @benchmarkable particle_current($G, $left)

    h_osc = FockSpace(:osc)
    a = Destroy(h_osc, :a)
    @variables ω0::Real
    x = (a + a') / sqrt(2)
    bath = BosonBath(x, OhmicDrude(0.2, 10.0); temperature = 0.2, frame = FullCoupling())
    G_cl = steady_state_greens(ω0 * a' * a, bath, CaldeiraLeggettExact(); parameter = Dict(ω0 => 1.0))
    SUITE["solvers"]["caldeira_leggett_susceptibility"] = @benchmarkable susceptibility($G_cl, 0.7)
    SUITE["solvers"]["caldeira_leggett_covariance"] = @benchmarkable covariance($G_cl)
end
