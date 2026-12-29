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

    SUITE["symbolic"] = BenchmarkGroup()
    h_up = FermionSpace(:up)
    h_dn = FermionSpace(:dn)
    d_up = FermionDestroy(h_up, :d_up)
    d_dn = FermionDestroy(h_dn, :d_dn)
    @variables U::Real
    H_and = ε * (d_up' * d_up + d_dn' * d_dn) + U * d_up' * d_up * d_dn' * d_dn
    lead_and = FermionLead(:lead, (d_up, d_dn), WideBand(0.4); temperature = 0.1, chemical_potential = 0.0)
    eqs_hi = close_equations(greens_equations(d_up, d_up', H_and, lead_and; order = 2), HubbardI())
    G_hi = steady_state_greens(eqs_hi; parameter = Dict(ε => -0.8, U => 2.0), averages = Dict(d_dn' * d_dn => 0.4))
    SUITE["symbolic"]["hubbard_i_eom_derive_close"] = @benchmarkable close_equations(
        greens_equations($d_up, $(d_up'), $H_and, $lead_and; order = 2), HubbardI()
    )
    SUITE["symbolic"]["hubbard_i_retarded"] = @benchmarkable retarded($G_hi, 0.0)

    F_mat = ComplexF64[
        1.0 - 0.125im  0.15           0.18  0.0
        0.15           1.2 - 0.125im  0.0   0.16
        0.18           0.0            3.5   0.35
        0.0            0.16           0.35  4.0
    ]
    P_fb = feshbach_resolvent(F_mat, [1, 2]; elimination = ExactSchur())
    SUITE["symbolic"]["feshbach_value_and_derivative"] = @benchmarkable value_and_derivative($P_fb, 1.1 + 0.05im)
    SUITE["symbolic"]["feshbach_certified_poles"] = @benchmarkable certified_poles($P_fb, 1.1 - 0.1im, 0.6; n = 32)
end
