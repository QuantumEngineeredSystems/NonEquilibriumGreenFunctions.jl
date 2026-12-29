# First-use workload for the TTFX pull-request check (`julia-actions/julia-ttfx-check`).
using NonEquilibriumGreenFunctions

let
    h = FermionSpace(:dot)
    d = FermionDestroy(h, :d)
    @variables ε::Real
    H = ε * d' * d
    spec = LorentzianBand(0.25, 5.0)
    left = FermionLead(:left, d, spec; temperature = 0.1, chemical_potential = 0.2)
    right = FermionLead(:right, d, spec; temperature = 0.1, chemical_potential = -0.2)
    G = steady_state_greens(H, (left, right), ExactQuadratic(); parameter = Dict(ε => 0.0))
    retarded(G, 0.0)
    particle_current(G, left)
    check_conservation(G)

    h_osc = FockSpace(:osc)
    a = Destroy(h_osc, :a)
    @variables ω0::Real
    x = (a + a') / sqrt(2)
    bath = BosonBath(x, OhmicDrude(0.2, 10.0); temperature = 0.2, frame = FullCoupling())
    G_cl = steady_state_greens(ω0 * a' * a, bath, CaldeiraLeggettExact(); parameter = Dict(ω0 => 1.0))
    susceptibility(G_cl, 0.5)
    check_fdt(G_cl)

    eqs = greens_equations(d, d', H, (left, right); order = 1)
    G_eom = steady_state_greens(eqs; parameter = Dict(ε => 0.0))
    retarded(G_eom, 0.0)

    F_mat = ComplexF64[1.0 - 0.1im 0.2; 0.2 3.0 - 0.2im]
    P = feshbach_resolvent(F_mat, [1])
    value_and_derivative(P, 1.0)
    poles(P)
end
