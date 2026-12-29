# Allocation gate on hot scalar spectral, thermal, and single-mode Green's-function evaluators.

using Test
using NonEquilibriumGreenFunctions

function warmed_allocs(f::F) where {F}
    f()
    f()
    return @allocated f()
end

@testset "Hot-path scalar allocations" begin
    wb = WideBand(0.5)
    lb = LorentzianBand(0.5, 2.0; center = 0.1)
    od = OhmicDrude(0.3, 5.0)
    um = UnderdampedMode(0.4, 1.5, 0.2)

    for s in (wb, lb, od, um)
        @test warmed_allocs(() -> spectral_density(s, 0.7)) == 0
    end
    for s in (wb, lb)
        @test warmed_allocs(() -> hybridization_retarded(s, 0.7)) == 0
    end
    for s in (od, um)
        @test warmed_allocs(() -> damping_kernel(s, 0.7)) == 0
    end

    @test warmed_allocs(() -> fermi_distribution(0.4, 0.1, 0.25)) == 0
    @test warmed_allocs(() -> bose_distribution(0.4, 0.25)) == 0
    @test warmed_allocs(() -> coth_half(0.4, 0.25)) == 0

    h_fermion = FermionSpace(:dot)
    c = FermionDestroy(h_fermion, :c)
    lead = FermionLead(:L, c, lb; temperature = 0.2, chemical_potential = 0.1)
    @test warmed_allocs(() -> hybridization(lead, 0.3)) == 0
    @test warmed_allocs(() -> chemical_potential(lead, 0.3)) == 0

    h_boson = FockSpace(:osc)
    a = Destroy(h_boson, :a)
    q = (a + a') / sqrt(2)
    bath = BosonBath(q, od; temperature = 0.3, frame = FullCoupling())
    G_cl = steady_state_greens(1.2 * a' * a, bath, CaldeiraLeggettExact())

    @test warmed_allocs(() -> noise_spectrum(bath, 0.8)) == 0
    @test warmed_allocs(() -> susceptibility(G_cl, 0.8)) == 0
    @test warmed_allocs(() -> retarded(G_cl, 0.8)) == 0
    @test warmed_allocs(() -> advanced(G_cl, 0.8)) == 0
    @test warmed_allocs(() -> lesser(G_cl, 0.8)) == 0
    @test warmed_allocs(() -> greater(G_cl, 0.8)) == 0
    @test warmed_allocs(() -> keldysh(G_cl, 0.8)) == 0
    @test warmed_allocs(() -> spectral_function(G_cl, 0.8)) == 0
end
