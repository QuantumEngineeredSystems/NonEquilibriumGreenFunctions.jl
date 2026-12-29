# # Resonant level and Caldeira–Leggett bath
#
# This worked example shows the expression-first workflow of
# `NonEquilibriumGreenFunctions.jl` on two exact Phase 1 anchors: a biased
# fermionic resonant level coupled to two Lorentzian leads and a harmonic
# oscillator coupled to an Ohmic–Drude bosonic bath.

using NonEquilibriumGreenFunctions

# ## Biased fermionic resonant level
#
# Define a single spinless fermionic level symbolically using `FermionSpace`
# and couple it to two finite-bandwidth Lorentzian leads at opposite bias.

h_dot = FermionSpace(:dot)
@qnumbers d::FermionDestroy(h_dot)
@variables ε::Real

H_dot = ε * d' * d
spec_lead = LorentzianBand(0.25, 5.0)
left = FermionLead(:left, d, spec_lead; temperature = 0.1, chemical_potential = 0.2)
right = FermionLead(:right, d, spec_lead; temperature = 0.1, chemical_potential = -0.2)

G_dot = steady_state_greens(H_dot, (left, right), ExactQuadratic(); parameter = Dict(ε => 0.1))

I_left = particle_current(G_dot, left)
I_right = particle_current(G_dot, right)
(; I_left, I_right, conservation = check_conservation(G_dot), causality = check_causality(G_dot))

# ## Caldeira–Leggett oscillator in an Ohmic–Drude bath
#
# Define a single harmonic oscillator and couple its position quadrature to an
# Ohmic–Drude bath with full counter-rotating coupling.

h_osc = FockSpace(:osc)
@qnumbers a::Destroy(h_osc)
@variables ω0::Real

x_op = (a + a') / sqrt(2)
bath = BosonBath(x_op, OhmicDrude(0.2, 10.0); temperature = 0.2, frame = FullCoupling())
G_osc = steady_state_greens(ω0 * a' * a, bath, CaldeiraLeggettExact(); parameter = Dict(ω0 => 1.0))

moments = covariance(G_osc)
(; moments, fdt = check_fdt(G_osc), causality = check_causality(G_osc))
