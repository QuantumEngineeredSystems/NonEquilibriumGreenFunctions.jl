# # Symbolic EOM and Feshbach–Schur resolvent projection
#
# This example demonstrates two symbolic and resolvent workflows in
# `NonEquilibriumGreenFunctions.jl`:
#
# 1. Deriving and closing the Zubarev equation-of-motion hierarchy for the
#    single-impurity Anderson model under [`Hartree`](@ref) and [`HubbardI`](@ref)
#    closures, then verifying causality and the spectral sum rule.
# 2. Constructing a [`FeshbachResolvent`](@ref) for a four-mode non-Hermitian
#    coupled resonator system, certifying nonlinear poles via the Delves–Lyness
#    argument principle, and checking unitarity of the Fisher–Lee scattering matrix.

using LinearAlgebra: I, norm, tr
using NonEquilibriumGreenFunctions

# ## 1. Anderson impurity model: Hartree–Fock and Hubbard-I EOM

h_up = FermionSpace(:up)
h_dn = FermionSpace(:dn)
d_up = FermionDestroy(h_up, :d_up)
d_dn = FermionDestroy(h_dn, :d_dn)

@variables ε::Real U::Real
H_anderson = ε * (d_up' * d_up + d_dn' * d_dn) + U * d_up' * d_up * d_dn' * d_dn

lead = FermionLead(
    :lead,
    (d_up, d_dn),
    WideBand(0.4);
    temperature = 0.1,
    chemical_potential = 0.0,
)

# Expand the exact Zubarev hierarchy to order 2 and inspect its report.
# The composite operator `d_dn' * d_dn * d_up` couples to the lead, so the hierarchy
# remains open (`unclosed_bath_terms`) until an explicit closure is applied.
eqs_open = greens_equations(d_up, d_up', H_anderson, lead; order = 2)
rep_open = hierarchy_report(eqs_open)
println(
    "Order-2 Anderson hierarchy: equations = ",
    rep_open.n_equations,
    ", closed = ",
    rep_open.is_closed,
    ", unclosed bath terms = ",
    rep_open.n_unclosed_bath_terms,
)

# Close with Hartree-Fock decoupling (truncates to 1-operator equations) and Hubbard-I.
eqs_hf = close_equations(eqs_open, Hartree())
eqs_hi = close_equations(eqs_open, HubbardI())

params = Dict(ε => -0.8, U => 2.0)
avgs = Dict(d_dn' * d_dn => 0.4)

G_hf = steady_state_greens(eqs_hf; parameter = params, averages = avgs)
G_hi = steady_state_greens(eqs_hi; parameter = params, averages = avgs)

println("Hartree-Fock A(0.0) = ", round(spectral_function(G_hf, 0.0); digits = 4))
println("Hubbard-I    A(-0.8) = ", round(spectral_function(G_hi, -0.8); digits = 4))
println("Hubbard-I    A(+1.2) = ", round(spectral_function(G_hi, 1.2); digits = 4))
println("Hubbard-I causality  = ", check_causality(G_hi).passed)
println("Hubbard-I sum rule   = ", check_sum_rule(G_hi).passed)

# ## 2. Generic Feshbach–Schur resolvent projection

# Build a 4-mode non-Hermitian system with 2 kept port modes and 2 eliminated modes.
γ_port = [0.25, 0.25]
F_lossless_ports = ComplexF64[
    1.0 - 0.5im * γ_port[1]  0.15                     0.18  0.0
    0.15                     1.2 - 0.5im * γ_port[2]  0.0   0.16
    0.18                     0.0                      3.5   0.35
    0.0                      0.16                     0.35  4.0
]

P_exact = feshbach_resolvent(F_lossless_ports, [1, 2]; elimination = ExactSchur())
P_rep = feshbach_resolvent(
    F_lossless_ports, [1, 2]; elimination = ReplicaFirst(), mediator = [3]
)
P_side = feshbach_resolvent(
    F_lossless_ports, [1, 2]; elimination = SidebandFirst(), mediator = [3]
)

# All three elimination orders satisfy the Schur quotient theorem identically.
ε_probe = 1.1 + 0.05im
vd_exact = value_and_derivative(P_exact, ε_probe)
vd_rep = value_and_derivative(P_rep, ε_probe)
vd_side = value_and_derivative(P_side, ε_probe)
println("Quotient residual (ReplicaFirst):  ", norm(vd_exact.value - vd_rep.value))
println("Quotient residual (SidebandFirst): ", norm(vd_exact.value - vd_side.value))

# Locate and certify the two dressed poles near the bare port band.
cert = certified_poles(P_exact, 1.1 - 0.1im, 0.6; n = 64)
println("Certified poles count = ", cert.count, ", certified = ", cert.certified)
for λ in cert.poles
    Z = residue(P_exact, λ)
    println("  pole = ", round(λ; digits = 5), ", tr(residue) = ", round(tr(Z); digits = 5))
end

# Verify Fisher–Lee scattering unitarity when port radiation is the only loss channel.
S = scattering_matrix(P_exact, 1.1, γ_port)
println("Scattering unitarity residual ||S'S - I|| = ", norm(S' * S - I))
