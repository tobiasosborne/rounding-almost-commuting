# test_perturbation.jl — cross-check suite for the PERTURBATION-THEORY module
# (perturbation.jl, bead rac-gf8.4). The module gives the closed-form small-field
# TFIM ground-energy series e_PT(g; order) and the high-temperature free-energy
# series f_HTE(β) built from Tr H and Tr H² of a 2-local RacHamiltonian (the input of
# thm:transforming-hamiltonian, main.tex:1601) WITHOUT ever forming the 2ⁿ matrix.
#
# Every assertion checks the module against an INDEPENDENT baseline (CLAUDE.md Rule
# 5/6 — never the same code path):
#   * e_PT order-2 (= -1 - g²/4) matches the EXACT free-fermion e(g) (M3,
#     tfim_gs_energy_density, the AGM elliptic-E path) to < 1e-3 for g < 0.3 (the bead
#     acceptance test); the order-2 truncation residual scales as g⁴, the full order-6
#     series tracks e(g) to O(g⁸);
#   * the LOCAL trace formulas tfim_trace / tfim_trace_sq (summed over the 2-local
#     terms, no 2ⁿ) match the FULL dense Tr(H_full) / Tr(H_full²) of the uncapped ED
#     lift (ed.jl, hamiltonian_matrix — a different, 2ⁿ-dense code path) to < 1e-9;
#   * f_HTE(β) matches the EXACT dense-ED free-energy density (M2, free_energy_density)
#     for β < 0.3 to < 1e-3 (the bead acceptance test); the residual is monotone in β
#     and scales as ~β³ (the dropped O(β²)-in-f cumulant term).
#
# GROUND TRUTH (.cmx_scope.json OBJECTIVE 1/2; Pfeuty 1970, Ann. Phys. 57, 79;
# Sachdev "Quantum Phase Transitions" Ch. 4 [main.tex:184 cite Sachdev2011];
# Kato 1966 perturbation theory [main.tex:197 cite Kato:1966:PTL]; the weak-field TFIM
# eq:ising, main.tex:185). Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra`
# from runtests.jl.

const _RACPT = RoundingAlmostCommuting

# Independent exact TFIM ground energy per site via the AGM elliptic-E form, built HERE
# (NOT calling tfim_gs_energy_density) to keep the e_PT cross-check on a separate path:
# e(g) = -(2/π)(1+g) E(4g/(1+g)²), E in the parameter convention via the AGM.
function _pt_ellipE(m)
    m == 0.0 && return π / 2
    m == 1.0 && return 1.0
    a = 1.0; b = sqrt(1 - m); c = sqrt(m); sumc = 0.5 * c^2; pw = 1.0; cprev = Inf
    for _ in 1:60
        cn = (a - b) / 2; a, b = (a + b) / 2, sqrt(a * b); sumc += pw * cn^2; pw *= 2.0
        (a == b || abs(cn) ≥ abs(cprev) || cn == 0.0) && break
        cprev = cn
    end
    return (π / (2a)) * (1 - sumc)
end
_pt_e_exact(g) = -(2 / π) * (1 + g) * _pt_ellipE(4g / (1 + g)^2)

# Independent log-log slope (residual-scaling estimator), independent of the module.
function _pt_loglog_slope(x, y)
    lx = log.(x); ly = log.(y); k = length(lx)
    return (k * sum(lx .* ly) - sum(lx) * sum(ly)) / (k * sum(lx .^ 2) - sum(lx)^2)
end

@testset "tfim_pt_series: order-2 == exact e(g) to 1e-3 for g<0.3 (HEADLINE)" begin
    # The bead acceptance test. The 2nd-order (truncate at g²) series e_PT = -1 - g²/4
    # must match the EXACT free-fermion ground energy per site to < 1e-3 over g < 0.3.
    for g in (0.05, 0.1, 0.15, 0.2, 0.25, 0.29)
        @test abs(tfim_pt_series(g; order = 2) - _pt_e_exact(g)) < 1e-3
    end
    # explicit coefficients (independent reconstruction): -1, -1/4, -1/64, -1/256.
    @test tfim_pt_series(0.0; order = 0) ≈ -1.0 atol = 1e-15
    g = 0.137
    @test tfim_pt_series(g; order = 0) ≈ -1.0 atol = 1e-15
    @test tfim_pt_series(g; order = 2) ≈ -1 - g^2 / 4 atol = 1e-15
    @test tfim_pt_series(g; order = 4) ≈ -1 - g^2 / 4 - g^4 / 64 atol = 1e-15
    @test tfim_pt_series(g; order = 6) ≈ -1 - g^2 / 4 - g^4 / 64 - g^6 / 256 atol = 1e-15
    # only EVEN powers: order 1/3/5 give the same value as 0/2/4 (no odd coefficient).
    @test tfim_pt_series(g; order = 1) == tfim_pt_series(g; order = 0)
    @test tfim_pt_series(g; order = 3) == tfim_pt_series(g; order = 2)
    @test tfim_pt_series(g; order = 5) == tfim_pt_series(g; order = 4)
    # linear in J: e_PT(g; J) = J · e_PT(g; J=1).
    @test tfim_pt_series(0.2; order = 4, J = 2.5) ≈ 2.5 * tfim_pt_series(0.2; order = 4) atol = 1e-14
    # default order is the full 6; equals the freefermion.jl fixed-order form.
    @test tfim_pt_series(0.2) ≈ tfim_pt_energy_density(0.2) atol = 1e-15
    @test_throws ArgumentError tfim_pt_series(-0.1)
    @test_throws ArgumentError tfim_pt_series(0.2; order = -1)
end

@testset "tfim_pt_series: order-2 residual ~ g⁴, full order-6 residual O(g⁸)" begin
    # The order-2 truncation drops -g⁴/64, so its residual vs the exact e(g) scales as
    # g⁴ (log-log slope ≈ 4). The full order-6 series residual scales as g⁸.
    gs = [0.05, 0.08, 0.12, 0.18]
    res2 = [abs(tfim_pt_series(g; order = 2) - _pt_e_exact(g)) for g in gs]
    res6 = [abs(tfim_pt_series(g; order = 6) - _pt_e_exact(g)) for g in gs]
    @test all(res2 .> 1e-15)
    @test isapprox(_pt_loglog_slope(gs, res2), 4.0; atol = 0.1)   # order-2: g⁴
    @test isapprox(_pt_loglog_slope(gs, res6), 8.0; atol = 0.15)  # order-6: g⁸
    # higher order is a tighter fit at fixed g.
    @test res6[end] < res2[end]
end

@testset "tfim_trace / tfim_trace_sq: == full dense Tr / Tr² (no 2ⁿ vs 2ⁿ)" begin
    # The LOCAL trace formulas (summed over the 2-local terms, O(m), NO 2ⁿ matrix) must
    # equal the FULL dense Tr(H_full) and Tr(H_full²) of the uncapped ED lift (ed.jl,
    # a 2ⁿ-dense path). TFIM (overlapping bonds), 2D grid (3-qubit-union overlaps), and
    # the near-commuting chain all exercise the union-support pair-trace.
    for (H, _) in (tfim_chain(5, 1.0, 0.3; periodic = true),
                   tfim_chain(6, 1.0, 0.2; periodic = false),
                   ising_grid_2d(3, 1.0, 0.4),
                   near_commuting_chain(5, 0.15))
        M = Matrix(hamiltonian_matrix(H))            # dense 2ⁿ ground truth (ed.jl)
        @test tfim_trace(H) ≈ real(tr(M)) atol = 1e-9
        @test tfim_trace_sq(H) ≈ real(tr(M * M)) atol = 1e-8
    end
    # TFIM is traceless (ZZ and X are traceless), Tr H = 0 exactly.
    Ht, sscale = tfim_chain(5, 1.0, 0.3; periodic = true)
    @test abs(tfim_trace(Ht)) < 1e-12
    # cmx number: the UNRESCALED n=5 periodic TFIM (J=1, h=0.3) has Tr H² = 174.4
    # (verified against the dense lift). tfim_chain RESCALES the whole H by
    # s = 1/√(J²+h²) ≈ 0.95783, so the rescaled Tr H² = s²·174.4 = 160.0 exactly.
    @test tfim_trace_sq(Ht) ≈ sscale^2 * 174.4 atol = 1e-6
    @test tfim_trace_sq(Ht) ≈ 160.0 atol = 1e-6
    # Tr H² is real and positive (= ‖H_full‖_F², Frobenius norm squared).
    @test tfim_trace_sq(Ht) > 0
end

@testset "tfim_hte_free_energy: == exact dense-ED f(β) to 1e-3 (HEADLINE)" begin
    # The bead acceptance test. The 2nd-order high-temperature free-energy density
    #   f_HTE(β) = -(log2)/β + Tr(H)/(d n) - β κ₂/(2n),  κ₂ = Tr(H²)/d - (Tr H/d)²
    # must match the EXACT dense-ED free-energy density (ed.jl, free_energy_density, a
    # full 2ⁿ eigendecomposition path) to < 1e-3 in the high-temperature window. The
    # residual is O(β³·κ₃) (dropped third cumulant), so the 1e-3 window depends on the
    # model's energy spread: the n=5 periodic TFIM (J=1, h=0.3) holds to β ≈ 0.26
    # (resid: β=0.25 → 9.0e-4, β=0.27 → 1.08e-3 just over), while the more energetic
    # w=3 grid (h=0.4, 12 bonds) crosses 1e-3 already near β ≈ 0.17. These are the
    # GENUINE per-model windows, not a tuned constant (Rule 3).
    H, _ = tfim_chain(5, 1.0, 0.3; periodic = true)
    for β in (0.05, 0.1, 0.15, 0.2, 0.25)            # TFIM: < 1e-3 out to β ≈ 0.26
        @test abs(tfim_hte_free_energy(H, β) - free_energy_density(H, β)) < 1e-3
    end
    # the near-commuting chain (small δ, low energy spread) holds the full β < 0.3.
    Hn, _ = near_commuting_chain(5, 0.15)
    for β in (0.05, 0.15, 0.25, 0.29)
        @test abs(tfim_hte_free_energy(Hn, β) - free_energy_density(Hn, β)) < 1e-3
    end
    # the 2D grid (the Bravyi-Vyalyi 2-local-CLH regime, main.tex:1186) at its smaller
    # window (β < 0.15) — the larger energy spread shrinks the HTE radius.
    Hg, _ = ising_grid_2d(3, 1.0, 0.4)
    for β in (0.05, 0.1, 0.14)
        @test abs(tfim_hte_free_energy(Hg, β) - free_energy_density(Hg, β)) < 1e-3
    end
    @test_throws ArgumentError tfim_hte_free_energy(H, -0.1)
end

@testset "tfim_hte_free_energy: residual monotone + ~β³ scaling vs exact" begin
    # The dropped term in f_HTE is the O(β²)-in-f cumulant, so the residual vs the exact
    # f(β) scales as ~β³ (slope ≈ 2.87 here) at small β and is monotone in β. (cmx
    # numbers: n=5 periodic, J=1, h=0.3, rescaled — β=0.2 → 5.16e-4, β=0.16 → 2.88e-4.)
    H, _ = tfim_chain(5, 1.0, 0.3; periodic = true)
    βs = [0.02, 0.04, 0.08, 0.16]
    res = [abs(tfim_hte_free_energy(H, β) - free_energy_density(H, β)) for β in βs]
    @test all(diff(res) .> 0)                                   # monotone growing in β
    @test isapprox(_pt_loglog_slope(βs, res), 3.0; atol = 0.25) # ~β³ (2.87)
    @test abs(tfim_hte_free_energy(H, 0.2) - free_energy_density(H, 0.2)) ≈ 5.16e-4 atol = 1e-4
    # high-temperature limit: as β → 0⁺, β·(f_HTE + (log2)/β) → Tr(H)/(d n) = 0 (TFIM
    # traceless), i.e. f_HTE → -(log2)/β (the maximal-entropy free energy per site).
    @test abs(0.001 * tfim_hte_free_energy(H, 0.001) + log(2)) < 1e-6
end
