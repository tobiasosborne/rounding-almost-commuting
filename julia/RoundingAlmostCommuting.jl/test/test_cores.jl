# test_cores.jl — the Layer-0/1 CORE cross-check suite (bead rac-8f7.10, mirror of
# the sibling ../almost-idempotent-channels/.../test/test_core.jl). Groups the two
# qubit-toolbox EXACT-equality oracles (thm:pinch, the snapping lemma) and the Pauli
# round-trip + transpose discriminator under one CORE testset, the way the sibling
# groups its solver-free cores. The detailed per-core assertions live in
# test_qubit.jl (the 2x2 spectral primitive + pinch/snap) and test_pauli.jl (the §B1
# 1/2 extraction + the asymmetric Tr_r discriminator); this file includes them and
# adds the gap-or-snap BOUNDARY testset the bead asks for (Delta(A) ~ eta).
#
# THE TWO EXACT-EQUALITY ORACLES (CLAUDE.md callout — EQUALITIES, not inequalities):
#   thm:pinch     ||B - P_A(B)|| = ||[B,A]|| / Delta(A)   (main.tex:1229-1234)
#   snapping lem  ||B - S(B)||   = Delta(B)               (main.tex:1333-1334)
# certified to ~1e-12 in test_qubit.jl. The Pauli round-trip + transpose-discriminator
# (the asymmetric A0(x)I + A2(x)Y fixture) is in test_pauli.jl.
#
# Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra, Random` and the
# fixtures (gap_pivot, snap_thresholds, FX/FZ/...) from runtests.jl / fixtures.jl.

const _RACC = RoundingAlmostCommuting

@testset "qubit toolbox (pinch/snap exact equalities)" begin
    include("test_qubit.jl")
end

@testset "Pauli decomposition (round-trip + transpose discriminator)" begin
    include("test_pauli.jl")
end

@testset "C-boundary gap-or-snap knife edge: Delta(A) ~ eta (thm:pinch + snap lemma)" begin
    # The gapped/degenerate decision Delta(A) >< eta is finite-precision-sensitive
    # right at Delta ~= eta (CLAUDE.md callout). Both arms are individually bounded,
    # so the BOUND is robust, but the pinch denominator 1/Delta(A) is near-singular as
    # Delta shrinks. We verify the thm:pinch EXACT equality holds at the edge of the
    # operating envelope (rac_pinch.h: Delta >> sqrt(DBL_EPSILON) ~ 1.5e-8) and that
    # the snapping lemma's exact equality ||B - S(B)|| = Delta(B) holds for a B with
    # gap RIGHT AT eta_2 = eps^{1/3} (the §E3 threshold, main.tex:1779).
    eps = 1e-6
    th = snap_thresholds(eps)                     # eta_2 = 1e-2, eta_1 = sqrt(eps+16 eta_2)
    @test th.eta2 ≈ eps^(1/3)
    @test th.eta1 ≈ sqrt(eps + 16 * th.eta2)
    @test th.eta1 ≤ 5 * eps^(1/6) + 1e-12         # eta_1 <= 5 eps^{1/6} (CLAUDE.md)

    # B is the gap-pivot at the threshold: Delta(B) = eta_2 EXACTLY (eigenvalues +/- eta_2/2).
    Bgap = gap_pivot(th.eta2)
    @test _RACC._gap_2x2(Bgap) ≈ th.eta2 atol=1e-12
    # snapping lemma EXACT equality at the knife edge: ||B - S(B)|| = Delta(B) = eta_2.
    Snap, _ = _RACC._snap_2x2(Bgap)
    @test _RACC._opnorm_herm_2x2(Bgap - Snap) ≈ th.eta2 atol=1e-12

    # thm:pinch EXACT equality at a SMALL but in-envelope gap (Delta = 100 * 1.5e-8 ~ 1.5e-6,
    # well above sqrt(DBL_EPSILON) but far below O(1)): the near-singular 1/Delta still
    # yields ||B - P_A(B)|| = ||[B,A]||/Delta to a precision that scales as
    # ~DBL_EPSILON/Delta (FINDINGS §C7), here ~1e-10 << the value.
    for d in (1e-2, 1e-4, 1.5e-6)
        A = gap_pivot(d)                          # Hermitian, Delta(A) = d, gapped
        Δ = _RACC._gap_2x2(A)
        @test Δ ≈ d atol=1e-14
        B = FY                                    # [Y, X] = 2iZ -> ||[B,A]|| = ||[Y, (d/2)X]|| = d
        PB = _RACC._pinch_2x2(A, B)
        lhs = opnorm(B - PB)
        rhs = opnorm(B * A - A * B) / Δ           # ||[B,A]||/Delta(A), the thm:pinch RHS
        @test isapprox(lhs, rhs; rtol=1e-6, atol=1e-9)   # EXACT equality (rtol absorbs §C7)
        @test opnorm(PB * A - A * PB) ≤ 1e-9      # [P_A(B), A] = 0
    end

    # A DEGENERATE pivot (Delta = 0, below ANY eta) snaps rather than pinches: the
    # snap path is exact (error 0) and S(A) commutes with everything (CLAUDE.md: a
    # small-gap A is close to lambda_max I; snap it). The pinch path LOUDLY rejects it.
    Adeg = 0.5 .* FI2                             # Delta = 0
    Sdeg, ldeg = _RACC._snap_2x2(Adeg)
    @test _RACC._opnorm_herm_2x2(Adeg - Sdeg) ≤ 1e-14   # ||A - S(A)|| = Delta = 0
    @test_throws ArgumentError _RACC._pinch_2x2(Adeg, FX)   # pinch by Delta=0 throws
end
