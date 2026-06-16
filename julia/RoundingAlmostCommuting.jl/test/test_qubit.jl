# test_qubit.jl — the 2x2 qubit-toolbox cross-check suite (bead rac-8f7.4). Asserts
# the Julia bindings reproduce the Layer-0/1 cores: the Hermitian spectral primitive
# (rac_qubit2x2.h), PINCHING (rac_pinch.h, thm:pinch main.tex:1221), and SNAPPING
# (rac_snap.h, the snapping lemma main.tex:1326). Mirrors the C cross-checks
# tests/test_qubit2x2.c / test_pinch.c / test_snap.c, but at the Julia ccall surface.
#
# THE TWO EXACT-EQUALITY ORACLES (CLAUDE.md callout — these are EQUALITIES, not
# inequalities; if the binding disagrees, the binding is wrong):
#   thm:pinch     ‖B − P_A(B)‖ = ‖[B,A]‖ / Δ(A)   (main.tex:1229-1234)
#   snapping lem  ‖B − S(B)‖   = Δ(B)             (main.tex:1333-1334)
#
# Cross-checks (Rule 5/7 — every assertion checks the paper's EXACT equality, an
# independent LinearAlgebra oracle, or a named loud rejection at the precondition
# boundary; NO "runs without errors"):
#   Q1  _herm_eig_2x2 (values + projector) agrees with LinearAlgebra.eigen, and the
#       returned Π is the λ_min projector reconstructing A = λ_min Π + λ_max (I−Π);
#   Q2  _gap_2x2 = λ_max − λ_min and _opnorm_herm_2x2 = max(|λ|) (LinearAlgebra oracle);
#   Q3  _commutator_norm_2x2 = ‖AB − BA‖ (LinearAlgebra opnorm oracle);
#   Q4  PINCH exact equality ‖B − P_A(B)‖ = ‖[B,A]‖/Δ(A) to ~1e-12 on a random gapped
#       pair, AND [P_A(B), A] = 0 (the pinched B commutes with the pivot);
#   Q5  SNAP exact equality ‖B − S(B)‖ = Δ(B) to ~1e-12, S(B) = λ_max(B) I commutes
#       with everything, and the midpoint-snap rejection (½Δ ≠ Δ) — the convention guard;
#   Q6  LOUD non-Hermitian rejection: a non-Hermitian input throws ArgumentError
#       (NOT a C SIGABRT that kills the session) for eig/gap/opnorm/pinch-pivot/snap;
#       and pinch/eigvecs by a DEGENERATE (Δ=0) pivot throws (the §C1 gap precondition).
#
# Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra` from runtests.jl.
# Reaches the INTERNAL wrappers via the module-qualified name (not exported).

const _RACQ = RoundingAlmostCommuting

# Deterministic 2x2 building blocks (Pauli; a fixed RNG for the random fixtures).
const _Q_I2 = ComplexF64[1 0; 0 1]
const _Q_X  = ComplexF64[0 1; 1 0]
const _Q_Y  = ComplexF64[0 -im; im 0]
const _Q_Z  = ComplexF64[1 0; 0 -1]

# Random is brought into scope by runtests.jl (`using Random`); a fixed seed makes
# the random fixtures reproducible (any seed exercises the same code paths).
const _Q_RNG = MersenneTwister(0x2605)          # arXiv:2605.26096, fixed seed

# A random 2x2 Hermitian with an O(1) shift s and a generic (rotated) eigenbasis —
# the load-bearing anti-vacuity fixture of rac_pinch.h:64-69 (BOTH error channels
# active). Returns a Hermitian ComplexF64 matrix; its gap is generically O(1) > 0.
function _rand_herm_2x2(rng)
    s = randn(rng)                      # O(1) diagonal shift (RHS channel)
    nx, ny, nz = randn(rng), randn(rng), randn(rng)
    return s .* _Q_I2 .+ nx .* _Q_X .+ ny .* _Q_Y .+ nz .* _Q_Z
end

# A random GENERAL (not necessarily Hermitian) 2x2 — the B that thm:pinch pinches.
_rand_gen_2x2(rng) = ComplexF64[
    complex(randn(rng), randn(rng)) complex(randn(rng), randn(rng));
    complex(randn(rng), randn(rng)) complex(randn(rng), randn(rng))]

# Independent LinearAlgebra commutator op-norm oracle.
_la_comm_norm(A, B) = opnorm(A * B - B * A)

@testset "Q1 _herm_eig_2x2: values + projector vs LinearAlgebra.eigen" begin
    for _ in 1:50
        A = _rand_herm_2x2(_Q_RNG)
        lmin, lmax = _RACQ._herm_eig_2x2(A)               # values only (no gap pre)
        F = eigen(Hermitian(A))                            # ascending eigenvalues
        @test lmin ≈ F.values[1] atol=1e-12
        @test lmax ≈ F.values[2] atol=1e-12
        @test lmin ≤ lmax
        # with the projector: A = λ_min Π + λ_max (I − Π) (main.tex:980-982,1240).
        lmin2, lmax2, Π = _RACQ._herm_eig_2x2(A; eigvecs=true)
        @test lmin2 ≈ lmin && lmax2 ≈ lmax
        @test opnorm(Π * Π - Π) ≤ 1e-10                    # Π is a projector
        @test opnorm(Π' - Π) ≤ 1e-10                       # Π is Hermitian
        recon = lmin .* Π .+ lmax .* (_Q_I2 .- Π)
        @test opnorm(recon - A) ≤ 1e-10                    # the spectral decomposition
    end
end

@testset "Q2 _gap_2x2 + _opnorm_herm_2x2 vs LinearAlgebra" begin
    for _ in 1:50
        A = _rand_herm_2x2(_Q_RNG)
        F = eigen(Hermitian(A))
        @test _RACQ._gap_2x2(A) ≈ (F.values[2] - F.values[1]) atol=1e-12
        @test _RACQ._opnorm_herm_2x2(A) ≈ maximum(abs.(F.values)) atol=1e-12
        @test _RACQ._opnorm_herm_2x2(A) ≈ opnorm(A) atol=1e-12   # = largest |eig|
    end
    # a multiple of identity is degenerate: Δ = 0, ‖cI‖ = |c| (the no-gap path is OK).
    @test _RACQ._gap_2x2(0.7 .* _Q_I2) ≈ 0.0 atol=1e-14
    @test _RACQ._opnorm_herm_2x2(0.7 .* _Q_I2) ≈ 0.7 atol=1e-14
end

@testset "Q3 _commutator_norm_2x2 = ‖AB − BA‖ (LinearAlgebra oracle)" begin
    for _ in 1:50
        A = _rand_herm_2x2(_Q_RNG)
        B = _rand_herm_2x2(_Q_RNG)
        @test _RACQ._commutator_norm_2x2(A, B) ≈ _la_comm_norm(A, B) atol=1e-12
    end
    # NON-VACUITY: the Paulis have a KNOWN nonzero commutator ‖[X,Z]‖ = 2 (and
    # commuting inputs give exactly 0 — a real discriminating pair, not a no-op).
    @test _RACQ._commutator_norm_2x2(_Q_X, _Q_Z) ≈ 2.0 atol=1e-12
    @test _RACQ._commutator_norm_2x2(_Q_Z, _Q_Z) ≈ 0.0 atol=1e-14
end

@testset "Q4 PINCH exact equality ‖B−P_A(B)‖ = ‖[B,A]‖/Δ(A) (thm:pinch)" begin
    # The headline exact-equality oracle (main.tex:1229-1234), to ~1e-12 on random
    # GAPPED pivots A (the O(1)-gap fixture keeps Δ macroscopic, rac_pinch.h:72-78).
    worst = 0.0
    for _ in 1:200
        A = _rand_herm_2x2(_Q_RNG)
        Δ = _RACQ._gap_2x2(A)
        Δ > 1e-3 || continue                       # keep the operating envelope (rac_pinch.h:73)
        B = _rand_gen_2x2(_Q_RNG)
        PB = _RACQ._pinch_2x2(A, B)
        lhs = opnorm(B - PB)
        rhs = _la_comm_norm(B, A) / Δ              # ‖[B,A]‖/Δ(A), the thm:pinch RHS
        worst = max(worst, abs(lhs - rhs))
        @test lhs ≈ rhs atol=1e-9                   # EXACT equality, not an inequality
        # [P_A(B), A] = 0: the pinched B commutes with the pivot (main.tex:1229).
        @test _la_comm_norm(PB, A) ≤ 1e-9
    end
    @test worst < 1e-9                               # report the realized residual
    # A pin to a CONCRETE value: pinch B = X by A = Z (diagonal pivot, Δ=2) kills the
    # off-diagonal block -> P_Z(X) = 0; ‖X − 0‖ = ‖X‖ = 1 = ‖[X,Z]‖/Δ = 2/2 = 1.
    PZX = _RACQ._pinch_2x2(_Q_Z, _Q_X)
    @test opnorm(PZX) ≤ 1e-12                        # P_Z(X) = 0
    @test opnorm(_Q_X - PZX) ≈ 1.0 atol=1e-12
    @test _la_comm_norm(_Q_X, _Q_Z) / _RACQ._gap_2x2(_Q_Z) ≈ 1.0 atol=1e-12
end

@testset "Q5 SNAP exact equality ‖B−S(B)‖ = Δ(B) (snapping lemma)" begin
    # The snapping exact-equality oracle (main.tex:1333-1334), to ~1e-12. B must be
    # Hermitian (S : Herm(C^2) -> Herm(C^2)).
    worst = 0.0
    for _ in 1:200
        B = _rand_herm_2x2(_Q_RNG)
        S, lmax = _RACQ._snap_2x2(B)
        @test S ≈ lmax .* _Q_I2 atol=1e-12          # S(B) = λ_max(B) I (main.tex:1322)
        Δ = _RACQ._gap_2x2(B)
        lhs = _RACQ._opnorm_herm_2x2(B - S)         # B − S(B) is Hermitian (rac_snap.h:42-45)
        worst = max(worst, abs(lhs - Δ))
        @test lhs ≈ Δ atol=1e-12                     # EXACT equality, not Δ/2
        # CONVENTION GUARD (rac_snap.h:28-33): the cost is Δ, NOT the midpoint-snap Δ/2.
        @test !isapprox(lhs, Δ / 2; atol=1e-3) || Δ ≤ 1e-9
        # S(B) commutes with EVERYTHING (it is a multiple of identity).
        @test _la_comm_norm(S, _Q_X) ≤ 1e-12
        @test _la_comm_norm(S, _rand_gen_2x2(_Q_RNG)) ≤ 1e-12
    end
    @test worst < 1e-12
    # A degenerate B (a multiple of identity) snaps to itself with error 0 (rac_snap.h:36).
    S0, l0 = _RACQ._snap_2x2(0.42 .* _Q_I2)
    @test S0 ≈ 0.42 .* _Q_I2 atol=1e-14
    @test l0 ≈ 0.42 atol=1e-14
    @test _RACQ._opnorm_herm_2x2(0.42 .* _Q_I2 - S0) ≤ 1e-14   # Δ = 0
end

@testset "Q6 LOUD rejection: non-Hermitian + degenerate pivot throw ArgumentError" begin
    # A non-Hermitian 2x2 (off-diagonal not conjugate; the C cores would SIGABRT).
    NH = ComplexF64[0 1; 0 0]
    @test !_RACQ._is_herm_2x2(NH)
    @test_throws ArgumentError _RACQ._herm_eig_2x2(NH)
    @test_throws ArgumentError _RACQ._gap_2x2(NH)
    @test_throws ArgumentError _RACQ._opnorm_herm_2x2(NH)
    @test_throws ArgumentError _RACQ._pinch_2x2(NH, _Q_X)       # non-Hermitian PIVOT
    @test_throws ArgumentError _RACQ._snap_2x2(NH)
    # the error NAMES which input failed (helps debugging at the call site).
    err = try _RACQ._snap_2x2(NH); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("not Hermitian", err.msg)
    # DEGENERATE pivot: the §C1 gap precondition. eigvecs/pinch by Δ(A)=0 throws.
    DEG = 0.5 .* _Q_I2                                          # Δ = 0
    @test_throws ArgumentError _RACQ._herm_eig_2x2(DEG; eigvecs=true)
    @test_throws ArgumentError _RACQ._pinch_2x2(DEG, _Q_X)
    err2 = try _RACQ._pinch_2x2(DEG, _Q_X); nothing catch e; e end
    @test err2 isa ArgumentError
    @test occursin("Δ(A)", err2.msg)
    # NON-VACUITY: the SAME verbs accept a well-formed Hermitian gapped input (the
    # guard fires on the precondition, not on everything).
    @test _RACQ._herm_eig_2x2(_Q_Z; eigvecs=true) isa Tuple
    @test _RACQ._pinch_2x2(_Q_Z, _Q_X) isa Matrix{ComplexF64}
    @test _RACQ._snap_2x2(_Q_Z) isa Tuple
end
