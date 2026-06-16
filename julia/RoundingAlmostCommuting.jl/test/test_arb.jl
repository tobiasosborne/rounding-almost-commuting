# test_arb.jl — the CERTIFIED (_arb) certifier cross-check suite (bead rac-8f7.7).
# Asserts the Julia arb bindings (ccall_arb.jl, on the flint_arb.jl FLINT marshalling)
# return RIGOROUS CertifiedBrackets whose enclosure contains the double-path value and
# satisfies the paper's inequalities. Mirrors the C arb cross-checks
# (tests/test_round.c arb sections; tests/test_*_arb.c) and the sibling AIC
# certified_defect contract (the FLOOR/CEIL outward-rounded [lo,hi]).
#
# Cross-checks (Rule 5/7 — every assertion checks the paper's bound, a containment of
# the double value, or an exact oracle; NO "runs without errors"):
#   A1  ACCEPTANCE: for a random eps-almost-commuting H the certified per-term ball
#       from rac_round_term_err_arb is a CertifiedBracket with hi <= 216 eps^{1/6}
#       (rigorous), and the arb ball CONTAINS the double-path term error at prec=53
#       (the primary cross-check).
#   A2  the exact-commutation residual ball (rac_round_max_pair_comm_arb) on the rounded
#       Ĥ is ~0 (hi <= 1e-10) — the lemma's exact-zero residual, certified.
#   A3  lemma-bound containment: a lemma certifier's ball contains the double-path value
#       (commutator-triangle vs ||[A,C]||; op-norm-ptrace lhs>=rhs; double-cheese
#       err<=bound and contains the independent pinch residual; comm-propagates ||C||).
#   A4  prec=53 vs prec=128 AGREE (the higher-prec ball is contained in / overlaps the
#       lower) and both contain the double value — the arb path is precision-stable.
#   A5  the commutator-triangle TIGHTNESS witness (A=X,B=0,C=Y): bound = 2 EXACTLY
#       (lo=hi=2), the witness that the constant 2 cannot be lowered (rac_commutator_tri.h:24).
#
# Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra, Random` from runtests.jl.

const _RACA = RoundingAlmostCommuting

# Deterministic Pauli building blocks (2x2).
const _aX  = ComplexF64[0 1; 1 0]
const _aY  = ComplexF64[0 -im; im 0]
const _aZ  = ComplexF64[1 0; 0 -1]
const _aI2 = ComplexF64[1 0; 0 1]
const _aP0 = ComplexF64[1 0; 0 0]
const _aP1 = ComplexF64[0 0; 0 1]

# The §A3 worked triangle (matches test_round.jl _triangle): an eps-almost-commuting
# 2-local H whose terms are the paper's main.tex:748 fixture. Deterministic.
function _arb_triangle()
    h12 = kron(_aX, _aP0) .+ 0.01 .* kron(_aZ, _aP1)
    h13 = kron(_aX, _aX)
    h23 = kron(_aP0, _aX) .+ 0.01 .* kron(_aP1, _aZ)
    return RacHamiltonian(3, [
        RacTerm(0, 1, h12; n=3),
        RacTerm(0, 2, h13; n=3),
        RacTerm(1, 2, h23; n=3),
    ])
end

@testset "A1 ACCEPTANCE: certified per-term ball, hi <= 216 eps^{1/6}, contains double" begin
    H = _arb_triangle()
    eps = 1e-6
    R = round_hamiltonian(H, eps)
    bnd = 216.0 * eps^(1/6)                       # = 21.6
    for idx in 1:nterms(H)
        err, bound = _RACA._round_term_err_arb(R, H, idx; eps=eps, prec=53)
        @test err isa CertifiedBracket
        @test bound isa CertifiedBracket
        # RIGOROUS: the certified upper bound never exceeds 216 eps^{1/6}.
        @test err.hi ≤ bnd
        @test maximum(err) ≤ maximum(bound)       # err ball <= bound ball
        # the bound ball pins 216 eps^{1/6} (lo<=21.6<=hi).
        @test bnd in bound
        # PRIMARY CROSS-CHECK: the arb ball contains the double-path realized error.
        de = term_errors(R)[idx]
        @test de in err
        # the bracket is TIGHT (radius tiny, not a vacuous [0, big]).
        @test width(err) < 1e-9
    end
end

@testset "A2 certified exact-commutation residual ~0" begin
    R = round_hamiltonian(_arb_triangle(), 1e-6)
    res = _RACA._round_max_pair_comm_arb(rounded(R); prec=53)
    @test res isa CertifiedBracket
    # the lemma's exact-zero residual: the certified upper bound is essentially 0.
    @test res.hi ≤ 1e-10
    @test res.lo ≥ 0.0
    # the double-path residual (a tiny machine-noise float) is within the certified hi
    # plus the double-rounding floor (the arb path certifies EXACT 0; the double path
    # carries ~1e-16 noise, so we assert <= res.hi + a machine-noise slack, NOT `in`).
    @test max_pair_commutator(R) ≤ res.hi + 1e-12
end

@testset "A3 lemma-bound certifier balls contain the double value / satisfy the bound" begin
    # (a) commutator-triangle (lem:transitivity-of-almost, main.tex:1002):
    #     bound >= ||[A,C]||. Pick A=X, B=Z, C=Y (all distinct, non-commuting).
    A, B, C = _aX, _aZ, _aY
    bt = _RACA._commutator_tri_bound_arb(A, B, C; prec=53)
    ac = opnorm(A*C - C*A)                         # ||[A,C]|| (independent double)
    @test ac ≤ bt.hi                               # the paper inequality, rigorous
    @test bt.lo ≥ ac - 1e-9                        # the bound is >= ||[A,C]|| (non-vacuous)

    # (b) op-norm-ptrace (fact:op-norm-ptrace, main.tex:1056): ||M|| >= (1/2)||Tr_2 M||,
    #     RIGOROUSLY lo(lhs) >= hi(rhs). M = Z⊗I (Tr_2 = 2Z, rhs = 1; ||M|| = 1, equality).
    Mmat = kron(_aZ, _aI2)
    lhs = _RACA._op_norm_ptrace_lhs_arb(Mmat; prec=53)
    rhs = _RACA._op_norm_ptrace_rhs_arb(Mmat; prec=53)
    @test lhs.lo ≥ rhs.hi - 1e-12                  # rigorous lhs >= rhs (equality here)
    @test opnorm(Mmat) in lhs                      # double ||M|| in the lhs ball

    # (c) double-extra-cheese property 2 (main.tex:1815): ||h'-h|| <= 4(κ_i/η_i+κ_j/η_j).
    #     h = ((X+Z)/√2)⊗X, pinch factor 1 by Z (Δ=2>0): P_Z(A)=Z/√2, so ||h-h'||=1/√2.
    Apiv = (_aX .+ _aZ) ./ sqrt(2)
    h = kron(Apiv, _aX)
    err, bound = _RACA._double_cheese_term_arb(h, _aZ, nothing, 1.0, 0.0; prec=53)
    hp = kron(_aZ ./ sqrt(2), _aX)                 # independent pinched term
    @test opnorm(h - hp) in err                    # the realized error in the ball
    @test err.hi ≤ bound.hi                         # the paper bound, rigorous
    @test bound.lo > 0                              # non-vacuous (κ_i > 0 here)

    # (d) comm-propagates-down ||C|| (thm:comm-propagates-down, main.tex:1534): hsr=Z⊗X,
    #     hsq=X⊗X share qubit s, [Z⊗X⊗I, X⊗I⊗X] lifted -> norm 2.
    nc = _RACA._comm_propagates_normC_arb(kron(_aZ, _aX), kron(_aX, _aX); prec=53)
    @test 2.0 in nc                                 # ||C|| = 2 in the ball
    @test width(nc) < 1e-9

    # (e) lambda_min (fact:weyl-corollary extractor, main.tex:1042): diag(1,3) -> 1.
    lm = _RACA._lambda_min_herm_arb(ComplexF64[1 0; 0 3]; prec=53)
    @test 1.0 in lm
    @test width(lm) < 1e-9

    # (f) transitivity-almost bound (lem:transitivity-almost, main.tex:1409): A=C=Z,
    #     gapped pivot B=Z (Δ=2), eps=0, xi=1 -> bound 0 (they commute exactly).
    tab = _RACA._transitivity_almost_bound_arb(_aZ, _aZ, _aZ, 0.0, 1.0; prec=53)
    @test 0.0 in tab
end

@testset "A4 prec=53 vs prec=128 agree, both enclose the double value" begin
    H = _arb_triangle()
    eps = 1e-6
    R = round_hamiltonian(H, eps)
    de = term_errors(R)[1]
    e53, _  = _RACA._round_term_err_arb(R, H, 1; eps=eps, prec=53)
    e128, _ = _RACA._round_term_err_arb(R, H, 1; eps=eps, prec=128)
    # At prec=53 the certified ball is ~double-wide, so it CONTAINS the double value.
    @test de in e53
    # At prec=128 the certified ball is TIGHTER than the double path's own ~ulp
    # rounding error (the arb ball encloses the TRUE value; `de` is a point estimate
    # carrying ~1e-18 double-rounding noise), so the double value sits within the ball
    # plus a few-ulp slack — not strictly `in`. This is the arb path being MORE precise
    # than the double anchor, the whole point of the FLINT certificate.
    slack = 8 * Base.eps(de) + 1e-15
    @test e128.lo - slack ≤ de ≤ e128.hi + slack
    # higher precision -> a TIGHTER (no wider) enclosure of the same true value.
    @test width(e128) ≤ width(e53) + 1e-18
    # both balls enclose the same true value, so they overlap.
    @test e53.lo ≤ e128.hi && e128.lo ≤ e53.hi
end

@testset "A5 commutator-triangle tightness witness: bound = 2 EXACTLY" begin
    # A=X, B=0, C=Y: ||[X,Y]|| = 2 = 2·||X||·||Y|| makes the bound exactly tight, the
    # witness the constant 2 cannot be lowered (rac_commutator_tri.h:24). The certified
    # ball pins 2 with lo=hi=2 (the inputs are exact, the op-norms exact integers).
    Z0 = zeros(ComplexF64, 2, 2)
    bt = _RACA._commutator_tri_bound_arb(_aX, Z0, _aY; prec=53)
    @test 2.0 in bt
    @test bt.lo == 2.0 && bt.hi == 2.0             # tight to the bit (exact rational)
    @test opnorm(_aX*_aY - _aY*_aX) == 2.0         # ||[X,Y]|| = bound (ratio 1)
end
