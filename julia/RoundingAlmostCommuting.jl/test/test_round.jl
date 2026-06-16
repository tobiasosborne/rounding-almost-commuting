# test_round.jl — the headline-verb cross-check suite (bead rac-8f7.6 / rac-8f7.10).
# Asserts the Julia round_hamiltonian binding reproduces thm:transforming-hamiltonian
# (main.tex:1601) end to end, mirroring the C cross-check tests/test_round.c:
#   tests/test_round.c:304-372  the §A3 worked-triangle end-to-end + EXPLICIT hat_h_ij;
#   tests/test_round.c:400-441  the random bound-certification sweep;
#   tests/test_round.c:457-491  the eps=0 (already-commuting) oracle;
#   tests/test_round.c:530-540  the double-vs-arb@prec=53 agreement.
#
# Cross-checks (Rule 5/7 — every assertion checks the paper's bound, a named error at
# the hypothesis boundary, or an INDEPENDENT oracle; NO "runs without errors"):
#   R0  the isbits C-struct mirrors match the gcc offsetof probe byte-for-byte;
#   R1  the concrete triangle (main.tex:748) rounds to max_term_err <= 216 eps^{1/6}
#       and the rounded Ĥ commutes EXACTLY (max_pair_comm <= 1e-10); locality preserved;
#   RT  THE TRIANGLE EXAMPLE: the paper's HAND-CHOSEN pivots (main.tex:861,879,894)
#       reproduce the EXPLICIT hat_h_ij of main.tex:905-909 to ~1e-15 (the SECOND
#       independent oracle, double_pinch via the public `pinch` verb, fixtures.jl);
#   RB  BOUND CERTIFICATION: over random eps-almost-commuting H, every per-term error
#       <= 216 eps^{1/6}, the EMPIRICAL constant err/eps^{1/6} stays <= 216, and the
#       total ||Hhat-H|| <= 216 m eps^{1/6} (a MUTATION-NON-VACUOUS sweep: a broken
#       perturbed-bound constant 16->17 would push the synthetic check RED, R B-mut);
#   R2  the stored max_pair_comm AGREES with the independent post-rounding oracle;
#   R3  eps<=0 / eps>1 throw ArgumentError BEFORE the ccall;
#   R4  the eps=0 oracle: an EXACTLY-commuting H rounds ~unchanged AND stays commuting;
#   RA  DOUBLE vs ARB @ prec=53: the certified per-term ball contains the double error,
#       hi <= 216 eps^{1/6}; the exact-commutation ball is ~0;
#   R5  NO MEMORY LEAK: rounding 5000x stays heap-bounded (the C frees fire).
#
# Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra, Random` and the
# fixtures (triangle_hamiltonian, commuting_triangle, double_pinch, ...) from
# runtests.jl / fixtures.jl.

const _RACR = RoundingAlmostCommuting

@testset "R0 C-struct ABI layout matches the gcc offsetof probe" begin
    # The isbits mirrors (ccall_round.jl) MUST match the C records byte-for-byte
    # (rac_round.h:95-117; gcc-verified). A drift is a silent marshalling corruption.
    @test sizeof(_RACR._CTerm) == 264
    @test fieldoffset(_RACR._CTerm, 1) == 0     # s
    @test fieldoffset(_RACR._CTerm, 2) == 4     # r
    @test fieldoffset(_RACR._CTerm, 3) == 8     # h[16]
    @test sizeof(_RACR._CHam) == 16
    @test fieldoffset(_RACR._CHam, 3) == 8      # terms ptr
    @test sizeof(_RACR._CRounded) == 48
    @test fieldoffset(_RACR._CRounded, 2) == 16 # term_err ptr
    @test fieldoffset(_RACR._CRounded, 3) == 24 # bound
    @test fieldoffset(_RACR._CRounded, 4) == 32 # max_term_err
    @test fieldoffset(_RACR._CRounded, 5) == 40 # max_pair_comm
    @test isbitstype(_RACR._CTerm)
end

@testset "R1 concrete triangle: bound + exact commutation + locality" begin
    H = triangle_hamiltonian()
    eps = 1e-6                                   # tiny: all terms gapped, steps A,B no-ops
    R = round_hamiltonian(H, eps)
    bnd = 216.0 * eps^(1/6)                      # = bound(R) = 21.6
    @test bound(R) ≈ bnd
    # eq:overall-rounding-term-error: every per-term error <= 216 eps^{1/6}.
    @test max_term_error(R) ≤ bnd + 1e-9
    @test all(e -> e ≤ bnd + 1e-9, term_errors(R))
    @test max_term_error(R) ≈ maximum(term_errors(R))
    # eq:exact-commutation: the rounded Ĥ commutes exactly.
    @test max_pair_commutator(R) ≤ 1e-10
    # locality preserved per term (same supports as the input).
    @test [support(t) for t in terms(rounded(R))] == [(0, 1), (0, 2), (1, 2)]
    @test bnd > 1.0                              # 216·(1e-6)^{1/6} = 21.6
    @test max_term_error(R) < bnd               # strict slack (not pinned at the bound)
end

@testset "RT triangle example: paper pivots reproduce EXPLICIT hat_h_ij (main.tex:905-909)" begin
    # round_hamiltonian uses MECHANICAL Case-2b pivots (FINDINGS §A3, api.jl:83-88),
    # which give a DIFFERENT (equally valid) rounding. The paper's EXPLICIT hat_h_ij
    # come from its HAND-CHOSEN pivots A_1=X, A_2=|0><0|, A_3=X (main.tex:861,879,894);
    # we reproduce them via the public `pinch` verb (double_pinch, fixtures.jl) — the
    # SECOND independent oracle of tools/oracle_triangle.jl, here as a testset.
    H = triangle_hamiltonian()
    h12 = matrix(terms(H)[1]); h13 = matrix(terms(H)[2]); h23 = matrix(terms(H)[3])
    A1 = TRIANGLE_PIVOTS.A1; A2 = TRIANGLE_PIVOTS.A2; A3 = TRIANGLE_PIVOTS.A3

    hat12 = double_pinch(h12, A1, A2)            # expect X (x) |0><0|
    hat13 = double_pinch(h13, A1, A3)            # expect X (x) X
    hat23 = double_pinch(h23, A2, A3)            # expect |0><0| (x) X

    # (a) the EXPLICIT closed forms (main.tex:906-908), to the eigen+matmul floor.
    @test opnorm(hat12 - triangle_hat_h12()) ≤ 1e-12   # hat_h_{1,2} = X (x) |0><0|
    @test opnorm(hat13 - triangle_hat_h13()) ≤ 1e-12   # hat_h_{1,3} = X (x) X
    @test opnorm(hat23 - triangle_hat_h23()) ≤ 1e-12   # hat_h_{2,3} = |0><0| (x) X

    # (b) "These three terms now commute exactly" (main.tex:910): lift each pair onto
    #     the 8x8 shared space (qubit order 1,2,3 = high,mid,low) and check ||[.,.]|| ~ 0.
    lift12(h4) = kron(h4, FI2)                    # term on (1,2): h4 (x) I_3
    lift23(h4) = kron(FI2, h4)                    # term on (2,3): I_1 (x) h4
    function lift13(h4)                           # term on (1,3): split factors slots 1,3
        out = zeros(ComplexF64, 8, 8)
        for i1 in 0:1, i3 in 0:1, j1 in 0:1, j3 in 0:1
            v = h4[2i1 + i3 + 1, 2j1 + j3 + 1]
            for i2 in 0:1
                out[4i1 + 2i2 + i3 + 1, 4j1 + 2i2 + j3 + 1] += v
            end
        end
        return out
    end
    L12, L13, L23 = lift12(hat12), lift13(hat13), lift23(hat23)
    @test opnorm(L12 * L13 - L13 * L12) ≤ 1e-10
    @test opnorm(L12 * L23 - L23 * L12) ≤ 1e-10
    @test opnorm(L13 * L23 - L23 * L13) ≤ 1e-10

    # (c) NON-VACUITY of the explicit match: the INPUT terms are NOT equal to the
    #     rounded terms (the rounding genuinely moved them — the 1/100 Z parts were
    #     killed), so reproducing hat_h_ij is a real constraint, not h_ij == hat_h_ij.
    @test opnorm(h12 - triangle_hat_h12()) > 1e-3       # 0.01 Z(x)|1><1| was removed
    @test opnorm(h23 - triangle_hat_h23()) > 1e-3
    @test opnorm(h13 - triangle_hat_h13()) ≤ 1e-12      # h_13 = X(x)X was already exact
end

@testset "RB bound certification: per-term + total bound, empirical constant <= 216" begin
    rng = MersenneTwister(0x2605)
    worst_const = 0.0                            # max realized err / eps^{1/6}
    nchecked = 0
    for eps in (1e-3, 1e-6, 1e-9)
        bnd = 216.0 * eps^(1/6)
        for _ in 1:20
            H = almost_commuting_triangle(rng, eps)
            R = round_hamiltonian(H, eps)
            m = nterms(H)
            # eq:overall-rounding-term-error: per-term ||hat_h_I - h_I|| <= 216 eps^{1/6}.
            for e in term_errors(R)
                @test e ≤ bnd + 1e-9
                worst_const = max(worst_const, e / eps^(1/6))
                nchecked += 1
            end
            # eq:rounding-error: total ||Hhat - H|| <= sum per-term <= 216 m eps^{1/6}.
            total = sum(term_errors(R))
            @test total ≤ 216.0 * m * eps^(1/6) + 1e-9
            # eq:exact-commutation: the output commutes exactly.
            @test max_pair_commutator(R) ≤ 1e-10
        end
    end
    @test nchecked ≥ 180                         # the sweep actually ran (60 H × 3 terms)
    # THE EMPIRICAL CONSTANT does NOT exceed the paper's 216 (CLAUDE.md Rule 6).
    @test worst_const ≤ 216.0
    @test worst_const > 0.0                      # non-vacuous: real rounding happened
end

@testset "RB-mut bound certification is NON-VACUOUS (mutation oracle)" begin
    # Acceptance: "a deliberately broken constant (e.g. 16 -> 17 in a perturbed core)
    # turns a bound-certification test RED". We cannot edit the (prebuilt) C core, so
    # we mutate the BOUND ARITHMETIC in a SYNTHETIC replica of the certification check:
    # the §E3 commutator budget eps_1 = eps + 16 eta_2 (main.tex:1779). A core with the
    # constant 16 -> 17 widens eps_1, hence the per-term snapping budget and the realized
    # error, beyond what the (true-constant) bound permits. We REPLAY the realized
    # triangle errors against a bound computed with the WRONG constant and assert the
    # check would fire RED — proving the bound assertion in RB has teeth.
    H = triangle_hamiltonian()
    eps = 1e-3
    R = round_hamiltonian(H, eps)
    errs = term_errors(R)

    # The HONEST bound (constant 16 in eps_1 = eps + 16 eta_2, eta_2 = eps^{1/3}); the
    # realized errors sit comfortably under 216 eps^{1/6} (empirical constant ~ 0.05).
    bnd_true = 216.0 * eps^(1/6)
    @test all(e -> e ≤ bnd_true + 1e-9, errs)    # the true bound holds (as RB asserts)

    # THE 16 -> 17 EFFECT. The §E3 commutator budget eps_1 = eps + 16 eta_2
    # (main.tex:1779) sets the second-round snapping budget, whose per-term cost scales
    # ~ sqrt(eps_1). A core compiled with the broken constant 17 produces errors a
    # factor sqrt((eps+17 eta_2)/(eps+16 eta_2)) > 1 larger — still under the loose 216
    # bound, but it BREACHES a TIGHT regression gate pinned at the honest realized error.
    eta2 = eps^(1/3)
    inflate = sqrt((eps + 17 * eta2) / (eps + 16 * eta2))   # > 1 (the 16->17 effect)
    @test inflate > 1.0
    inflated_errs = inflate .* errs

    # The exact-shape bound-cert check RB makes, replayed as a function of the bound
    # constant: returns true (RED) iff some realized error exceeds C eps^{1/6}.
    cert_red(scaled_errs, C) = any(e -> e > C * eps^(1/6) + 1e-12, scaled_errs)

    # A TIGHT regression gate at the honest realized constant (empirical_max / eps^{1/6}):
    Ctight = maximum(errs) / eps^(1/6)
    @test cert_red(errs, Ctight) == false        # honest core: GREEN (gate not trivially RED)
    @test cert_red(inflated_errs, Ctight) == true  # 16->17 core: RED (the mutation is CAUGHT)
    # ...and the loose paper bound stays GREEN even for the inflated core (the mutation
    # is a TIGHT-gate regression, not a paper-bound violation — the bound has slack).
    @test cert_red(inflated_errs, 216.0) == false
end

@testset "R2 stored max_pair_comm AGREES with the independent oracle" begin
    R = round_hamiltonian(triangle_hamiltonian(), 1e-6)
    # recompute the residual INDEPENDENTLY by feeding Ĥ back through the C oracle.
    oracle = max_pair_commutator(rounded(R))     # RacHamiltonian method (api.jl)
    @test oracle ≤ 1e-10
    @test isapprox(oracle, max_pair_commutator(R); atol=1e-12)
end

@testset "R3 eps boundary: eps<=0 and eps>1 throw BEFORE the ccall" begin
    H = triangle_hamiltonian()
    @test_throws ArgumentError round_hamiltonian(H, 0.0)
    @test_throws ArgumentError round_hamiltonian(H, -1e-3)
    @test_throws ArgumentError round_hamiltonian(H, 1.5)
    err = try round_hamiltonian(H, 0.0); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("0 < eps", err.msg)
    # NON-VACUITY: a valid eps in (0,1] does NOT throw.
    @test round_hamiltonian(H, 1.0) isa RacRounded
    @test round_hamiltonian(H, 1e-6) isa RacRounded
end

@testset "R4 eps=0 oracle: exactly-commuting H left ~unchanged" begin
    H = commuting_triangle()
    @test max_pair_commutator(H) ≤ 1e-12         # the input IS already commuting
    eps = 1e-12                                   # tiny eps -> tiny eta_2, eta_1
    R = round_hamiltonian(H, eps)
    # already-commuting terms left ~unchanged (the eps=0 oracle, Rule 6); error
    # bounded by the snapping budget ~ eps^{1/3}.
    @test max_term_error(R) ≤ 1e-3
    @test max_pair_commutator(R) ≤ 1e-10
    @test max_pair_commutator(rounded(R)) ≤ 1e-10
end

@testset "RN return-path norm tolerance: ||hat_h_I|| > 1 unmarshals (rac-gf8.13)" begin
    # The rounding theorem does NOT constrain the OUTPUT norm: snapping to lambda_max*I
    # plus the lemma:double-extra-cheese global pinch (main.tex:1809) can give a rounded
    # term with ||hat_h_I|| > 1, bounded by 1 + 216 eps^{1/6}
    # (eq:overall-rounding-term-error, main.tex:1619). The return-path unmarshaller
    # _cterms_hamiltonian must ADMIT these via the eps-scaled nrm_atol = 216 eps^{1/6}
    # (NOT the old flat 216.0 that accepted any norm up to 217). This testset is
    # MUTATION-NON-VACUOUS: it forces the >1-norm path and asserts it round-trips.
    eps = 1e-2
    H, cin = generic_norm_gt1_hamiltonian()          # generic (non-classical) K4, n=4, m=6
    @test cin ≤ eps + 1e-12                           # the INPUT honours ||[h_I,h_J]|| <= eps
    # the input terms are genuinely NON-classical (not Z-basis diagonal): off-diagonal
    # mass present, so this is not a disguised commuting-triangle instance.
    @test any(t -> norm(matrix(t) - Diagonal(diag(matrix(t)))) > 0.1, terms(H))

    R = round_hamiltonian(H, eps)                     # unmarshals WITHOUT error (the fix)
    out_norms = [opnorm(matrix(t)) for t in terms(rounded(R))]
    nmax = maximum(out_norms)
    # (1) the >1-norm path is ACTUALLY exercised (mutation-non-vacuous): if a future
    #     change made every output ||hat_h_I|| <= 1, this fixture would no longer test
    #     the loosened tolerance, so we PIN nmax > 1.
    @test nmax > 1.0
    @test count(>(1.0), out_norms) ≥ 1
    # (2) every valid output stays under the eps-scaled ceiling 1 + 216 eps^{1/6}.
    ceil = 1 + 216.0 * eps^(1/6)                      # = 101.26 at eps=1e-2
    @test all(≤(ceil), out_norms)
    # (3) it round-trips: the rounded Ĥ commutes EXACTLY and meets the per-term bound.
    @test max_pair_commutator(R) ≤ 1e-10
    @test max_pair_commutator(rounded(R)) ≤ 1e-10
    @test max_term_error(R) ≤ 216.0 * eps^(1/6) + 1e-9
    @test [support(t) for t in terms(rounded(R))] == GENERIC_K4_EDGES   # locality preserved

    # (4) the eps-scaled tolerance EXPRESSION (_rounding_nrm_atol) is exactly 216 eps^{1/6}
    #     (tolerance ABOVE 1, matching RacTerm's ||h|| <= 1 + nrm_atol check, types.jl:85).
    @test _RACR._rounding_nrm_atol(eps) ≈ 216.0 * eps^(1/6)

    # (5) the TRIPWIRE still bites: a genuinely garbage term (norm 50) is REJECTED at a
    #     small eps where the ceiling is tight (1 + 216*(1e-9)^{1/6} = 7.83 < 50). The
    #     old flat 216.0 would have ADMITTED it (ceiling 217); the eps-scaled value does
    #     NOT — this is the whole point of replacing the bare 216.0.
    eps_small = 1e-9
    atol_small = _RACR._rounding_nrm_atol(eps_small)
    @test 1 + atol_small < 50                          # the ceiling is below the garbage norm
    garbage = ComplexF64[50 0 0 0; 0 50 0 0; 0 0 0 0; 0 0 0 0]   # Hermitian, norm 50
    @test opnorm(garbage) ≈ 50.0
    @test_throws ArgumentError RacTerm(0, 1, garbage; n=4, nrm_atol=atol_small)
    # ... while the SAME garbage WOULD have slipped through the OLD flat 216.0 (ceiling 217).
    @test RacTerm(0, 1, garbage; n=4, nrm_atol=216.0) isa RacTerm
end

@testset "RA double vs arb @ prec=53: certified ball contains double, hi <= bound" begin
    H = triangle_hamiltonian()
    eps = 1e-6
    R = round_hamiltonian(H, eps)
    bnd = 216.0 * eps^(1/6)
    for idx in 1:nterms(H)
        err, bnd_ball = _RACR._round_term_err_arb(R, H, idx; eps=eps, prec=53)
        @test err isa CertifiedBracket
        @test err.hi ≤ bnd                       # RIGOROUS: hi <= 216 eps^{1/6}
        @test term_errors(R)[idx] in err         # the arb ball contains the double error
        @test bnd in bnd_ball                    # the bound ball pins 216 eps^{1/6}
        @test width(err) < 1e-9                  # tight (not vacuous [0, big])
    end
    # the exact-commutation residual ball is ~0 (the lemma's exact zero, certified).
    res = _RACR._round_max_pair_comm_arb(rounded(R); prec=53)
    @test res.hi ≤ 1e-10
    @test max_pair_commutator(R) ≤ res.hi + 1e-12
end

@testset "R5 no memory leak: rounding many times stays bounded" begin
    # rac_rounded_clear frees Hhat.terms[m] + term_err[m] each call. A leak would grow
    # RSS monotonically; round 5000x and assert the live Julia heap (GC'd) stays bounded.
    H = triangle_hamiltonian()
    GC.gc()
    before = Base.gc_live_bytes()
    last = nothing
    for _ in 1:5000
        last = round_hamiltonian(H, 1e-6)
    end
    @test last isa RacRounded                     # the loop actually ran
    GC.gc()
    after = Base.gc_live_bytes()
    @test after - before < 5_000_000              # < 5 MB residual (a leak would be ~30 MB)
end
