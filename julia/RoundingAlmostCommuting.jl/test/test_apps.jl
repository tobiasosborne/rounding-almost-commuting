# test_apps.jl — the Section-6 APPLICATION-verb cross-check suite (bead rac-8f7.8,
# fixtures consolidated under rac-8f7.10 — uses the shared triangle_hamiltonian /
# commuting_triangle / noncommuting_hamiltonian from fixtures.jl).
# Asserts the Julia bindings reproduce the application cores of §6: the ACLH->CLH
# reduction (thm:aclh-to-clh-reduction, main.tex:1881), NP-containment
# (corollary:NP-Containment, main.tex:1896), the Gibbs reduction (thm:gibbs-reduction,
# main.tex:1935), the e^{iHt}=prod e^{ih_i t} factorization oracle (lem:com-ham-fast,
# main.tex:1959), and the H = Ĥ + Δ decomposition (sketch:ham-sim, main.tex:1975).
#
# Cross-checks (Rule 5/7 — every assertion checks a paper bound, an oracle value, or a
# named guard at the hypothesis boundary; NO "runs without errors"):
#   A0  the isbits C-struct mirrors (_CNpc/_CGibbs/_CComham/_CHamsim) match the gcc
#       offsetof probe byte-for-byte, and each value-type's FIELD NAMES match the C
#       struct (the acceptance "each value-type's fields match the C struct").
#   A1  NPC on a gamma >> 432 eps^{1/6} instance: in_np == true, margin >= 0, the
#       reduced Ĥ commutes (max_pair_comm ~ 0). NON-VACUITY: a gamma below the
#       threshold flips in_np to false with margin < 0.
#   A2  GIBBS on a small fixture under eq:paramrters: param_ok == true and the
#       measured gibbs_dist <= total_err (the delta/2 + Capel budget); the Capel
#       inequality gibbs_dist <= capel_rhs holds on the witness.
#   A3  COMHAM on a COMMUTING input: residual ~ 0 (the exact e^{iHt}=prod oracle).
#       NON-VACUITY: a NON-commuting input yields residual >> 0 and commuting == false.
#   A4  ACLH: gammap == gamma - 432 eps^{1/6}, the shift <= 216 m eps^{1/6}, the
#       reduced Ĥ commutes; the eps=0 boundary is the identity reduction.
#   A5  HAMSIM: alpha_B <= bound_B = 216 m eps^{1/6}, alpha_A <= bound_A, the
#       decomposition residual ~ 0, and H = Ĥ + Δ per term (the exact subtraction).
#   A6  gate-count estimates have the documented SHAPE (grow in m; shrink as eps/delta
#       shrink) and gibbs_trace_norm matches exact eigenvalue sums.
#   A7  hypothesis guards throw ArgumentError BEFORE the ccall (keep-the-abort-out-of-
#       Julia: the C cores SIGABRT on violated hypotheses, which kills the session).
#
# Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra` from runtests.jl.

const _RACA = RoundingAlmostCommuting

# --- deterministic 2x2 building blocks (aliased to the shared fixtures, fixtures.jl) ---
const _AX  = FX
const _AY  = FY
const _AZ  = FZ
const _AI2 = FI2
const _AP0 = FP0
const _AP1 = FP1

# The shared fixtures (fixtures.jl): the §A3 worked triangle (main.tex:748,
# eps-almost commuting), the EXACTLY-commuting triangle, and the NON-commuting
# discriminator (comham non-vacuity). Aliased to the local names this suite uses.
_app_triangle()    = triangle_hamiltonian()
_app_commuting()   = commuting_triangle()
_app_noncommuting() = noncommuting_hamiltonian()

@testset "A0 C-struct ABI layout + value-type field fidelity" begin
    # The isbits mirrors MUST match the C records byte-for-byte (gcc offsetof probe,
    # 2026-06-16). A drift is a silent marshalling corruption.
    @test sizeof(_RACA._CNpc) == 48
    @test [fieldoffset(_RACA._CNpc, i) for i in 1:6] == UInt[0, 8, 16, 24, 32, 40]
    @test sizeof(_RACA._CGibbs) == 56
    @test [fieldoffset(_RACA._CGibbs, i) for i in 1:7] == UInt[0, 8, 16, 24, 32, 40, 48]
    @test sizeof(_RACA._CComham) == 32
    @test [fieldoffset(_RACA._CComham, i) for i in 1:4] == UInt[0, 8, 16, 24]
    @test sizeof(_RACA._CHamsim) == 104
    @test [fieldoffset(_RACA._CHamsim, i) for i in 1:7] == UInt[0, 48, 64, 72, 80, 88, 96]
    @test all(isbitstype, (_RACA._CNpc, _RACA._CGibbs, _RACA._CComham, _RACA._CHamsim))
    # The PUBLIC value-types mirror the C struct field names VERBATIM (acceptance:
    # "each value-type's fields match the C struct"). Same names, same order.
    @test fieldnames(RacNpc) == (:in_np, :gamma, :gammap, :thr, :margin, :max_pair_comm)
    @test fieldnames(RacGibbs) == (:param_ok, :rounding_err, :round_bound, :capel_rhs,
                                   :gibbs_dist, :total_err, :delta)
    @test fieldnames(RacComham) == (:residual, :max_pair_comm, :commuting, :t)
    @test fieldnames(RacHamsim) == (:Hhat, :Delta, :alpha_A, :alpha_B, :bound_B,
                                    :bound_A, :decomp_resid)
    # The C int fields map to Julia Bool in the value-types (in_np/param_ok/commuting).
    @test fieldtype(RacNpc, :in_np) == Bool
    @test fieldtype(RacGibbs, :param_ok) == Bool
    @test fieldtype(RacComham, :commuting) == Bool
end

@testset "A1 NPC: gamma >> 432 eps^{1/6} => in_np, margin >= 0 (ACCEPTANCE)" begin
    H = _app_triangle()
    eps = 1e-9                                  # eps^{1/6} = 1e-1.5 ~ 0.0316
    # m = 3; gamma = (b-a)/m. Pick a wide promise so gamma = 20 >> 432 eps^{1/6} ~ 13.66.
    a, b = 0.0, 60.0
    thr = poly_threshold(3, 1.0)                # 1/3 (the 1/poly(n) admissibility floor)
    @test thr ≈ 1/3
    v = in_np(H, eps, a, b, thr)
    @test v isa RacNpc
    @test v.in_np == true                       # ACCEPTANCE: in_np = true
    @test v.margin ≥ 0                          # ACCEPTANCE: margin >= 0
    @test v.gamma ≈ (b - a) / nterms(H)         # gamma = (b-a)/m = 20
    @test v.gammap ≈ v.gamma - 432 * eps^(1/6)  # §A6: the constant is 432, not 216
    @test v.margin ≈ v.gammap - v.thr
    @test v.max_pair_comm ≤ 1e-10               # reduced Ĥ commutes (NP-witness exists)
    # NON-VACUITY: a NARROW promise (gamma below the threshold) flips the verdict.
    vn = in_np(H, eps, 0.0, 0.9, thr)           # gamma = 0.3, gammap = 0.3 - 13.66 < 0
    @test vn.in_np == false
    @test vn.margin < 0                          # gammap < thr
end

@testset "A2 GIBBS: param_ok + gibbs_dist within total_err (ACCEPTANCE)" begin
    H = _app_triangle()
    # eq:paramrters 216 m eps^{1/6} <= ln(1+delta/2)/2beta needs eps tiny AND beta
    # small (the round_bound 216·3·eps^{1/6} must fit under ln(1.45)/0.02). At
    # eps=1e-18: eps^{1/6}=1e-3, round_bound=0.648; cap=ln(1.45)/0.02=18.6 -> param_ok.
    eps, beta, delta = 1e-18, 0.01, 0.9
    G = gibbs_reduction(H, eps, beta, delta)
    @test G isa RacGibbs
    @test G.param_ok == true                    # ACCEPTANCE: param_ok
    @test G.gibbs_dist ≤ G.total_err            # ACCEPTANCE: gibbs_dist within total_err
    @test G.delta ≈ delta
    @test G.round_bound ≈ 216 * nterms(H) * eps^(1/6)   # 216 m eps^{1/6}
    @test G.rounding_err ≤ G.round_bound + 1e-9 # eq:rounding-error
    # The Capel half of the budget: gibbs_dist <= capel_rhs = e^{2 beta ‖H-Ĥ‖} - 1
    # (prop:continuity, VERIFIED on this witness).
    @test G.gibbs_dist ≤ G.capel_rhs + 1e-12
    @test G.total_err ≈ delta / 2 + G.capel_rhs
    @test G.total_err ≤ delta                   # the delta/2 + delta/2 accounting
end

@testset "A3 COMHAM: residual ~0 on commuting input (ACCEPTANCE), >>0 otherwise" begin
    Hc = _app_commuting()
    C, U = comham_factorize(Hc, 0.7; require_commuting=true)
    @test C isa RacComham
    @test C.residual ≤ 1e-9                     # ACCEPTANCE: residual ~0 when input commutes
    @test C.max_pair_comm ≤ 1e-10
    @test C.commuting == true
    @test C.t ≈ 0.7
    @test size(U) == (8, 8)                     # the 2^3 product unitary
    @test U * U' ≈ I(8) atol=1e-9               # genuine unitary (the simulated e^{iHt})
    # NON-VACUITY: a NON-commuting input yields residual >> 0 and commuting == false
    # (the oracle DISTINGUISHES commuting from non-commuting H).
    Cn, _ = comham_factorize(_app_noncommuting(), 0.7; require_commuting=false)
    @test Cn.commuting == false
    @test Cn.residual > 1e-2                     # the factorization FAILS for non-commuting H
    @test Cn.max_pair_comm > 1e-2
end

@testset "A4 ACLH: gammap = gamma - 432 eps^{1/6}, shift <= 216 m eps^{1/6}" begin
    H = _app_triangle()
    eps, a, b = 1e-9, 0.0, 60.0
    A = aclh_to_clh(H, eps, a, b)
    @test A isa RacAclh
    m = nterms(H)
    @test A.gammap ≈ (b - a) / m - 432 * eps^(1/6)   # §A6
    @test A.ap ≈ a + 216 * m * eps^(1/6)             # YES floor rises
    @test A.bp ≈ b - 216 * m * eps^(1/6)             # NO ceiling drops
    @test A.shift ≤ 216 * m * eps^(1/6) + 1e-9       # fact:weyl-corollary
    @test max_pair_commutator(rounded(A)) ≤ 1e-10    # reduced Ĥ commutes exactly
    # eps=0 boundary: the identity reduction (Ĥ = H, thresholds unchanged, shift 0).
    A0 = aclh_to_clh(_app_commuting(), 0.0, 0.0, 5.0)
    @test A0.shift ≤ 1e-12                            # |dlambda_min| = 0 (Ĥ = H)
    @test A0.ap ≈ 0.0                                 # a + 216 m·0 = a (no inward move)
    @test A0.bp ≈ 5.0                                 # b - 216 m·0 = b
    @test A0.gammap ≈ (5.0 - 0.0) / nterms(_app_commuting())   # gammap = gamma (identity)
end

@testset "A5 HAMSIM: alpha_B <= bound_B, decomposition exact" begin
    H = _app_triangle()
    eps = 1e-9
    S = hamsim_decompose(H, eps)
    @test S isa RacHamsim
    m = nterms(H)
    @test S.bound_B ≈ 216 * m * eps^(1/6)            # the alpha_B ceiling
    @test S.alpha_B ≤ S.bound_B + 1e-9               # eq:rounding-error
    @test S.alpha_A ≤ S.bound_A + 1e-9               # §F5: alpha_A <= m(1+216 eps^{1/6})
    @test S.bound_A ≈ m * (1 + 216 * eps^(1/6))
    @test S.decomp_resid ≤ 1e-9                       # H = Ĥ + Δ (exact subtraction)
    @test nterms(S.Delta) == m                        # Δ has the input supports
    @test [support(t) for t in terms(S.Delta)] == [support(t) for t in terms(H)]
    @test max_pair_commutator(rounded(S)) ≤ 1e-10     # the "fast" part Ĥ commutes
    # rounded(S) is the RacRounded "fast" part; rounded(rounded(S)) is its
    # RacHamiltonian Ĥ (the term list). H = Ĥ + Δ per term: h_I = ĥ_I + Δ_I (the
    # exact subtraction Δ_I = h_I - ĥ_I, rac_hamsim.c:82).
    Hhat = rounded(rounded(S))
    @test nterms(Hhat) == m
    for k in 1:m
        h = matrix(terms(H)[k])
        hhat = matrix(terms(Hhat)[k])
        d = matrix(terms(S.Delta)[k])
        @test h ≈ hhat + d atol=1e-10
    end
end

@testset "A6 gate-count shapes + trace norm exact values" begin
    # SK gate count (rac_comham.h:180): positive, grows in m, grows as delta shrinks.
    g = comham_sk_gate_count(3, 0.01, 1.0)
    @test g > 0
    @test comham_sk_gate_count(6, 0.01, 1.0) > comham_sk_gate_count(3, 0.01, 1.0)
    @test comham_sk_gate_count(3, 1e-4, 1.0) > comham_sk_gate_count(3, 0.01, 1.0)
    # Low-Wiebe gate complexity (rac_hamsim.h:136): positive; grows in m, T_block, t;
    # SHRINKS as eps shrinks (the headline feature — scales in the commutator error).
    @test hamsim_gate_complexity(3, 2, 1e-6, 1.0) > 0
    @test hamsim_gate_complexity(6, 2, 1e-6, 1.0) > hamsim_gate_complexity(3, 2, 1e-6, 1.0)
    @test hamsim_gate_complexity(3, 5, 1e-6, 1.0) > hamsim_gate_complexity(3, 2, 1e-6, 1.0)
    @test hamsim_gate_complexity(3, 2, 1e-9, 1.0) < hamsim_gate_complexity(3, 2, 1e-6, 1.0)
    # trace norm ‖A‖₁ = Σ|μ_k| (rac_gibbs.h:152): exact eigenvalue sums.
    @test gibbs_trace_norm(ComplexF64[1 0; 0 -2]) ≈ 3.0   # |1| + |-2|
    @test gibbs_trace_norm(_AX) ≈ 2.0                     # eigenvalues ±1
    @test gibbs_trace_norm(_AI2) ≈ 2.0                    # |1| + |1|
    # Capel continuity sanity (prop:continuity): margin 0 on an identical pair.
    Hc = _app_commuting()
    @test gibbs_continuity_check(Hc, Hc, 0.5) ≈ 0.0 atol=1e-10
    @test gibbs_continuity_check(Hc, Hc, 0.5) ≥ 0       # nonnegative margin
end

@testset "A7 hypothesis guards throw BEFORE the ccall (no SIGABRT)" begin
    H = _app_triangle(); Hc = _app_commuting()
    # in_np: a < b, thr > 0, 0 <= eps <= 1.
    @test_throws ArgumentError in_np(H, 1e-9, 5.0, 1.0, 0.1)   # a >= b
    @test_throws ArgumentError in_np(H, 1e-9, 0.0, 1.0, 0.0)   # thr <= 0
    @test_throws ArgumentError in_np(H, 1.5, 0.0, 1.0, 0.1)    # eps > 1
    # aclh_to_clh: a < b.
    @test_throws ArgumentError aclh_to_clh(H, 1e-9, 5.0, 1.0)
    # gibbs_reduction: beta > 0, delta > 0.
    @test_throws ArgumentError gibbs_reduction(H, 1e-9, -1.0, 0.5)
    @test_throws ArgumentError gibbs_reduction(H, 1e-9, 0.5, 0.0)
    # hamsim_decompose: STRICT eps > 0 (routes through the headline round).
    @test_throws ArgumentError hamsim_decompose(H, 0.0)
    @test_throws ArgumentError hamsim_decompose(H, 1.5)
    # poly_threshold / sk_gate_count / gate_complexity scalar guards.
    @test_throws ArgumentError poly_threshold(0, 1.0)          # n >= 1
    @test_throws ArgumentError poly_threshold(3, 0.0)          # c > 0
    @test_throws ArgumentError comham_sk_gate_count(0, 0.01, 1.0)   # m >= 1
    @test_throws ArgumentError hamsim_gate_complexity(3, 2, 0.0, 1.0)  # eps > 0
    # NON-VACUITY: a well-formed call does NOT throw (the guards fire on the args only).
    @test in_np(Hc, 1e-9, 0.0, 60.0, 0.1) isa RacNpc
    @test aclh_to_clh(Hc, 0.0, 0.0, 5.0) isa RacAclh           # eps=0 boundary accepted
end
