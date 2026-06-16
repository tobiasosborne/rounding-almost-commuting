# api_apps.jl — the HIGH-LEVEL idiomatic verbs over the Section-6 APPLICATIONS, the
# layer humans and agents touch. Reads like the paper (mirror of the sibling
# ../almost-idempotent-channels/.../api.jl verb style):
#
#     A = aclh_to_clh(H, eps, a, b)          # thm:aclh-to-clh-reduction (main.tex:1881)
#     v = in_np(H, eps, a, b, thr)           # corollary:NP-Containment (main.tex:1896)
#     G = gibbs_reduction(H, eps, beta, δ)   # thm:gibbs-reduction      (main.tex:1935)
#     C, U = comham_factorize(H, t)          # lem:com-ham-fast         (main.tex:1959)
#     S = hamsim_decompose(H, eps)           # sketch:ham-sim           (main.tex:1975)
#
# Built on the ccall_apps.jl internal wrappers and the value-types (types_apps.jl).
# This file holds the REDUCTION/COMPLEXITY verbs (aclh_to_clh, in_np, poly_threshold)
# and the shared keep-the-abort-out-of-Julia guards; the SAMPLING/SIMULATION verbs
# (gibbs_reduction, comham_factorize, hamsim_decompose, …) live in api_apps_sim.jl
# (split for the 200-LOC house limit, Rule 10), included AFTER this file so they can
# reuse the guards defined here. bead rac-8f7.8.
#
# KEEP-THE-ABORT-OUT-OF-JULIA (Rule 4; mirror of AIC basin.jl / api.jl). Each C core
# HARD-ASSERTS (SIGABRT, which KILLS the Julia session — Julia CANNOT catch a C abort)
# on every violated hypothesis. So each verb PRE-CHECKS the scalar hypotheses in
# Julia and throws a clean ArgumentError FIRST, before crossing the ABI. The term
# invariants (Hermitian, ‖h‖<=1, 0<=s<r<n) are already enforced by the RacTerm /
# RacHamiltonian value-type constructors; the eps/a/b/thr/beta/delta/n bounds are the
# call-argument hypotheses the value-types do NOT capture, so they are guarded here.
#
# The pairwise eps-almost-commuting hypothesis (‖[h_I,h_J]‖ <= eps) is the CALLER'S
# contract; it is NOT verified here (nor by the C cores). Construct instances that
# provably satisfy it (e.g. commuting terms, or the worked triangle of main.tex:748).

# The assembly cap RAC_ACLH_MAX_QUBITS (rac_aclh.h:101): the application cores assemble
# the full 2^n Hermitian for the lambda_min / Gibbs / unitary cross-checks, capped at
# n <= 4 (2^n <= 16). A larger n is a C abort; guard it in Julia.
const _APP_MAX_QUBITS = 4

# Re-assert the term hypotheses (Hermitian / ‖h‖<=1 / support) in Julia, so a
# malformed term throws instead of SIGABRT-ing in the composed rac_round driver. The
# value-type constructors already enforce these; this re-asserts for defense-in-depth
# and to name the offending term in the same idiom as the scalar guards (reuses
# api.jl's _assert_round_hypotheses).
function _assert_app_qubits(H::RacHamiltonian)
    n = nqubits(H)
    (1 ≤ n ≤ _APP_MAX_QUBITS) || throw(ArgumentError(
        "n=$n out of range 1..$_APP_MAX_QUBITS: the application cores assemble the " *
        "full 2^n Hermitian (RAC_ACLH_MAX_QUBITS, rac_aclh.h:101); the C core would abort."))
    nterms(H) ≥ 1 || throw(ArgumentError("H has no terms (need m ≥ 1)"))
    return nothing
end

# Guard 0 <= eps <= 1 (the theorem range, main.tex:1882). NOTE: unlike the headline
# round_hamiltonian (which requires the STRICT 0 < eps), the applications honor the
# full [0,1] range — eps=0 is the identity-reduction boundary (the C cores special-case
# it, e.g. rac_aclh.c:36, rac_gibbs.c:44), so eps=0 must NOT be rejected here.
function _assert_app_eps(eps::Float64)
    (0 ≤ eps ≤ 1) || throw(ArgumentError(
        "need 0 ≤ eps ≤ 1, got eps=$eps (the theorem range, main.tex:1882; " *
        "the C core would abort the session otherwise)"))
    return nothing
end

# ===========================================================================
# aclh_to_clh — the (gamma,eps)-2-ACLH -> (gamma')-2-CLH reduction
# ===========================================================================

"""
    aclh_to_clh(H::RacHamiltonian, eps, a, b) -> RacAclh

The linear-time reduction `(gamma, eps)-2-ACLH -> (gamma')-2-CLH` of
thm:aclh-to-clh-reduction (main.tex:1881): round the eps-almost-commuting `H` to the
EXACTLY COMMUTING `Ĥ` and shift the promise thresholds, with VERBATIM
`gamma' = gamma - 432 eps^{1/6}` (main.tex:1882; the constant DOUBLES 216 -> 432
because both thresholds move inward by `216 m eps^{1/6}`, §A6). Returns a
[`RacAclh`](@ref) carrying `Ĥ` (`rounded`), the shifted thresholds `ap = a + 216 m
eps^{1/6}`, `bp = b - 216 m eps^{1/6}`, the reduced `gammap`, and the realized
`shift = |lambda_min(Ĥ) - lambda_min(H)|` certified `<= 216 m eps^{1/6}` (via
fact:weyl-corollary).

HYPOTHESES (guarded in Julia first; the C core aborts otherwise, rac_aclh.h:79):
`0 ≤ eps ≤ 1`, `a < b` (defn:k-LH promise), `1 ≤ n ≤ 4`. At `eps = 0` the map is the
identity (`Ĥ = H`, `ap = a`, `bp = b`, `gammap = gamma`, `shift = 0`).
"""
function aclh_to_clh(H::RacHamiltonian, eps::Real, a::Real, b::Real)::RacAclh
    e = Float64(eps); av = Float64(a); bv = Float64(b)
    _assert_app_eps(e); _assert_app_qubits(H)
    av < bv || throw(ArgumentError(
        "aclh_to_clh: need a < b (defn:k-LH promise), got a=$av, b=$bv (rac_aclh.h:80)"))
    e == 0 || _assert_round_hypotheses(H)
    return _aclh_to_clh(H, e, av, bv)
end

# ===========================================================================
# in_np — the NP-containment decision
# ===========================================================================

"""
    in_np(H::RacHamiltonian, eps, a, b, thr) -> RacNpc

The NP-containment decision of corollary:NP-Containment (main.tex:1896): the
`(gamma, eps)-2-ACLH` instance `(H, a, b)` is in NP when
`gamma - 432 eps^{1/6} >= thr` for the `1/poly(n)` admissibility threshold `thr`
(main.tex:1898). Runs the reduction (thm:aclh-to-clh-reduction), re-certifies the
reduced `Ĥ` commutes exactly (the NP-witness-existence precondition the EXTERNAL
Bravyi-Vyalyi thm:clh-in-np consumes, main.tex:1186), and decides `gammap >= thr`.
Returns a [`RacNpc`](@ref) carrying `in_np`, `gamma`, `gammap`, `thr`, the decision
`margin = gammap - thr` (`>= 0` iff `in_np`), and `max_pair_comm` (~0).

For the common `n^{-c}` threshold family use [`poly_threshold`](@ref) to build `thr`.

HYPOTHESES (guarded first; C aborts otherwise, rac_npc.h:78): `0 ≤ eps ≤ 1`,
`a < b`, `thr > 0`, `1 ≤ n ≤ 4`. At `eps = 0` the reduction is the identity
(`gammap == gamma`), so the verdict reduces to `gamma >= thr`.
"""
function in_np(H::RacHamiltonian, eps::Real, a::Real, b::Real, thr::Real)::RacNpc
    e = Float64(eps); av = Float64(a); bv = Float64(b); t = Float64(thr)
    _assert_app_eps(e); _assert_app_qubits(H)
    av < bv || throw(ArgumentError(
        "in_np: need a < b (defn:k-LH promise), got a=$av, b=$bv (rac_npc.h:79)"))
    t > 0 || throw(ArgumentError(
        "in_np: need thr > 0 (a 1/poly(n) threshold is positive), got thr=$t (rac_npc.h:79)"))
    e == 0 || _assert_round_hypotheses(H)
    return _npc_in_np(H, e, av, bv, t)
end

"""
    poly_threshold(n::Integer, c::Real) -> Float64

The convenience `1/poly(n)` admissibility threshold `1/n^c` for the `n^{-c}` family
(rac_npc.h:135; the KKR relative-gap form `gamma = O(m^{-c})`, main.tex:1181). A
HELPER for the common family, not the only admissible `thr` — any `1/poly(n) > 0` is
valid. Asserts `n ≥ 1`, `c > 0`.
"""
function poly_threshold(n::Integer, c::Real)::Float64
    n ≥ 1 || throw(ArgumentError("poly_threshold: need n ≥ 1, got n=$n (rac_npc.h:131)"))
    Float64(c) > 0 || throw(ArgumentError("poly_threshold: need c > 0, got c=$c (rac_npc.h:131)"))
    return _npc_poly_threshold(n, c)
end
