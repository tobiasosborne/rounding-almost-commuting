# api.jl — the HIGH-LEVEL idiomatic API: the verb humans and agents touch. Reads
# like the paper (mirror of the sibling ../almost-idempotent-channels/.../api.jl:140):
#
#     H = RacHamiltonian(n, [RacTerm(s, r, h), ...])   # the 2-local input
#     R = round_hamiltonian(H, eps)                    # thm:transforming-hamiltonian
#     rounded(R)              # the exactly-commuting Ĥ = Σ ĥ_{s,r}
#     max_term_error(R)       # max_I ‖ĥ_I − h_I‖ ≤ 216 eps^{1/6} (= bound(R))
#     max_pair_commutator(R)  # max_{I,J} ‖[ĥ_I, ĥ_J]‖ ≈ 0 (eq:exact-commutation)
#
# Built on the _round_hamiltonian / _max_pair_comm internal wrappers (ccall_round.jl,
# bead rac-8f7.6) and the J1 value-types (types.jl / types_rounded.jl). bead rac-8f7.6.
#
# KEEP-THE-ABORT-OUT-OF-JULIA (Rule 4, the load-bearing trap; mirror of AIC
# basin.jl). The C driver rac_round_hamiltonian_d HARD-ASSERTS (SIGABRT, which KILLS
# the Julia session — Julia CANNOT catch a C abort) on every violated hypothesis of
# thm:transforming-hamiltonian (main.tex:1605, rac_round.c:53-69):
#     0 < eps <= 1,  each term Hermitian,  ‖h_I‖ <= 1,  0 <= s < r < n.
# So round_hamiltonian PRE-CHECKS each in Julia and throws a clean ArgumentError
# FIRST. The RacHamiltonian / RacTerm constructors already enforce the term
# invariants (Hermitian, ‖h‖<=1, 0<=s<r<n; types.jl) — so a well-formed value type
# cannot trip the C term asserts — but we RE-ASSERT them here (defense in depth, and
# to name the offending term in the same idiom as the eps guard) before crossing the
# ABI. The eps bound is the one hypothesis the value types do NOT capture (eps is a
# call argument, not a stored field), so it is the primary guard.

# The thm:transforming-hamiltonian per-term tolerance the C side asserts each input
# term against (rac_round.c:44-46): Hermitian to 1e-9, ‖h‖ <= 1 + 1e-9.
const _ROUND_TERM_ATOL = 1e-9

# Re-assert the thm:transforming-hamiltonian term hypotheses (main.tex:1605) in
# Julia before the ccall, so a malformed term throws an ArgumentError instead of
# SIGABRT-ing the session in the C check_input_term. Names the offending term index.
function _assert_round_hypotheses(H::RacHamiltonian)
    n = nqubits(H)
    for (k, t) in enumerate(terms(H))
        (0 ≤ t.s < t.r < n) || throw(ArgumentError(
            "round_hamiltonian: term $k support (s=$(t.s), r=$(t.r)) violates " *
            "0 ≤ s < r < n=$n (rac_round.c:69; the C driver would abort)"))
        herm = opnorm(t.h - t.h')
        herm ≤ _ROUND_TERM_ATOL || throw(ArgumentError(
            "round_hamiltonian: term $k not Hermitian — ‖h − h'‖ = $herm > " *
            "$_ROUND_TERM_ATOL (h_I must be Hermitian, main.tex:1605; the C driver " *
            "would abort, rac_round.c:44)"))
        nrm = opnorm(t.h)
        nrm ≤ 1 + _ROUND_TERM_ATOL || throw(ArgumentError(
            "round_hamiltonian: term $k has ‖h‖ = $nrm > 1 (unit norm ‖h_I‖ ≤ 1 " *
            "required, main.tex:1605; the C driver would abort, rac_round.c:46)"))
    end
    return nothing
end

"""
    round_hamiltonian(H::RacHamiltonian, eps::Real) -> RacRounded

THE HEADLINE rounding of thm:transforming-hamiltonian (main.tex:1601): take a
2-local qubit Hamiltonian `H = Σ_{(s,r)∈E} h_{s,r}` whose terms pairwise
`eps`-almost commute (`‖[h_I, h_J]‖ ≤ eps`) and return a nearby EXACTLY commuting
2-local qubit Hamiltonian `Ĥ = Σ ĥ_{s,r}` with, VERBATIM (main.tex:1615-1621):

    [ĥ_I, ĥ_J] = 0                 (eq:exact-commutation)
    ‖ĥ_I − h_I‖ ≤ 216 eps^{1/6}    (eq:overall-rounding-term-error)
    ‖Ĥ − H‖    ≤ 216 m eps^{1/6}   (eq:rounding-error)

via the deterministic O(m) STEPS A,B,C,D (snap 2-local, snap 1-local, per-qubit
pivot selection, global pinch). The returned [`RacRounded`](@ref) carries the
rounded `Ĥ` (`rounded`), the realized per-term errors `‖ĥ_I − h_I‖`
(`term_errors`), the spec `bound = 216 eps^{1/6}` (`bound`), the largest realized
error `max_term_error` (≤ `bound`, asserted by the C driver and the value-type),
and the exact-commutation residual `max_pair_commutator` (≈ 0).

HYPOTHESES (asserted in Julia FIRST, before the ccall — the C driver aborts the
session otherwise, rac_round.c:53-69):
  * `0 < eps ≤ 1` (the §E3 parameter schedule needs it; rac_round.h:124-130) —
    `ArgumentError` otherwise (e.g. `eps ≤ 0` or `eps > 1`);
  * each term Hermitian and `‖h_I‖ ≤ 1`, `0 ≤ s < r < n` (main.tex:1605) — already
    enforced by the value-type constructors, re-asserted here naming the term.

The PAIRWISE `eps`-almost-commuting hypothesis (`‖[h_I, h_J]‖ ≤ eps`) is the
CALLER'S contract; it is NOT verified here (the C driver does not verify it either,
rac_round.h:130). Construct instances that provably satisfy it (e.g. commuting
terms with eps small, or the worked triangle of main.tex:748).

THE PIVOT DIVERGENCE (FINDINGS §A3, rac_round.h:63-71): the mechanical Case-2b
argmax pivots differ from the worked-triangle's HAND-CHOSEN pivots, so for the
triangle this verb reproduces a DIFFERENT, equally-valid rounding (exact
commutation + 216 eps^{1/6}) — not the published ĥ_{ij} verbatim. The published
terms are reproduced only by injecting the paper pivots (the C-level
rac_double_cheese_apply_d path).
"""
function round_hamiltonian(H::RacHamiltonian, eps::Real)::RacRounded
    e = Float64(eps)
    (e > 0 && e ≤ 1) || throw(ArgumentError(
        "round_hamiltonian: need 0 < eps ≤ 1, got eps=$e (the §E3 parameter " *
        "schedule eta_2=eps^{1/3}, eps_1=eps+16 eta_2 needs it; rac_round.h:124-130). " *
        "The C driver would abort the session otherwise (rac_round.c:53)."))
    nterms(H) ≥ 1 || throw(ArgumentError(
        "round_hamiltonian: H has no terms (need m ≥ 1; rac_round.c:55)"))
    _assert_round_hypotheses(H)
    return _round_hamiltonian(H, e)
end

"""
    max_pair_commutator(H::RacHamiltonian) -> Float64

The exact-commutation residual `max_{I,J} ‖[ĥ_I, ĥ_J]‖` (eq:exact-commutation,
main.tex:1615) of an ALREADY-rounded Hamiltonian, computed by the C oracle
`rac_round_max_pair_comm_d` (rac_round.h:143): terms sharing no qubit commute
trivially, terms sharing one qubit are lifted to 8×8, terms on the same pair stay
4×4. The headline guarantees this is EXACTLY 0 for the output of
[`round_hamiltonian`](@ref); exposed for the independent cross-check (distinct from
the value-type's stored `max_pair_commutator(::RacRounded)`).
"""
max_pair_commutator(H::RacHamiltonian)::Float64 = _max_pair_comm(H)

"""
    certify_term_error(R::RacRounded, H::RacHamiltonian, idx::Integer; eps, prec=128)
        -> (err::CertifiedBracket, bound::CertifiedBracket)

The RIGOROUS arb-path certificate of the per-term rounding error of
thm:transforming-hamiltonian (eq:overall-rounding-term-error, main.tex:1619): for
term `idx` (1-based) of an already-`round_hamiltonian`ed output `R` against the
input `H`, the certified ball `err` enclosing `‖ĥ_idx − h_idx‖` and the ball
`bound` enclosing `216 eps^{1/6}`. The certifier (`rac_round_term_err_arb`,
rac_round.h:151) asserts `err ≤ bound` rigorously, so `err.hi ≤ bound.hi ≈
216 eps^{1/6}` is a verified enclosure (the FLINT path is what CERTIFIES the
headline bound; the double path `term_errors(R)[idx]` lies INSIDE `err`).

`eps` must be the SAME `eps` passed to `round_hamiltonian` (it determines the
bound). `prec` is the arb working precision (128 bits default for slack over the
internal `err ≤ bound` assertion; 53 cross-checks the double path).
"""
function certify_term_error(R::RacRounded, H::RacHamiltonian, idx::Integer;
                            eps::Real, prec::Integer = _ARB_PREC_DEFAULT)
    return _round_term_err_arb(R, H, idx; eps=eps, prec=Int(prec))
end

"""
    certify_commutation(R::RacRounded; prec=128) -> CertifiedBracket

The RIGOROUS arb-path certificate of exact commutation (eq:exact-commutation,
main.tex:1615): the certified ball enclosing `max_{I,J} ‖[ĥ_I, ĥ_J]‖` of the
rounded `Ĥ` (`rac_round_max_pair_comm_arb`, rac_round.h:158). The headline
guarantees this is EXACTLY 0; the arb path certifies a ball with `hi ≈ 0` (tighter
than the double path's machine-noise residual `max_pair_commutator(R)`).

`prec` is the arb working precision (128 default).
"""
function certify_commutation(R::RacRounded; prec::Integer = _ARB_PREC_DEFAULT)
    return _round_max_pair_comm_arb(rounded(R); prec=Int(prec))
end
