# types_rounded.jl — the rounded-OUTPUT value-type RacRounded (rac_rounded_t,
# rac_round.h:108-117) + its accessors. Split out of types.jl (house Rule 10,
# ≤200 LOC) by concern: types.jl holds the INPUT types (RacTerm, RacHamiltonian),
# this file the OUTPUT type + the Law-3 certification fields. References
# RacHamiltonian (as a field type) and nterms, so it is included AFTER types.jl.
# Same conventions: immutable struct, validating inner constructor (Rule 4),
# accessors next to the type, NO ccall.

# ============================================================================
# RacRounded — the rounded output Ĥ + Law-3 certification (rac_rounded_t,
# rac_round.h:108-117)
# ============================================================================

"""
    RacRounded(Hhat, term_err, bound, max_term_err, max_pair_comm)

The rounded exactly-commuting output `Ĥ = Σ ĥ_{s,r}` plus the Law-3 certification
data. Mirrors the C struct

    typedef struct {
        rac_hamiltonian_t Hhat;   double *term_err;  double bound;
        double max_term_err;      double max_pair_comm;
    } rac_rounded_t;                                       (rac_round.h:108-117)

returned by `rac_round_hamiltonian_d` (rac_round.h:132). `Hhat` preserves
locality (same `s, r` per term). Fields:
  * `Hhat`          — the rounded terms `ĥ_{s,r}`, same supports as the input;
  * `term_err`      — length-`m` realized `‖ĥ_I − h_I‖` (rac_round.h:113);
  * `bound`         — `216 eps^{1/6}`, the per-term/total spec
                      (eq:overall-rounding-term-error, main.tex:1619);
  * `max_term_err`  — `max_I ‖ĥ_I − h_I‖` (≤ `bound`, asserted; rac_round.h:115);
  * `max_pair_comm` — `max_{I,J} ‖[ĥ_I, ĥ_J]‖` (~0, the headline guarantees this
                      is EXACTLY 0; eq:exact-commutation, main.tex:1615;
                      rac_round.h:116).

Validation (Rule 4): `length(term_err) == nterms(Hhat)`; the recomputed
`max_term_err`/`max_pair_comm` are NOT re-derived here (this is the value-type;
the certified re-derivation is the arb path) but the invariants
`max_term_err ≤ bound + atol` (eq:overall-rounding-term-error) and
`max_term_err == max(term_err)` are asserted so a corrupted C return fails loud.
"""
struct RacRounded
    Hhat::RacHamiltonian                # the rounded terms ĥ_{s,r}  (rac_rounded_t.Hhat)
    term_err::Vector{Float64}           # realized ‖ĥ_I − h_I‖        (rac_rounded_t.term_err)
    bound::Float64                      # 216 eps^{1/6}               (rac_rounded_t.bound)
    max_term_err::Float64               # max_I ‖ĥ_I − h_I‖           (rac_rounded_t.max_term_err)
    max_pair_comm::Float64              # max_{I,J} ‖[ĥ_I, ĥ_J]‖      (rac_rounded_t.max_pair_comm)
    # Validating inner constructor. Inner so an exact-type 5-tuple call
    # RacRounded(::RacHamiltonian, ::Vector{Float64}, ::Float64, ::Float64,
    # ::Float64) does not bypass validation via an auto-generated default.
    function RacRounded(Hhat::RacHamiltonian, term_err::AbstractVector{<:Real},
                        bound::Real, max_term_err::Real, max_pair_comm::Real; atol::Real=1e-9)
        length(term_err) == nterms(Hhat) || throw(DimensionMismatch(
            "RacRounded: term_err has length $(length(term_err)), expected m=$(nterms(Hhat)) " *
            "(one per term, rac_round.h:113)"))
        te = Vector{Float64}(term_err)
        mte = Float64(max_term_err)
        bd = Float64(bound)
        isempty(te) || abs(mte - maximum(te)) ≤ atol || throw(ArgumentError(
            "RacRounded: max_term_err=$mte ≠ max(term_err)=$(maximum(te)) (rac_round.h:113-115)"))
        mte ≤ bd + atol || throw(ArgumentError(
            "RacRounded: max_term_err=$mte > bound=$bd = 216 eps^{1/6} " *
            "(eq:overall-rounding-term-error violated, main.tex:1619)"))
        return new(Hhat, te, bd, mte, Float64(max_pair_comm))
    end
end

"""
    rounded(R::RacRounded) -> RacHamiltonian

The rounded exactly-commuting Hamiltonian `Ĥ` (`rac_rounded_t.Hhat`).
"""
rounded(R::RacRounded) = R.Hhat

"""
    term_errors(R::RacRounded) -> Vector{Float64}

The length-`m` realized per-term errors `‖ĥ_I − h_I‖` (`rac_rounded_t.term_err`).
"""
term_errors(R::RacRounded) = R.term_err

"""
    bound(R::RacRounded) -> Float64

The per-term / total spec `216 eps^{1/6}` (`rac_rounded_t.bound`;
eq:overall-rounding-term-error, main.tex:1619).
"""
bound(R::RacRounded) = R.bound

"""
    max_term_error(R::RacRounded) -> Float64

The largest realized per-term error `max_I ‖ĥ_I − h_I‖` (≤ `bound`;
`rac_rounded_t.max_term_err`).
"""
max_term_error(R::RacRounded) = R.max_term_err

"""
    max_pair_commutator(R::RacRounded) -> Float64

The exact-commutation residual `max_{I,J} ‖[ĥ_I, ĥ_J]‖` (~0; the headline
guarantees this is EXACTLY 0; `rac_rounded_t.max_pair_comm`;
eq:exact-commutation, main.tex:1615).
"""
max_pair_commutator(R::RacRounded) = R.max_pair_comm
