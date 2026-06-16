# types_core.jl — the foundational rigorous scalar value-type CertifiedBracket,
# mirroring the arb path's certified balls. The arb symbols (rac_round.h:145-159,
# suffix _arb) return RIGOROUS two-sided enclosures everywhere — the per-term
# 216 eps^{1/6} error ball and the exact-commutation residual ball. This type is
# the Julia value-type those balls marshal into. Split out per house Rule 10
# (≤200 LOC); types.jl references it as a field type, so it is included FIRST.
# PURE JULIA, no ccall (this bead is the value-types only; the ccall verbs land
# with the C cores). Follows the sibling
# ../almost-idempotent-channels/julia/.../src/types_core.jl CertifiedBracket
# pattern verbatim (rename aic → rac).

# ============================================================================
# CertifiedBracket — the rigorous two-sided result type (arb path, _arb symbols)
# ============================================================================

"""
    CertifiedBracket{T<:AbstractFloat}

A RIGOROUS two-sided bracket `lo ≤ x ≤ hi` on a scalar: the arb path's certified
ball [midpoint ± radius] rounded OUTWARD to floating point (FLOOR lo / CEIL hi),
so the enclosure survives the arb → double conversion. The arb entry points
(rac_round.h:145-159) emit these for the certified per-term error
`‖ĥ_I − h_I‖ ≤ 216 eps^{1/6}` (eq:overall-rounding-term-error, main.tex:1619) and
the exact-commutation residual `‖[ĥ_I, ĥ_J]‖` (eq:exact-commutation,
main.tex:1615, the lemma's exact-zero residual).

Optional `value` is a point estimate (e.g. the double-path realized value) when
one is available; `nothing` for the solver-free / purely-certified brackets.
`label` names the quantity for `show` ("‖ĥ_I − h_I‖", "216 eps^{1/6}",
"‖[ĥ_I,ĥ_J]‖", …).

    CertifiedBracket(lo, hi; value=nothing, label="")

The inner constructor validates `lo ≤ hi` (else `ArgumentError`) and, when a
`value` is given, that it lies in `[lo-1e-9, hi+1e-9]` (a 1e-9 slack absorbs the
benign double-rounding of a point estimate against an outward-rounded bracket).
"""
struct CertifiedBracket{T<:AbstractFloat}
    lo::T
    hi::T
    value::Union{T,Nothing}
    label::String
    function CertifiedBracket(lo::T, hi::T; value=nothing, label::AbstractString="") where {T<:AbstractFloat}
        lo ≤ hi || throw(ArgumentError("CertifiedBracket: lo=$lo > hi=$hi (a bracket must have lo ≤ hi)"))
        v = value === nothing ? nothing : convert(T, value)
        v === nothing || (lo - 1e-9 ≤ v ≤ hi + 1e-9) ||
            throw(ArgumentError("CertifiedBracket: value=$v outside [$lo, $hi]"))
        new{T}(lo, hi, v, String(label))
    end
end

# Promote a mixed (lo, hi) pair to a common AbstractFloat type so
# CertifiedBracket(0, 1.0) and CertifiedBracket(0.0, 1) both work.
function CertifiedBracket(lo::Real, hi::Real; value=nothing, label::AbstractString="")
    T = float(promote_type(typeof(lo), typeof(hi)))
    vv = value === nothing ? nothing : convert(T, value)
    return CertifiedBracket(convert(T, lo), convert(T, hi); value=vv, label=label)
end

Base.in(x::Real, b::CertifiedBracket) = b.lo ≤ x ≤ b.hi
Base.minimum(b::CertifiedBracket) = b.lo
Base.maximum(b::CertifiedBracket) = b.hi

"""
    width(b::CertifiedBracket) -> AbstractFloat

The bracket width `hi − lo` — how tight (small) the certificate is.
"""
width(b::CertifiedBracket) = b.hi - b.lo

"""
    midpoint(b::CertifiedBracket) -> AbstractFloat

The bracket midpoint `(lo + hi) / 2`.
"""
midpoint(b::CertifiedBracket) = (b.lo + b.hi) / 2

"""
    value(b::CertifiedBracket) -> Union{AbstractFloat,Nothing}

The point estimate (e.g. the double-path realized value) if one was supplied,
else `nothing` (the purely-certified brackets carry no point estimate).
"""
value(b::CertifiedBracket) = b.value
