# api_qubit.jl — the HIGH-LEVEL idiomatic verbs the PROOFS are written in: the two
# qubit-toolbox operators (pinch / snap) and the Section-4 local-to-global bridge
# (pauli_decompose / pauli_recompose). Split from api.jl for the 200-LOC house limit
# (Rule 10): api.jl holds the headline round_hamiltonian + the arb-path certifiers;
# this file the bare paper verbs over the internal ccall wrappers. bead rac-8f7.9.
#
# Built on the internal _pinch_2x2 / _snap_2x2 (ccall_qubit.jl, bead rac-8f7.4) and
# _pauli_decompose / _pauli_recompose (ccall_pauli.jl, bead rac-8f7.5). Each
# delegates to the internal wrapper, which already carries the keep-the-abort-out-of-
# Julia hypothesis pre-checks (Hermiticity, the gap precondition); see those files.

# ============================================================================
# pinch / snap — the two cleanest oracles in the paper (CLAUDE.md callout: EXACT
# EQUALITIES, not inequalities), surfaced bare over _pinch_2x2 / _snap_2x2.
# ============================================================================

"""
    pinch(A::AbstractMatrix, B::AbstractMatrix) -> Matrix{ComplexF64}

The pinching operator of def:pinching-operator (main.tex:1207-1216), VERBATIM:

    P_A(X) = Π X Π + (I−Π) X (I−Π)    for X ∈ C^{2×2}

where `A = λ_min Π + λ_max (I−Π)` is the spectral decomposition of the Hermitian
2×2 pivot `A` (Π the λ_min eigenspace projector). Returns the pinch of the GENERAL
2×2 `B` by `A`. `P_A(B)` commutes with `A` (`[P_A(B), A] = 0`) and realizes the
EXACT equality of thm:pinch (main.tex:1229-1234):

    ‖B − P_A(B)‖ = ‖[B, A]‖ / Δ(A),   Δ(A) = λ_max(A) − λ_min(A)

HYPOTHESES (pre-checked in Julia; the C core SIGABRTs otherwise — Julia cannot
catch a C abort): `A` Hermitian AND gapped `Δ(A) > 0` (the min-eigenspace
projector Π is unique only for a gapped pivot, paper/FINDINGS.md §C1;
rac_pinch.h:108-111). A non-Hermitian or degenerate `A` is a clean `ArgumentError`.
"""
function pinch(A::AbstractMatrix{<:Number}, B::AbstractMatrix{<:Number})::Matrix{ComplexF64}
    return _pinch_2x2(A, B)
end

"""
    snap(B::AbstractMatrix) -> Matrix{ComplexF64}

The snapping operation of def:snapping-operator (main.tex:1319-1324), VERBATIM:

    S : Herm(C^2) → Herm(C^2),   X ↦ S(X) := λ_max(X) I

the multiple of identity that commutes with EVERYTHING. Returns `S(B) = λ_max(B) I`
for the Hermitian 2×2 `B`. It realizes the EXACT equality of the snapping lemma
(main.tex:1326-1334):

    ‖B − S(B)‖ = λ_max(B) − λ_min(B) = Δ(B)

HYPOTHESES (pre-checked in Julia): `B` Hermitian (`S : Herm(C^2) → Herm(C^2)`,
rac_snap.h:38-40) — a non-Hermitian `B` is a clean `ArgumentError`. NO gap
precondition: a degenerate `B` snaps to itself with error 0. (The C return value
`λ_max(B)` is discarded here; use `_snap_2x2` for both.)
"""
function snap(B::AbstractMatrix{<:Number})::Matrix{ComplexF64}
    S, _ = _snap_2x2(B)
    return S
end

# ============================================================================
# The Section-4 local-to-global bridge verbs (pauli_decompose / pauli_recompose),
# surfaced bare over the internal _pauli_decompose / _pauli_recompose
# (ccall_pauli.jl, bead rac-8f7.5). An EXACT linear bijection — no precondition.
# ============================================================================

"""
    pauli_decompose(h::AbstractMatrix) -> Vector{Matrix{ComplexF64}}

The local Pauli decomposition of algebra-fact-pauli-decomposition (eqn:A-S-Alpha,
main.tex:1457-1459): the gapped-Pauli components of a 4×4 two-qubit term `h_{s,r}`
about qubit `s`, VERBATIM

    A_s^(a) = (1/2) Tr_r[(I_s ⊗ σ_r^(a)) h_{s,r}],   a = 0, 1, 2, 3

(σ^0 = I, σ^1 = X, σ^2 = Y, σ^3 = Z; the load-bearing 1/2 of paper/FINDINGS.md §B1).
Returns the length-4 vector `[A_s^(0), A_s^(1), A_s^(2), A_s^(3)]` of 2×2 component
matrices (0-indexed by position: `result[a+1] = A_s^(a)`). `h` is in the |i_s i_r>
basis, qubit `s` = HIGH bit (rac_pauli.h:36-39). EXACT linear extraction, no
spectral precondition; the inverse is [`pauli_recompose`](@ref).
"""
function pauli_decompose(h::AbstractMatrix{<:Number})::Vector{Matrix{ComplexF64}}
    return _pauli_decompose(h)
end

"""
    pauli_recompose(comps) -> Matrix{ComplexF64}

The EXACT inverse of [`pauli_decompose`](@ref): reassemble the 4×4 two-qubit term
from its four gapped-Pauli components (eqn:local-pauli-decomposition,
main.tex:1440), VERBATIM

    h = Σ_{a=0}^{3} A_s^(a) ⊗ σ_r^(a)

`comps` is a length-4 iterable of 2×2 matrices (the `A_s^(a)`, 0-indexed by
position). In the |i_s i_r> basis, qubit `s` = HIGH bit.
`pauli_recompose(pauli_decompose(h)) == h` to machine precision.
"""
function pauli_recompose(comps)::Matrix{ComplexF64}
    return _pauli_recompose(comps)
end
