# ccall_qubit.jl — the low-level @ccall wrappers over the Layer-0/1 2x2 qubit
# toolbox: the Hermitian spectral primitive (rac_qubit2x2.h), the PINCHING operator
# (rac_pinch.h, thm:pinch main.tex:1221), and the SNAPPING operator (rac_snap.h, the
# snapping lemma main.tex:1326). Split from ccall_round.jl to keep each file under
# the 200-LOC house limit (Rule 10). INTERNAL (underscore-prefixed, NOT exported);
# the public verbs (api.jl) are built on top. bead rac-8f7.4.
#
# WHAT THIS REALIZES (paper/src/main.tex, arXiv:2605.26096):
#   _herm_eig_2x2        the 2x2 Hermitian spectral decomposition A = λ_min Π +
#                        λ_max (I-Π) (main.tex:980-982) + the min-eigenspace
#                        projector Π (the pivot eigenbasis of thm:pinch).
#   _gap_2x2             Δ(A) = |λ_max − λ_min| (main.tex:983-985).
#   _opnorm_herm_2x2     ‖A‖ = max(|λ_min|,|λ_max|) for Hermitian A (main.tex:970-973).
#   _commutator_norm_2x2 ‖[A,B]‖ in OPERATOR norm (main.tex:993-997).
#   _pinch_2x2           P_A(B) = Π B Π + (I-Π) B (I-Π) (def:pinching-operator,
#                        main.tex:1213-1214) — the EXACT-equality oracle
#                        ‖B − P_A(B)‖ = ‖[B,A]‖/Δ(A) (thm:pinch, main.tex:1229-1234).
#   _snap_2x2            S(B) = λ_max(B) I (def:snapping-operator, main.tex:1322) —
#                        the EXACT-equality oracle ‖B − S(B)‖ = Δ(B) (snapping lemma,
#                        main.tex:1333-1334).
# These last two are the cleanest oracles in the paper (CLAUDE.md callout): EXACT
# EQUALITIES, not inequalities. test_qubit.jl asserts them to ~1e-12 on random gapped
# inputs, mirroring the C cross-check tests/test_pinch.c / test_snap.c.
#
# COMPLEX ABI (marshal.jl). librac uses interleaved C99 `double _Complex` buffers
# everywhere (rac.h:23-24); Julia's ComplexF64 has the identical (re,im) bit layout,
# so a length-4 Vector{ComplexF64} [A00,A01,A10,A11] (= _flatten_2x2) passes directly
# as Ptr{ComplexF64} — zero-copy, byte-exact. GC.@preserve guards every buffer across
# the ccall.
#
# KEEP-THE-ABORT-OUT-OF-JULIA (Rule 4, mirror of api.jl / ccall_round.jl). The C
# cores HARD-ASSERT (SIGABRT, which Julia CANNOT catch — it kills the session) their
# preconditions: the eig/gap/opnorm/pinch/snap routines assert A (and B for snap) is
# Hermitian (rac_qubit2x2.h:40-44, rac_pinch.h:108-109, rac_snap.h:38-40); pinch and
# the projector path additionally assert Δ(A) > 0 (rac_pinch.h:108-111,
# rac_qubit2x2.h:66). So these wrappers PRE-CHECK Hermiticity (and, for pinch/eigvecs,
# the gap) in Julia FIRST and throw a clean ArgumentError, naming which input failed —
# the loud rejection the acceptance criterion requires, WITHOUT crashing the session.
# The C asserts remain the backstop (defense in depth).

# Hermiticity / gap tolerances. The C eig routine asserts Hermiticity to a fixed
# atol and Δ(A) > 0; we mirror those here so a Julia-side reject and a C-side abort
# fire on the same inputs (a Julia pass that the C side would abort on is the trap we
# are closing). The Hermiticity atol matches the C check (src/rac_qubit2x2.c).
const _QUBIT_HERM_ATOL = 1e-9

# True if A is a 2x2 (numerically) Hermitian matrix to _QUBIT_HERM_ATOL: A == A'
# (so A01 == conj(A10) and the diagonal is real). The op-norm of the anti-Hermitian
# part ‖A − A'‖ is the faithful "how non-Hermitian" measure.
function _is_herm_2x2(A::AbstractMatrix{<:Number})
    size(A) == (2, 2) || return false
    return opnorm(Matrix{ComplexF64}(A) - Matrix{ComplexF64}(A)') ≤ _QUBIT_HERM_ATOL
end

# Throw an ArgumentError if A is not a 2x2 Hermitian (the loud reject the C side
# would SIGABRT on). `who` names the calling verb and `role` the argument, so the
# message points at the offending input. Returns nothing on success.
function _assert_herm_2x2(A::AbstractMatrix{<:Number}, who::AbstractString,
                          role::AbstractString)
    size(A) == (2, 2) || throw(ArgumentError(
        "$who: $role is $(size(A)), expected a 2×2 matrix (rac.h:23)"))
    h = opnorm(Matrix{ComplexF64}(A) - Matrix{ComplexF64}(A)')
    h ≤ _QUBIT_HERM_ATOL || throw(ArgumentError(
        "$who: $role is not Hermitian — ‖$role − $role'‖ = $h > $_QUBIT_HERM_ATOL " *
        "(the C core asserts Hermiticity and would abort the session, " *
        "rac_qubit2x2.h:40-44)"))
    return nothing
end

# ----- _gap_2x2: Δ(A) = |λ_max − λ_min| (rac_2x2_gap_d, main.tex:983-985) -----

# _gap_2x2(A) -> Float64 = sqrt((a-d)^2 + 4|b|^2). Hermitian A required (asserted in
# Julia first, then by the C core).
function _gap_2x2(A::AbstractMatrix{<:Number})::Float64
    _assert_herm_2x2(A, "_gap_2x2", "A")
    a = _flatten_2x2(A)
    return GC.@preserve a ccall(_SYM_2X2_GAP_D[], Cdouble, (Ptr{ComplexF64},), a)
end

# ----- _opnorm_herm_2x2: ‖A‖ = max(|λ_min|,|λ_max|) (rac_2x2_opnorm_herm_d) -----

# _opnorm_herm_2x2(A) -> Float64, the operator norm of a Hermitian A (main.tex:970-973,
# 1364-1366). For a Hermitian this equals max(|λ_min|,|λ_max|); it is NOT valid for a
# general (e.g. anti-Hermitian) matrix, hence the Hermiticity assertion.
function _opnorm_herm_2x2(A::AbstractMatrix{<:Number})::Float64
    _assert_herm_2x2(A, "_opnorm_herm_2x2", "A")
    a = _flatten_2x2(A)
    return GC.@preserve a ccall(_SYM_2X2_OPNORM_HERM_D[], Cdouble,
                                (Ptr{ComplexF64},), a)
end

# ----- _commutator_norm_2x2: ‖[A,B]‖ (rac_2x2_commutator_norm_d, main.tex:993-997) --

# _commutator_norm_2x2(A, B) -> Float64, the OPERATOR norm of [A,B] = AB − BA. A, B
# need only be 2x2 (the commutator of two Hermitians is anti-Hermitian, so the C
# routine takes the largest-singular-value op-norm internally); no Hermiticity
# precondition is imposed by the C core (rac_qubit2x2.h:90-92), so we impose none.
function _commutator_norm_2x2(A::AbstractMatrix{<:Number},
                              B::AbstractMatrix{<:Number})::Float64
    a = _flatten_2x2(A)
    b = _flatten_2x2(B)
    return GC.@preserve a b ccall(_SYM_2X2_COMMUTATOR_NORM_D[], Cdouble,
                                  (Ptr{ComplexF64}, Ptr{ComplexF64}), a, b)
end

# ----- _herm_eig_2x2: eigenvalues + min-eigenspace projector (rac_2x2_herm_eig_d) ---

# _herm_eig_2x2(A; eigvecs=false) ->
#     (lmin, lmax)                  when eigvecs == false  (eigenvalues only)
#     (lmin, lmax, Pi_min)          when eigvecs == true   (+ the Π of main.tex:1240)
# The 2x2 Hermitian spectral decomposition A = λ_min Π + λ_max (I−Π) (main.tex:980-982).
# With eigvecs=true the length-4 projector buffer is requested and unflattened to a
# 2x2 Π (the convention Π = projector onto the λ_min eigenspace, main.tex:1240-1248);
# this REQUIRES Δ(A) > 0 (the unique-eigenbasis precondition, rac_qubit2x2.h:66 /
# paper/FINDINGS.md §C1) — asserted in Julia first so a degenerate A is a clean
# ArgumentError, not a C SIGABRT. With eigvecs=false (the Pi_min == NULL C path) no
# gap precondition is imposed: a degenerate A is fine.
function _herm_eig_2x2(A::AbstractMatrix{<:Number}; eigvecs::Bool = false)
    _assert_herm_2x2(A, "_herm_eig_2x2", "A")
    a = _flatten_2x2(A)
    lmin = Ref{Cdouble}(0.0)
    lmax = Ref{Cdouble}(0.0)
    if !eigvecs
        # Pi_min == NULL: eigenvalues only, no gap precondition (degeneracy OK).
        GC.@preserve a ccall(_SYM_2X2_HERM_EIG_D[], Cvoid,
                             (Ptr{ComplexF64}, Ptr{Cdouble}, Ptr{Cdouble},
                              Ptr{ComplexF64}),
                             a, lmin, lmax, C_NULL)
        return (Float64(lmin[]), Float64(lmax[]))
    end
    # eigvecs == true: the C core asserts Δ(A) > 0 while forming Π. Pre-check in Julia
    # so a degenerate pivot throws cleanly (the C abort would kill the session).
    g = _gap_2x2(A)
    g > 0 || throw(ArgumentError(
        "_herm_eig_2x2(A; eigvecs=true): Δ(A) = $g is not > 0 — the min-eigenspace " *
        "projector Π is unique only for a gapped A (paper/FINDINGS.md §C1; the C core " *
        "asserts Δ(A) > 0 and would abort, rac_qubit2x2.h:66)"))
    pi_min = Vector{ComplexF64}(undef, 4)
    GC.@preserve a pi_min ccall(_SYM_2X2_HERM_EIG_D[], Cvoid,
                                (Ptr{ComplexF64}, Ptr{Cdouble}, Ptr{Cdouble},
                                 Ptr{ComplexF64}),
                                a, lmin, lmax, pi_min)
    return (Float64(lmin[]), Float64(lmax[]), _unflatten_2x2(pi_min))
end

# ----- _pinch_2x2: P_A(B) = Π B Π + (I−Π) B (I−Π) (rac_2x2_pinch_d, thm:pinch) -----

# _pinch_2x2(A, B) -> Matrix{ComplexF64}, the pinch of the GENERAL 2x2 B by the
# Hermitian pivot A (def:pinching-operator main.tex:1213-1214). REQUIRES A Hermitian
# AND Δ(A) > 0 (thm:pinch's gapped precondition, rac_pinch.h:108-111) — both
# pre-checked in Julia so a non-Hermitian or degenerate pivot throws cleanly instead
# of SIGABRT-ing. The output reproduces the EXACT equality ‖B − P_A(B)‖ = ‖[B,A]‖/Δ(A)
# (main.tex:1229-1234) to machine precision; test_qubit.jl asserts that oracle. The C
# `out` buffer aliases neither A nor B (a fresh allocation here).
function _pinch_2x2(A::AbstractMatrix{<:Number},
                    B::AbstractMatrix{<:Number})::Matrix{ComplexF64}
    _assert_herm_2x2(A, "_pinch_2x2", "A")
    size(B) == (2, 2) || throw(ArgumentError(
        "_pinch_2x2: B is $(size(B)), expected a 2×2 matrix (rac.h:23)"))
    g = _gap_2x2(A)
    g > 0 || throw(ArgumentError(
        "_pinch_2x2: Δ(A) = $g is not > 0 — pinching by a degenerate pivot is a loud " *
        "error (paper/FINDINGS.md §C1; the C core asserts Δ(A) > 0 and would abort, " *
        "rac_pinch.h:108-111)"))
    a = _flatten_2x2(A)
    b = _flatten_2x2(B)
    out = Vector{ComplexF64}(undef, 4)
    GC.@preserve a b out ccall(_SYM_2X2_PINCH_D[], Cvoid,
                               (Ptr{ComplexF64}, Ptr{ComplexF64}, Ptr{ComplexF64}),
                               out, a, b)
    return _unflatten_2x2(out)
end

# ----- _snap_2x2: S(B) = λ_max(B) I (rac_2x2_snap_d, the snapping lemma) -----

# _snap_2x2(B) -> (S, lmax) where S = λ_max(B) I (def:snapping-operator main.tex:1322)
# is the multiple of identity that commutes with everything, and lmax = λ_max(B) is the
# C return (the value on the diagonal of S). REQUIRES B Hermitian (S : Herm(C^2) ->
# Herm(C^2), rac_snap.h:38-40) — pre-checked in Julia. NO gap precondition: a
# degenerate B snaps to itself with error 0 (rac_snap.h:36-40). The output reproduces
# the EXACT equality ‖B − S(B)‖ = Δ(B) (main.tex:1333-1334); test_qubit.jl asserts it.
function _snap_2x2(B::AbstractMatrix{<:Number})
    _assert_herm_2x2(B, "_snap_2x2", "B")
    b = _flatten_2x2(B)
    out = Vector{ComplexF64}(undef, 4)
    lmax = GC.@preserve b out ccall(_SYM_2X2_SNAP_D[], Cdouble,
                                    (Ptr{ComplexF64}, Ptr{ComplexF64}), out, b)
    return (_unflatten_2x2(out), Float64(lmax))
end
