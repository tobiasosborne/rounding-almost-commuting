# ccall_pauli.jl — the low-level @ccall wrappers over the Pauli-decomposition layer
# (rac_pauli.h, Layer "rac-bsi.2"): single-qubit Pauli-coefficient extraction and the
# 2-qubit LOCAL Pauli decomposition (Section 4's local-to-global bridge). Split from
# ccall_qubit.jl / ccall_round.jl to keep each file under the 200-LOC house limit
# (Rule 10). INTERNAL (underscore-prefixed, NOT exported); the public verbs (api.jl)
# are built on top. bead rac-8f7.5.
#
# WHAT THIS REALIZES (paper/src/main.tex, arXiv:2605.26096):
#   _pauli_coeff           c_a = (1/2) Tr[σ^(a) A], the a-th single-qubit Pauli
#                          coefficient of a 2x2 A (fact:pauli-properties,
#                          main.tex:1086-1092). LOAD-BEARING 1/2 (FINDINGS §B1: the
#                          printed expansion at main.tex:1092 OMITS the 1/2 and so
#                          reconstructs 2A; the correct coefficient carries the 1/2,
#                          confirmed by the proof of algebra-fact-pauli-decomposition
#                          main.tex:1452-1454 dividing Tr_r[(I⊗σ^a)h] = 2A_s^a by 2).
#   _pauli_decompose       A_s^(a) = (1/2) Tr_r[(I_s ⊗ σ_r^(a)) h_{s,r}], a=0..3
#                          (algebra-fact-pauli-decomposition, eqn:A-S-Alpha,
#                          main.tex:1457-1459): the gapped-Pauli components of a 4x4
#                          two-qubit term about qubit s (def:gapped-pauli-decomp,
#                          main.tex:1470).
#   _pauli_recompose       h = sum_{a=0}^3 A_s^(a) ⊗ σ_r^(a) (eqn:local-pauli-
#                          decomposition, main.tex:1440): the EXACT inverse of
#                          _pauli_decompose.
# The decompose/recompose pair is an EXACT linear bijection (no spectral branch, no
# degeneracy precondition): test_pauli.jl asserts the round-trip to ~1e-12 and pins
# the components against an independent Julia Tr_r reference on an ASYMMETRIC fixture
# (a transpose/factor-order discriminator), mirroring tests/test_pauli.c §4b.
#
# COMPLEX ABI (marshal.jl). librac uses interleaved C99 `double _Complex` buffers
# everywhere (rac.h:23-24); Julia's ComplexF64 has the identical (re,im) bit layout.
#   * A 2x2 op is a length-4 row-major Vector{ComplexF64} [A00,A01,A10,A11]
#     (_flatten_2x2 / _unflatten_2x2).
#   * A 4x4 term is a length-16 row-major Vector{ComplexF64} (_flatten_4x4 /
#     _unflatten_4x4), basis |i_s i_r>, qubit s = HIGH bit.
#   * The four components As[4][4] cross as ONE contiguous length-16 buffer: the C
#     parameter `double _Complex As[4][4]` is row-of-rows, component a occupying
#     entries [a*4 .. a*4+3] = its 2x2 [A00,A01,A10,A11]. _pack_components /
#     _unpack_components do this (verified against the asymmetric fixture).
#   * rac_pauli_coeff_d RETURNS a `double _Complex` BY VALUE; on the System V x86-64
#     ABI that is two xmm doubles, which Julia maps to a ComplexF64 return type
#     directly (probed: coeff(Z,3)=1, coeff(Y,2)=1, byte-exact). GC.@preserve guards
#     every buffer across the ccall.
#
# NO ABORT TO DEFUSE (contrast ccall_qubit.jl). The decomposition is exact linear
# algebra with no spectral precondition; the C cores impose NO Hermiticity or gap
# assert (the lemma is stated for general linear h, rac_pauli.h:57-59,
# main.tex:1438). So these wrappers carry only the SIZE pre-checks (a wrong-size
# matrix is a clean ArgumentError, not a buffer-overrun), inherited from
# _flatten_2x2 / _flatten_4x4 (marshal.jl). The Pauli index a is bounds-checked here
# (0 <= a <= 3) so a stray index is a Julia ArgumentError, not the C `assert(0<=a<=3)`
# SIGABRT (rac_pauli.h:76) that Julia cannot catch.

# ----- component (un)packing: As[4][4] <-> a contiguous length-16 buffer -----

# Pack four 2x2 ComplexF64 component matrices into the contiguous length-16 buffer the
# C `double _Complex As[4][4]` parameter expects: component a at [a*4+1 .. a*4+4], each
# the row-major [A00,A01,A10,A11] of _flatten_2x2. `comps` must be a length-4 iterable
# of 2x2 matrices. Returns a Vector{ComplexF64} passable as Ptr{ComplexF64}.
function _pack_components(comps)
    length(comps) == 4 || throw(ArgumentError(
        "_pack_components: expected 4 components, got $(length(comps)) " *
        "(the four A_s^(a), a=0..3, of the local Pauli decomposition, rac_pauli.h:93)"))
    buf = Vector{ComplexF64}(undef, 16)
    for (a, A) in enumerate(comps)
        flat = _flatten_2x2(A)               # 2x2 -> row-major length-4 (size-checked)
        base = (a - 1) * 4
        @inbounds for q in 1:4
            buf[base + q] = flat[q]
        end
    end
    return buf
end

# Inverse of _pack_components: a contiguous length-16 buffer -> a length-4 Vector of
# 2x2 ComplexF64 matrices, component a = unflatten(buf[a*4+1 .. a*4+4]).
function _unpack_components(buf::AbstractVector{<:Number})
    length(buf) == 16 || throw(ArgumentError(
        "_unpack_components: buffer has length $(length(buf)), expected 16 " *
        "(four 2x2 components, As[4][4], rac_pauli.h:93)"))
    comps = Vector{Matrix{ComplexF64}}(undef, 4)
    @inbounds for a in 1:4
        base = (a - 1) * 4
        comps[a] = _unflatten_2x2(@view buf[base+1:base+4])
    end
    return comps
end

# Bounds-check the Pauli index a (0 <= a <= 3); the C accessor asserts this and would
# SIGABRT (rac_pauli.h:76). `who` names the caller for a pointed message.
function _assert_pauli_index(a::Integer, who::AbstractString)
    (0 <= a <= 3) || throw(ArgumentError(
        "$who: Pauli index a = $a out of range; expected 0 <= a <= 3 " *
        "(σ^0=I, σ^1=X, σ^2=Y, σ^3=Z; the C core asserts 0<=a<=3, rac_pauli.h:76)"))
    return nothing
end

# ----- _pauli_coeff: c_a = (1/2) Tr[σ^(a) A] (rac_pauli_coeff_d, FINDINGS §B1) -----

# _pauli_coeff(A, a) -> ComplexF64, the a-th single-qubit Pauli coefficient of the 2x2
# A: c_a = (1/2) Tr[σ^(a) A] (fact:pauli-properties main.tex:1086-1092, WITH the 1/2 of
# FINDINGS §B1). A need not be Hermitian (the trace formula is linear; no precondition).
# Returns the complex scalar the C function returns BY VALUE (ComplexF64 ABI, probed).
# For Hermitian A every c_a is real; the binding still returns the full ComplexF64 so a
# non-Hermitian A's imaginary coefficients are not silently dropped.
function _pauli_coeff(A::AbstractMatrix{<:Number}, a::Integer)::ComplexF64
    _assert_pauli_index(a, "_pauli_coeff")
    flat = _flatten_2x2(A)                    # size-checked 2x2 -> length-4 row-major
    return GC.@preserve flat ccall(_SYM_PAULI_COEFF_D[], ComplexF64,
                                   (Ptr{ComplexF64}, Cint), flat, Cint(a))
end

# ----- _pauli_decompose: A_s^(a) = (1/2) Tr_r[(I⊗σ^(a)) h] (rac_local_pauli_decompose_d)

# _pauli_decompose(h) -> Vector{Matrix{ComplexF64}} of length 4: the gapped-Pauli
# components [A_s^(0), A_s^(1), A_s^(2), A_s^(3)] of the 4x4 two-qubit term h about
# qubit s (algebra-fact-pauli-decomposition, eqn:A-S-Alpha main.tex:1457-1459;
# def:gapped-pauli-decomp main.tex:1470). h is in the |i_s i_r> basis, qubit s = HIGH
# bit (rac_pauli.h:36-39). EXACT linear extraction, no precondition. The components are
# returned 0-indexed-by-position: result[a+1] = A_s^(a). Inverse of _pauli_recompose.
function _pauli_decompose(h::AbstractMatrix{<:Number})::Vector{Matrix{ComplexF64}}
    flat = _flatten_4x4(h)                    # size-checked 4x4 -> length-16 row-major
    As = Vector{ComplexF64}(undef, 16)        # the contiguous As[4][4] out-buffer
    GC.@preserve flat As ccall(_SYM_LOCAL_PAULI_DECOMPOSE_D[], Cvoid,
                               (Ptr{ComplexF64}, Ptr{ComplexF64}), As, flat)
    return _unpack_components(As)
end

# ----- _pauli_recompose: h = sum_a A_s^(a) ⊗ σ^(a) (rac_local_pauli_recompose_d) -----

# _pauli_recompose(comps) -> Matrix{ComplexF64} (4x4): the two-qubit term
# h = sum_{a=0}^3 comps[a+1] ⊗ σ_r^(a) (eqn:local-pauli-decomposition main.tex:1440),
# in the |i_s i_r> basis (qubit s = HIGH bit). `comps` is a length-4 iterable of 2x2
# matrices (the A_s^(a), 0-indexed-by-position). The EXACT inverse of _pauli_decompose:
# _pauli_recompose(_pauli_decompose(h)) == h to machine precision (test_pauli.jl).
function _pauli_recompose(comps)::Matrix{ComplexF64}
    As = _pack_components(comps)              # length-4 of 2x2 -> contiguous As[4][4]
    out = Vector{ComplexF64}(undef, 16)
    GC.@preserve As out ccall(_SYM_LOCAL_PAULI_RECOMPOSE_D[], Cvoid,
                              (Ptr{ComplexF64}, Ptr{ComplexF64}), out, As)
    return _unflatten_4x4(out)
end
