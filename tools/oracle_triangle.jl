# oracle_triangle.jl — INDEPENDENT Julia oracle for the explicit triangle worked
# example of Faisal-Natarajan-Poremba, "Rounding Almost Commuting Hamiltonians"
# (arXiv:2605.26096). Concrete 3-qubit example, paper/src/main.tex:748-910.
#
# WHY THIS FILE EXISTS (bead rac-4ak.1). The explicit-triangle ground truth was,
# until now, hand-typed into the C tests (tests/test_round.c:306-372,
# tests/test_double_cheese.c:126-178): the same author transcribed the paper's
# constants into the same language (C) that the implementation is written in, so
# the "cross-check" only catches typos that differ between the test buffer and
# the librac buffer, not a shared modeling error. This script supplies a SECOND,
# INDEPENDENT realization in a DIFFERENT language (Julia LinearAlgebra: kron,
# eigen) that RE-IMPLEMENTS the gap-or-snap / pinching rounding FROM THE PAPER
# (Section 3 + lemma:double-extra-cheese), NOT a ccall into librac. A divergence
# between this oracle and the C impl is therefore a real finding (Rules 2, 6),
# not something to be tuned away.
#
# THE GROUND TRUTH (verbatim, main.tex:826-830 inputs, main.tex:905-909 outputs):
#   h_{1,2} = X (x) |0><0| (x) I + (1/100) Z (x) |1><1| (x) I        (main.tex:826)
#   h_{2,3} = I (x) |0><0| (x) X + (1/100) I (x) |1><1| (x) Z        (main.tex:828)
#   h_{1,3} = X (x) I (x) X                                          (main.tex:830)
# With pivots A_2 = |0><0|_2 (main.tex:861), A_1 = X_1 (main.tex:879),
# A_3 = X_3 (main.tex:894), the rounded terms are
#   hat h_{1,2} = X_1 (x) |0><0|_2                                   (main.tex:906)
#   hat h_{1,3} = X_1 (x) X_3                                        (main.tex:907)
#   hat h_{2,3} = |0><0|_2 (x) X_3                                   (main.tex:908)
# "These three terms now commute exactly."                          (main.tex:910)
#
# THE ROUNDING WE RE-IMPLEMENT (Section 3, lemma:double-extra-cheese@1803). Each
# 2-local term h_{i,j} is pinched on BOTH of its qubits by the eigenprojectors of
# the chosen one-local pivots:
#   H' = sum_{(i,j)} (P_i (x) P_j)(h_{i,j})                          (main.tex:1809)
# where the pinching superoperator for a Hermitian qubit operator A with
# eigenspace projectors Pi, I-Pi is (def:pinching-operator@1207):
#   P_A(B) = Pi B Pi + (I-Pi) B (I-Pi).                              (main.tex:1214)
# Applied to one tensor factor of a 4x4 term, with eigenprojectors {E} of the
# pivot on that factor and the identity on the other factor, this is the sum over
# the four projector pairs (E_a (x) E_b) h (E_a (x) E_b). The pinching is exact
# arithmetic on 2x2/4x4 Hermitian matrices; we use eigen (LinearAlgebra) ONLY to
# obtain the pivot's eigenprojectors, exactly as thm:pinch (main.tex:1221) and
# def:snapping-operator (main.tex:1319) prescribe.
#
# PRECISION. All inputs are exact small rationals (entries in {0, 1, 1/100, -1}).
# The pinching is a handful of 4x4 complex matmuls; the residual against the
# paper's closed-form outputs is at the eigen + matmul rounding floor (~1e-16),
# far under the 1e-10 acceptance gate. We assert eigenprojector idempotency and
# completeness (P^2 = P, sum E = I) so a degenerate-pivot eigen-split is caught
# loudly rather than silently producing a wrong basis (def:pinching needs a
# unique eigenbasis -> the pivots here all have spectral gap 1, well clear of
# any threshold).
#
# MUTATION HOOK (acceptance: "a deliberate sign flip in its pivot choice makes it
# report a loud mismatch"). Setting the env var RAC_ORACLE_PIVOT_SIGN_FLIP=1
# negates the off-diagonal of pivot A_1 = X_1, i.e. uses -X_1 in place of X_1.
# That changes nothing about the eigenSPACES of X (the +/- eigenvectors are the
# same set), so it does NOT by itself break the result -- instead we additionally
# flip A_3's pivot to the Z basis (a genuinely different eigenbasis), which makes
# hat h_{1,3} fail to equal X (x) X. Both perturbations together make the oracle
# report a loud mismatch and abort BEFORE emitting, proving the assertions have
# teeth (Rule 7 mutation testing). The default (unset) path is the clean oracle.
#
# RUN (standalone, no ccall, NO PYTHON):
#   julia --project=julia/RoundingAlmostCommuting.jl tools/oracle_triangle.jl
#   RAC_ORACLE_PIVOT_SIGN_FLIP=1 julia --project=... tools/oracle_triangle.jl  # must FAIL loud

using LinearAlgebra
using Printf

# ---- 2x2 building blocks (exact entries) ----
const X  = ComplexF64[0 1; 1 0]
const Z  = ComplexF64[1 0; 0 -1]
const I2 = ComplexF64[1 0; 0 1]
const P0 = ComplexF64[1 0; 0 0]   # |0><0|
const P1 = ComplexF64[0 0; 0 1]   # |1><1|

# Julia's kron(A, B) = A (x) B places A on the high (outer) factor, matching the
# C tests' kron22 (tests/test_round.c:53-61): H[(2*ip+iq)*4 + (2*jp+jq)]
# = P[ip,jp]*Q[iq,jq]. So kron(P, Q) here is bit-identical to kron22(P, Q) there.
kron22(A, B) = kron(A, B)

# ---- eigenprojectors of a Hermitian 2x2 pivot (def:pinching-operator@1207) ----
# Returns the list of rank-1 eigenspace projectors E_a = |v_a><v_a|. We force the
# input Hermitian (symmetrize) and assert a nonzero spectral gap so the eigenbasis
# is unique (thm:pinch / lem:transitivity@1373 are qubit-only and need Delta>0).
function eigprojectors(A::Matrix{ComplexF64})
    @assert norm(A - A') < 1e-12 "pivot must be Hermitian (def:pinching-operator)"
    F = eigen(Hermitian((A + A') / 2))
    gap = abs(F.values[2] - F.values[1])
    @assert gap > 1e-9 "pivot spectral gap Delta(A)=$gap must be > 0 " *
                       "(thm:pinch@1221 needs a unique eigenbasis)"
    Es = [F.vectors[:, a] * F.vectors[:, a]' for a in 1:2]
    # fail-loud: each E idempotent and the family complete (catches a bad split).
    for E in Es
        @assert norm(E * E - E) < 1e-10 "eigenprojector not idempotent (E^2 != E)"
    end
    @assert norm(Es[1] + Es[2] - I2) < 1e-10 "eigenprojectors incomplete (sum != I)"
    return Es
end

# ---- pinch ONE tensor factor of a 4x4 term by a 2x2 pivot ----
# P_A on factor `which` (1 = high/first, 2 = low/second), identity on the other:
#   sum_a (E_a (x) I) h (E_a (x) I)   [factor 1]   /   sum_a (I (x) E_a) ...
# This is def:pinching-operator (main.tex:1214) lifted to the 4x4 via tensoring
# the pivot's eigenprojectors with the identity on the untouched qubit.
function pinch_factor(h::Matrix{ComplexF64}, A::Matrix{ComplexF64}, which::Int)
    Es = eigprojectors(A)
    out = zeros(ComplexF64, 4, 4)
    for E in Es
        L = which == 1 ? kron22(E, I2) : kron22(I2, E)
        out .+= L * h * L
    end
    return out
end

# ---- the multi-qubit pinch of a 2-local term (lemma:double-extra-cheese@1803) ----
# H' term = (P_i (x) P_j)(h_{i,j}) (main.tex:1809). Pinch factor 1 by Ri, then
# factor 2 by Rj; the two pinches commute so the order is immaterial.
double_pinch(h, Ri, Rj) = pinch_factor(pinch_factor(h, Ri, 1), Rj, 2)

# ---- operator norm of a Hermitian 4x4 (||hat_h - h||, the commutator norm) ----
opnorm_herm(M) = maximum(abs.(eigvals(Hermitian((M + M') / 2))))

# ||[P, Q]|| for two 4x4: [P,Q] is anti-Hermitian, so ||[P,Q]|| = max|eig(i[P,Q])|.
function commutator_norm(P, Q)
    C = P * Q - Q * P
    return maximum(abs.(eigvals(Hermitian(im * C))))
end

# ======================================================================== #
#  INDEPENDENT RECOMPUTATION OF THE TRIANGLE                                #
# ======================================================================== #
function recompute_triangle()
    # --- inputs (main.tex:826-830), built bottom-up from 2x2 blocks ---
    h12 = kron22(X, P0) + (1 / 100) * kron22(Z, P1)   # main.tex:826 (qubit1 x qubit2)
    h13 = kron22(X, X)                                # main.tex:830 (qubit1 x qubit3)
    h23 = kron22(P0, X) + (1 / 100) * kron22(P1, Z)   # main.tex:828 (qubit2 x qubit3)

    # --- pivots (main.tex:861, 879, 894) ---
    A1 = X            # A_1 = X_1   (main.tex:879)
    A2 = P0           # A_2 = |0><0|_2 (main.tex:861)
    A3 = X            # A_3 = X_3   (main.tex:894)

    # MUTATION HOOK: a deliberate sign flip in the pivot choice must make the
    # oracle report a loud mismatch (acceptance). RAC_ORACLE_PIVOT_SIGN_FLIP=1
    # flips A_1 -> -X (same eigenspaces, inert on its own) AND A_3 -> Z (a
    # genuinely different eigenbasis), which corrupts hat h_{1,3}.
    if get(ENV, "RAC_ORACLE_PIVOT_SIGN_FLIP", "0") == "1"
        @warn "RAC_ORACLE_PIVOT_SIGN_FLIP=1: corrupting pivots A_1=-X, A_3=Z " *
              "(expecting a loud mismatch against main.tex:905-909)"
        A1 = -X
        A3 = Z
    end

    # --- the rounding: pinch each 2-local term on both of its qubits ---
    hat12 = double_pinch(h12, A1, A2)   # hat h_{1,2}, expect X (x) |0><0|
    hat13 = double_pinch(h13, A1, A3)   # hat h_{1,3}, expect X (x) X
    hat23 = double_pinch(h23, A2, A3)   # hat h_{2,3}, expect |0><0| (x) X

    return (h12, h13, h23, hat12, hat13, hat23)
end

# ======================================================================== #
#  ASSERTIONS — must pass BEFORE emitting (fail-loud poison guard)          #
# ======================================================================== #
function assert_matches(hat12, hat13, hat23)
    # paper closed forms (main.tex:906-908)
    tgt12 = kron22(X, P0)
    tgt13 = kron22(X, X)
    tgt23 = kron22(P0, X)

    r12 = opnorm(hat12 - tgt12)
    r13 = opnorm(hat13 - tgt13)
    r23 = opnorm(hat23 - tgt23)
    @printf("  residual vs main.tex:905-909:  hat_h12=%.2e  hat_h13=%.2e  hat_h23=%.2e\n",
            r12, r13, r23)
    tol = 1e-10
    r12 <= tol || error("ORACLE MISMATCH hat_h_12: ||recomputed - X(x)|0><0||| = $r12 > $tol " *
                        "(main.tex:906)")
    r13 <= tol || error("ORACLE MISMATCH hat_h_13: ||recomputed - X(x)X|| = $r13 > $tol " *
                        "(main.tex:907)")
    r23 <= tol || error("ORACLE MISMATCH hat_h_23: ||recomputed - |0><0|(x)X|| = $r23 > $tol " *
                        "(main.tex:908)")
    return max(r12, r13, r23)
end

# Pairwise exact commutation of the rounded terms (main.tex:910). Each pair shares
# exactly one qubit; we lift the two 4x4 terms onto the common 3-qubit (8x8) space
# (qubit order 1,2,3 = high,mid,low) and check ||[.,.]|| ~ 0.
function lift_12(h4) # term on qubits (1,2): h4 (x) I_3
    return kron(h4, I2)
end
function lift_23(h4) # term on qubits (2,3): I_1 (x) h4
    return kron(I2, h4)
end
function lift_13(h4) # term on qubits (1,3): split factors across slots 1 and 3
    out = zeros(ComplexF64, 8, 8)
    # h4 indexed [(2*i1+i3), (2*j1+j3)] -> 8x8 slot [(4*i1+2*i2+i3),(4*j1+2*j2+j3)]
    for i1 in 0:1, i3 in 0:1, j1 in 0:1, j3 in 0:1
        v = h4[2*i1 + i3 + 1, 2*j1 + j3 + 1]
        for i2 in 0:1
            out[4*i1 + 2*i2 + i3 + 1, 4*j1 + 2*i2 + j3 + 1] += v
        end
    end
    return out
end

function assert_commute(hat12, hat13, hat23)
    L12 = lift_12(hat12)
    L13 = lift_13(hat13)
    L23 = lift_23(hat23)
    c_12_13 = commutator_norm(L12, L13)
    c_12_23 = commutator_norm(L12, L23)
    c_13_23 = commutator_norm(L13, L23)
    @printf("  pairwise ||[hat_h_I, hat_h_J]||:  (12,13)=%.2e  (12,23)=%.2e  (13,23)=%.2e\n",
            c_12_13, c_12_23, c_13_23)
    tol = 1e-12
    for (lbl, c) in (("(1,2)-(1,3)", c_12_13), ("(1,2)-(2,3)", c_12_23),
                     ("(1,3)-(2,3)", c_13_23))
        c <= tol || error("ORACLE: rounded terms $lbl do NOT commute: ||[.,.]|| = $c > $tol " *
                          "(main.tex:910)")
    end
    return max(c_12_13, c_12_23, c_13_23)
end

# ======================================================================== #
#  EMIT — a C fixture header, AFTER the assertions pass (sibling emit-style) #
# ======================================================================== #
function flat_rowmajor16(M::Matrix{ComplexF64})
    re = Float64[]; im = Float64[]
    for p in 1:4, q in 1:4
        push!(re, real(M[p, q])); push!(im, imag(M[p, q]))
    end
    return re, im
end
function wr(io, name, v)
    print(io, "static const double $(name)[] = {")
    print(io, join((@sprintf("%.17e", x) for x in v), ", "))
    println(io, "};")
end

function emit(io, terms)
    (h12, h13, h23, hat12, hat13, hat23) = terms
    println(io, "/* Auto-generated by tools/oracle_triangle.jl - DO NOT EDIT.")
    println(io, " * INDEPENDENT Julia re-implementation of the explicit-triangle rounding")
    println(io, " * (arXiv:2605.26096, main.tex:748-910): inputs h_ij (main.tex:826-830)")
    println(io, " * and the rounded hat_h_ij = (P_i (x) P_j)(h_ij) (main.tex:905-909),")
    println(io, " * recomputed via LinearAlgebra eigenprojector pinching -- NOT a ccall")
    println(io, " * into librac. The generator ASSERTS the rounded terms reproduce")
    println(io, " * main.tex:905-909 (residual < 1e-10) and commute pairwise (< 1e-12)")
    println(io, " * BEFORE writing, so a bad recomputation cannot poison the substrate.")
    println(io, " * All matrices are 4x4, flat ROW-MAJOR [p*4 + q]. NO PYTHON. */")
    println(io, "#ifndef RAC_ORACLE_TRIANGLE_INC_H")
    println(io, "#define RAC_ORACLE_TRIANGLE_INC_H\n")
    for (tag, M) in (("h12", h12), ("h13", h13), ("h23", h23),
                     ("hat12", hat12), ("hat13", hat13), ("hat23", hat23))
        re, im = flat_rowmajor16(M)
        wr(io, "rac_tri_$(tag)_re", re)
        wr(io, "rac_tri_$(tag)_im", im)
    end
    println(io, "\n#endif /* RAC_ORACLE_TRIANGLE_INC_H */")
end

# ======================================================================== #
#  MAIN                                                                     #
# ======================================================================== #
function main()
    println("oracle_triangle.jl — independent recomputation of the explicit triangle")
    println("  (arXiv:2605.26096, main.tex:748-910); NO ccall into librac.")
    terms = recompute_triangle()
    (_, _, _, hat12, hat13, hat23) = terms
    rmax = assert_matches(hat12, hat13, hat23)
    cmax = assert_commute(hat12, hat13, hat23)
    @printf("  PASS: max residual=%.2e (gate 1e-10), max commutator=%.2e (gate 1e-12)\n",
            rmax, cmax)

    out = joinpath(@__DIR__, "..", "tests", "oracle_triangle.inc.h")
    open(out, "w") do io
        emit(io, terms)
    end
    println("wrote ", normpath(out))
end

main()
