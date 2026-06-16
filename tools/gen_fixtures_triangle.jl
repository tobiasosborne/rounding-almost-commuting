# gen_fixtures_triangle.jl — INDEPENDENT Julia generator for the committed C
# fixture header tests/fixtures_triangle.inc.h (bead rac-4ak.2). Mirrors the
# sibling emit() of ../almost-idempotent-channels/tools/gen_fixtures_certify.jl
# (typed struct + NFIX macro + flat row-major + "DO NOT EDIT" + poison guard).
#
# WHY THIS FILE EXISTS. The explicit-triangle ground truth (arXiv:2605.26096,
# paper/src/main.tex:748-910) was hand-typed into the C tests
# (tests/test_round.c:306-372, tests/test_double_cheese.c:126-178): the same
# author transcribed the paper's constants into the same language (C) the
# implementation is written in, so the "cross-check" only catches typos that
# differ between the test buffer and the librac buffer, not a shared modeling
# error. This script supplies a SECOND, INDEPENDENT realization in a DIFFERENT
# language (Julia LinearAlgebra: kron, eigen) that RE-IMPLEMENTS the algorithm
# FROM THE PAPER (Section 3 + thm:transforming-hamiltonian, lemma:double-extra-
# cheese), NOT a ccall into librac. A divergence between this oracle and the C
# impl is a real finding (Rules 2, 6), not something to be tuned away.
#
# WHAT IT EMITS. A typed C struct, one row per fixture:
#   { name, eps, s[3], r[3],            -- supports of the three triangle terms
#     h_re[3*16]/h_im[3*16],            -- the INPUT terms h_{i,j} (main.tex:826-830)
#     hat_h_re[3*16]/hat_h_im[3*16] }   -- the ROUNDED terms hat_h_{i,j}
# plus #define RAC_TRIANGLE_NFIX. All 4x4 matrices are flat ROW-MAJOR [t*16+p*4+q].
# The C tests loop the fixtures and assert rac_round_hamiltonian_d's output
# equals hat_h_{i,j} to ~1e-10.
#
# THE TWO ROUNDINGS, AND WHY THE FIXTURE CARRIES THE MECHANICAL ONE.
# The paper's worked example (main.tex:861/879/894) HAND-PICKS the pivots
# A_2=|0><0|_2, A_1=X_1, A_3=X_3 and gets the clean rounded terms
# hat h_{12}=X_1(x)|0><0|_2, hat h_{13}=X_1(x)X_3, hat h_{23}=|0><0|_2(x)X_3
# (main.tex:905-909). The librac pipeline rac_round_hamiltonian_d picks pivots
# MECHANICALLY (STEP C, main.tex:1701-1773: the first gapped Pauli component of
# the lex-first level-2 term on each qubit), which yields a VALID but DIFFERENT
# rounding (FINDINGS paper/FINDINGS.md §A3): on qubit 1 its first gapped component
# of h_{1,2} is the I-component (1/2)(X + (1/100) I)-shifted, not bare X, so the
# rounded terms retain the 1/100 pieces. The fixture therefore stores the
# MECHANICAL rounding (what rac_round must reproduce), while the generator
# POISON-GUARDS against the PUBLISHED ground truth (main.tex:905-909) by
# reproducing it from the hand-picked pivots before writing anything (so a
# corrupted algorithm cannot poison the substrate). See assert_anchor below.
#
# PRECISION. Inputs are exact small rationals (entries in {0, 1, 1/100, -1}). The
# pinching is a handful of 4x4 complex matmuls; the residual against the C impl
# is at the eigen + matmul rounding floor (~1e-16), far under the 1e-10 gate. We
# assert STEP A/B are NO-OPS at the chosen eps (every term level-2/gapped at
# eta_2 = eps^{1/3}) so the fixture stays in the pure-pinch regime that the
# Julia reimplementation faithfully covers; an eps that flipped a branch would
# fail loud rather than silently emit a wrong fixture.
#
# MUTATION HOOK (Rule 7). RAC_ORACLE_PIVOT_SIGN_FLIP=1 corrupts the PUBLISHED
# anchor pivots (A_1->-X inert on its own, A_3->Z a genuinely different basis),
# which makes assert_anchor's hat h_{1,3} != X(x)X fire and abort BEFORE writing.
#
# RUN (standalone, no ccall, NO PYTHON):
#   julia --project=julia/RoundingAlmostCommuting.jl tools/gen_fixtures_triangle.jl
#   make fixtures        # same, via the Makefile target

using LinearAlgebra
using Printf

# ---- 2x2 building blocks (exact entries) ----
const X  = ComplexF64[0 1; 1 0]
const Y  = ComplexF64[0 -im; im 0]
const Z  = ComplexF64[1 0; 0 -1]
const I2 = ComplexF64[1 0; 0 1]
const P0 = ComplexF64[1 0; 0 0]   # |0><0|
const P1 = ComplexF64[0 0; 0 1]   # |1><1|
const PAULI = (I2, X, Y, Z)       # sigma^0..sigma^3 (rac_pauli.h order: I,X,Y,Z)

# Julia kron(A,B) = A(x)B places A on the high (outer) factor, matching the C
# tests' kron22 (test_round.c:53-61): H[(2*ip+iq)*4+(2*jp+jq)] = P[ip,jp]*Q[iq,jq].
kron22(A, B) = kron(A, B)

opnorm_herm(M) = maximum(abs.(eigvals(Hermitian((M + M') / 2))))
commutator_norm(P, Q) = maximum(abs.(eigvals(Hermitian(im * (P * Q - Q * P)))))

# ---- local Pauli decomposition about the FIRST tensor factor -----------------
# A^a = (1/2) Tr_2[(I (x) sigma^a) h], the s-factor 2x2 coefficient of sigma^a on
# the r-factor (algebra-fact-pauli-decomposition, main.tex:1437; mirrors the C
# rac_local_pauli_decompose_d which the mechanical pivot picks from).
function local_pauli_decompose(h::Matrix{ComplexF64})
    As = Matrix{ComplexF64}[]
    for a in 0:3
        sig = PAULI[a + 1]
        A = zeros(ComplexF64, 2, 2)
        for i in 0:1, j in 0:1
            s = 0.0 + 0im
            for p in 0:1, q in 0:1
                s += sig[p + 1, q + 1] * h[2 * i + q + 1, 2 * j + p + 1]
            end
            A[i + 1, j + 1] = 0.5 * s
        end
        push!(As, A)
    end
    return As
end

# spectral gap of a Hermitian 2x2 (main.tex:983-985; mirrors rac_2x2_gap_d).
function gap2(A::Matrix{ComplexF64})
    ev = eigvals(Hermitian((A + A') / 2))
    return abs(ev[2] - ev[1])
end

# swap the two tensor factors of a 4x4 (put the r-factor first), matching the C
# rac_round_swap_factors16 convention (src/rac_round_snap.c:29).
function swap_factors(h::Matrix{ComplexF64})
    out = zeros(ComplexF64, 4, 4)
    for i in 0:1, j in 0:1, p in 0:1, q in 0:1
        out[2 * p + i + 1, 2 * q + j + 1] = h[2 * i + p + 1, 2 * j + q + 1]
    end
    return out
end

# ---- eigenprojector pinch of ONE tensor factor (def:pinching-operator@1207) ---
function eigprojectors(A::Matrix{ComplexF64})
    @assert norm(A - A') < 1e-12 "pivot must be Hermitian (def:pinching-operator)"
    g = gap2(A)
    @assert g > 1e-9 "pivot spectral gap Delta(A)=$g must be > 0 (thm:pinch@1221)"
    F = eigen(Hermitian((A + A') / 2))
    Es = [F.vectors[:, a] * F.vectors[:, a]' for a in 1:2]
    for E in Es
        @assert norm(E * E - E) < 1e-10 "eigenprojector not idempotent (E^2 != E)"
    end
    @assert norm(Es[1] + Es[2] - I2) < 1e-10 "eigenprojectors incomplete (sum != I)"
    return Es
end

function pinch_factor(h::Matrix{ComplexF64}, A::Matrix{ComplexF64}, which::Int)
    Es = eigprojectors(A)
    out = zeros(ComplexF64, 4, 4)
    for E in Es
        L = which == 1 ? kron22(E, I2) : kron22(I2, E)
        out .+= L * h * L
    end
    return out
end

# (P_i (x) P_j)(h) = pinch_second(pinch_first(h, R_i), R_j) (main.tex:1809; the
# C rac_double_cheese_apply_d ordering, src/rac_double_cheese.c:74-83).
double_pinch(h, Ri, Rj) = pinch_factor(pinch_factor(h, Ri, 1), Rj, 2)

# ---- MECHANICAL pivot selection (STEP C, main.tex:1701-1773) -----------------
# Case 2b: the pivot on qubit i is the FIRST gapped (Delta >= eta_2) Pauli
# component of the lex-first level-2 term touching i, decomposed about i (i on
# the first slot; swap if i is the r-factor). Mirrors src/rac_round_pivot.c:46-74.
struct TriTerm
    s::Int
    r::Int
    h::Matrix{ComplexF64}
end

function pick_pivot(terms::Vector{TriTerm}, i::Int, eta_2::Float64)
    for t in terms                       # lex-first level-2 term touching i
        (t.s == i || t.r == i) || continue
        hi = t.s == i ? t.h : swap_factors(t.h)
        As = local_pauli_decompose(hi)
        for a in 1:4                     # first gapped Pauli component
            if gap2(As[a]) >= eta_2
                return As[a]
            end
        end
    end
    error("STEP C: no gapped pivot for qubit $i (Case 2b contradiction)")
end

# STEP A/B no-op guard: at the chosen eps every triangle term must be level-2
# (both factors (eta_2)-gapped), so STEP A and STEP B do nothing and the rounding
# reduces to the pure double-cheese pinch this script reimplements. If an eps
# flipped a branch we fail loud rather than emit a wrong mechanical fixture.
function assert_steps_ab_noop(terms::Vector{TriTerm}, eta_2::Float64)
    for t in terms
        As = local_pauli_decompose(t.h)
        gmax_s = maximum(gap2(A) for A in As)               # s-factor max gap
        Asw = local_pauli_decompose(swap_factors(t.h))
        gmax_r = maximum(gap2(A) for A in Asw)              # r-factor max gap
        gmax_s >= eta_2 || error("STEP A would fire on s-factor of ($(t.s),$(t.r)): " *
                                 "max gap $gmax_s < eta_2 $eta_2 (fixture out of pure-pinch regime)")
        gmax_r >= eta_2 || error("STEP A would fire on r-factor of ($(t.s),$(t.r)): " *
                                 "max gap $gmax_r < eta_2 $eta_2")
    end
end

# ======================================================================== #
#  THE TRIANGLE (main.tex:826-830) + ITS MECHANICAL ROUNDING               #
# ======================================================================== #
function build_triangle()
    # inputs (main.tex:826-830), supports as the C tests use them (0-indexed):
    #   h_{1,2} on (0,1), h_{1,3} on (0,2), h_{2,3} on (1,2).
    h12 = kron22(X, P0) + (1 / 100) * kron22(Z, P1)   # main.tex:826
    h13 = kron22(X, X)                                # main.tex:830
    h23 = kron22(P0, X) + (1 / 100) * kron22(P1, Z)   # main.tex:828
    return [TriTerm(0, 1, h12), TriTerm(0, 2, h13), TriTerm(1, 2, h23)]
end

function mechanical_round(terms::Vector{TriTerm}, eps::Float64)
    eta_2 = eps^(1 / 3)
    assert_steps_ab_noop(terms, eta_2)
    R = Dict{Int,Matrix{ComplexF64}}()
    for i in 0:2
        R[i] = pick_pivot(terms, i, eta_2)
    end
    hats = [double_pinch(t.h, R[t.s], R[t.r]) for t in terms]
    return hats, R
end

# ---- POISON-GUARD anchor: the PUBLISHED ground truth (main.tex:905-909) -------
# Reproduce the paper's hand-picked rounding and assert it matches the closed
# forms BEFORE writing anything (a corrupted algorithm cannot poison the file).
# This is the §A3 oracle and is the cross-check's independent backbone.
function assert_anchor()
    h12 = kron22(X, P0) + (1 / 100) * kron22(Z, P1)
    h13 = kron22(X, X)
    h23 = kron22(P0, X) + (1 / 100) * kron22(P1, Z)
    A1 = X; A2 = P0; A3 = X                           # main.tex:879/861/894
    if get(ENV, "RAC_ORACLE_PIVOT_SIGN_FLIP", "0") == "1"
        @warn "RAC_ORACLE_PIVOT_SIGN_FLIP=1: corrupting anchor pivots A_1=-X, A_3=Z"
        A1 = -X; A3 = Z
    end
    hat12 = double_pinch(h12, A1, A2)                 # expect X (x) |0><0|
    hat13 = double_pinch(h13, A1, A3)                 # expect X (x) X
    hat23 = double_pinch(h23, A2, A3)                 # expect |0><0| (x) X
    tol = 1e-10
    r12 = opnorm_herm(hat12 - kron22(X, P0))
    r13 = opnorm_herm(hat13 - kron22(X, X))
    r23 = opnorm_herm(hat23 - kron22(P0, X))
    @printf("  anchor (main.tex:905-909): hat12=%.2e hat13=%.2e hat23=%.2e\n", r12, r13, r23)
    r12 <= tol || error("ANCHOR POISON hat_h_12: ||.-X(x)|0><0||| = $r12 (main.tex:906)")
    r13 <= tol || error("ANCHOR POISON hat_h_13: ||.-X(x)X|| = $r13 (main.tex:907)")
    r23 <= tol || error("ANCHOR POISON hat_h_23: ||.-|0><0|(x)X|| = $r23 (main.tex:908)")
end

# ---- POISON-GUARD: the MECHANICAL rounding must commute + meet the bound ------
function lift12(h) ; kron(h, I2) ; end
function lift23(h) ; kron(I2, h) ; end
function lift13(h)
    out = zeros(ComplexF64, 8, 8)
    for i1 in 0:1, i3 in 0:1, j1 in 0:1, j3 in 0:1
        v = h[2 * i1 + i3 + 1, 2 * j1 + j3 + 1]
        for i2 in 0:1
            out[4 * i1 + 2 * i2 + i3 + 1, 4 * j1 + 2 * i2 + j3 + 1] += v
        end
    end
    return out
end

function assert_mechanical(terms::Vector{TriTerm}, hats, eps::Float64)
    L = (lift12(hats[1]), lift13(hats[2]), lift23(hats[3]))
    c = (commutator_norm(L[1], L[2]), commutator_norm(L[1], L[3]),
         commutator_norm(L[2], L[3]))
    cmax = maximum(c)
    bound = 216 * eps^(1 / 6)
    emax = maximum(opnorm_herm(hats[k] - terms[k].h) for k in 1:3)
    @printf("  mechanical: max ||[.,.]||=%.2e (gate 1e-10), max ||hat-h||=%.4e (bound %.3f)\n",
            cmax, emax, bound)
    cmax <= 1e-10 || error("MECHANICAL POISON: rounded terms do not commute, max=$cmax (eq:exact-commutation)")
    emax <= bound + 1e-9 || error("MECHANICAL POISON: ||hat-h||=$emax > 216 eps^{1/6}=$bound")
    return cmax, emax
end

# ======================================================================== #
#  EMIT — typed C struct (sibling gen_fixtures_certify.jl:209-267 style)    #
# ======================================================================== #
function flat16(M::Matrix{ComplexF64})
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

struct Fixture
    name::String
    eps::Float64
    terms::Vector{TriTerm}
    hats::Vector{Matrix{ComplexF64}}
end

function emit(io, fixtures::Vector{Fixture})
    println(io, "/* Auto-generated by tools/gen_fixtures_triangle.jl - DO NOT EDIT.")
    println(io, " * INDEPENDENT Julia re-implementation of the explicit-triangle rounding")
    println(io, " * (arXiv:2605.26096, main.tex:748-910): for each fixture, the eps, the")
    println(io, " * INPUT terms h_{i,j} (main.tex:826-830) and the MECHANICAL rounded terms")
    println(io, " * hat_h_{i,j} that rac_round_hamiltonian_d must reproduce (STEP C pivots =")
    println(io, " * first gapped Pauli component of the lex-first level-2 term, main.tex:1701-")
    println(io, " * 1773; STEP D double-cheese pinch, lemma:double-extra-cheese@1803). Computed")
    println(io, " * via LinearAlgebra eigenprojector pinching, NOT a ccall into librac. The")
    println(io, " * generator POISON-GUARDS against the PUBLISHED ground truth main.tex:905-909")
    println(io, " * AND asserts the emitted mechanical rounding commutes exactly (<1e-10) and")
    println(io, " * meets 216 eps^{1/6} BEFORE writing. Per fixture: supports s[3],r[3] and")
    println(io, " * 4x4 matrices flat ROW-MAJOR [t*16 + p*4 + q] (t = term 0..2). NO PYTHON. */")
    println(io, "#ifndef RAC_FIXTURES_TRIANGLE_INC_H")
    println(io, "#define RAC_FIXTURES_TRIANGLE_INC_H\n")
    println(io, "typedef struct {")
    println(io, "    const char *name;")
    println(io, "    double eps;             /* pairwise-commutator budget */")
    println(io, "    int s[3];               /* term supports, 0 <= s < r < n */")
    println(io, "    int r[3];")
    println(io, "    const double *h_re;     /* INPUT  terms, flat [t*16 + p*4 + q] */")
    println(io, "    const double *h_im;")
    println(io, "    const double *hat_h_re; /* ROUNDED terms (mechanical pivots) */")
    println(io, "    const double *hat_h_im;")
    println(io, "} rac_triangle_fixture;\n")

    for (idx, f) in enumerate(fixtures)
        hre = Float64[]; him = Float64[]
        for t in f.terms
            re, im = flat16(t.h); append!(hre, re); append!(him, im)
        end
        wr(io, "rac_tf_h_re_$idx", hre); wr(io, "rac_tf_h_im_$idx", him)
        hatre = Float64[]; hatim = Float64[]
        for h in f.hats
            re, im = flat16(h); append!(hatre, re); append!(hatim, im)
        end
        wr(io, "rac_tf_hat_re_$idx", hatre); wr(io, "rac_tf_hat_im_$idx", hatim)
        println(io)
    end

    println(io, "static const rac_triangle_fixture rac_triangle_fixtures[] = {")
    for (idx, f) in enumerate(fixtures)
        s = f.terms; ss = "{$(s[1].s), $(s[2].s), $(s[3].s)}"
        rr = "{$(s[1].r), $(s[2].r), $(s[3].r)}"
        println(io, @sprintf("    {\"%s\", %.17e, %s, %s, rac_tf_h_re_%d, rac_tf_h_im_%d, rac_tf_hat_re_%d, rac_tf_hat_im_%d},",
                             f.name, f.eps, ss, rr, idx, idx, idx, idx))
    end
    println(io, "};")
    println(io, "#define RAC_TRIANGLE_NFIX ((int)(sizeof(rac_triangle_fixtures)/sizeof(rac_triangle_fixtures[0])))\n")
    println(io, "#endif /* RAC_FIXTURES_TRIANGLE_INC_H */")
end

# ======================================================================== #
#  MAIN                                                                     #
# ======================================================================== #
function main()
    println("gen_fixtures_triangle.jl — independent triangle rounding (arXiv:2605.26096)")
    assert_anchor()                       # §A3 published ground truth, fail-loud

    # Fixture corpus. eps small enough that STEP A/B are no-ops (pure-pinch regime
    # the Julia reimplementation faithfully covers). 1e-6 is the test_round PART(a)
    # eps; 1e-8 is a second point (tighter eta_2, same mechanical pivots).
    epslist = (1e-6, 1e-8)
    fixtures = Fixture[]
    for eps in epslist
        terms = build_triangle()
        hats, R = mechanical_round(terms, eps)
        assert_mechanical(terms, hats, eps)
        name = @sprintf("triangle_eps%.0e", eps)
        push!(fixtures, Fixture(name, eps, terms, hats))
        @printf("  fixture %-18s eps=%.0e  emitted\n", name, eps)
    end

    out = joinpath(@__DIR__, "..", "tests", "fixtures_triangle.inc.h")
    open(out, "w") do io
        emit(io, fixtures)
    end
    println("wrote ", normpath(out), "  (", length(fixtures), " fixtures)")
end

main()
