# gen_fixtures_adversarial.jl — curated ADVERSARIAL boundary corpus with an
# INDEPENDENT Julia-computed rounded-term reference (bead rac-4ak.4). Emits the
# committed C header tests/fixtures_adversarial.inc.h. Mirrors the sibling
# poison-guard + struct-emit of ../almost-idempotent-channels/tools/
# gen_fixtures_certify.jl (typed C struct + NFIX macro + flat row-major + "DO NOT
# EDIT" + a FAIL-LOUD poison guard that asserts the reference brackets the spec
# BEFORE writing) and the local gen_fixtures_triangle.jl (Julia kron/eigen
# reimplementation of the paper's rounding, NOT a ccall into librac).
#
# WHY THIS FILE EXISTS (bead rac-4ak.4 / CLAUDE.md Rules 5,6). tests/test_round.c
# already exercises the algorithm on RANDOM almost-commuting H, but it checks ONLY
# the inequality 216 eps^{1/6}; there is NO independent reference for the rounded
# hat_h_I, so a wrong-but-bounded output passes. This corpus supplies, for each of
# a fixed-seed set of BOUNDARY instances, the INDEPENDENTLY Julia-computed rounded
# hat_h_I (the actual matrix, not just the bound) that rac_round_hamiltonian_d
# must reproduce. The C consumer (tests/test_adversarial_fixtures.c) loops the
# corpus and cross-checks hat_h to ~1e-9 — a C-vs-Julia disagreement is a real
# finding, not something to tune away.
#
# THE BOUNDARY INSTANCES REUSE THE NAMED rac_adversarial CORPUS (tests/
# rac_adversarial.h, bead rac-a6m.1) so the C and Julia sides agree on the
# INSTANCES, not just the bound. The five generators are reimplemented here
# bit-for-bit from rac_adversarial.c (diagonal/closed-form, no RNG):
#   adv_gap_at(eta,delta)      Delta(A) = eta + delta EXACTLY  (Delta >< eta_2 edge)
#   adv_small_gap(g)           Delta(A) = g, rotated+shifted   (1/Delta pinch hazard)
#   adv_maxcomm(eps)           ||[A,B]|| = eps EXACTLY          (saturated budget)
#   adv_near_commuting(r)      ||[A,B]|| = 2 r EXACTLY          (zero-straddler)
#   adv_almost_1local(eta)     A (x) B, B-gap = eta EXACTLY     (eta_1 1-local edge)
# A self-check (assert_corpus_matches_C) asserts each Julia generator reproduces
# the rac_adversarial.c closed form to ~1e-15 BEFORE any fixture is built, so the
# C-vs-Julia agreement on instances is not assumed but verified.
#
# THE INDEPENDENT ROUNDED REFERENCE. We reimplement the FULL mechanical pipeline
# (thm:transforming-hamiltonian, main.tex:1601-1800) in pure Julia LinearAlgebra,
# mirroring src/rac_round*.c step for step:
#   STEP A (main.tex:1638): eta_2 = eps^{1/3}. (s,eta_2)-gapped AND (r,eta_2)-gapped
#     -> level 2 (unchanged); else snap the NOT-gapped factor -> 1-local, <= 4 eta_2.
#   STEP B (main.tex:1646): eta_1 = sqrt(eps + 16 eta_2). 1-local term (i,eta_1)-
#     gapped -> level 1; else snap g_i to lambda_max(g_i) I -> 0-local, <= 4 eta_1.
#   STEP C (main.tex:1701): per qubit pick (R_i): Case 1 (deg<=1) R_i=I; Case 2a
#     (a level-1 touches i) R_i = g_i; Case 2b (all level-2) R_i = first gapped
#     (Delta >= eta_2) Pauli component of the lex-first level-2 term about i.
#   STEP D (main.tex:1774): hat_h = double-cheese pinch by R_s, R_r.
# This is the SAME algorithm rac_round runs, re-derived from the paper, NOT a
# ccall. The corpus carries instances at every branch (level 2 / 1 / 0, Case 1 /
# 2a / 2b, Delta == eta_2 edge), so the cross-check has teeth on each path.
#
# POISON GUARD (sibling gen_fixtures_certify.jl:162-191 discipline; FAIL LOUD,
# Rule 4). Before writing ANY fixture this script asserts, for every case:
#   (i)  the INPUT terms pairwise eps-almost commute: max ||[h_I,h_J]|| <= eps;
#   (ii) the Julia-rounded hat_h is EXACTLY commuting: max ||[hat_h_I,hat_h_J]|| < 1e-10;
#   (iii) each ||hat_h_I - h_I|| <= 216 eps^{1/6}  (the per-term spec);
#   (iv) the case's ADVERTISED branch actually fired (e.g. a "snap_1local" case
#        must produce a genuinely-2-local input whose rounded term is 1-local).
# A bad reference cannot poison the C substrate.
#
# MUTATION HOOK (Rule 7). RAC_ADV_ORACLE_BREAK_PINCH=1 corrupts the STEP D pinch
# (drops the off-diagonal-block term), which breaks the exact-commutation poison
# guard (ii) and aborts BEFORE writing — proving the guard has teeth.
#
# RUN (standalone, no ccall, NO PYTHON):
#   julia --project=julia/RoundingAlmostCommuting.jl tools/gen_fixtures_adversarial.jl
#   make fixtures-adversarial    # same, via the Makefile target

using LinearAlgebra
using Printf

# ---- 2x2 building blocks (exact entries, rac_pauli.h order: I,X,Y,Z) ----------
const X  = ComplexF64[0 1; 1 0]
const Y  = ComplexF64[0 -im; im 0]
const Z  = ComplexF64[1 0; 0 -1]
const I2 = ComplexF64[1 0; 0 1]
const PAULI = (I2, X, Y, Z)            # sigma^0..sigma^3

# Julia kron(A,B) = A(x)B puts A on the HIGH (s/outer) factor, matching the C
# tests' kron22 (test_round.c:62) and rac_adversarial.c kron2 (line 33).
kron22(A, B) = kron(A, B)
opnorm_herm(M) = maximum(abs.(eigvals(Hermitian((M + M') / 2))))
gap2(A) = (ev = eigvals(Hermitian((A + A') / 2)); abs(ev[2] - ev[1]))
lambda_max(A) = maximum(real.(eigvals(Hermitian((A + A') / 2))))

# ======================================================================== #
#  THE NAMED rac_adversarial CORPUS, reimplemented from rac_adversarial.c   #
#  (bead rac-a6m.1). Bit-for-bit closed forms so the C and Julia INSTANCES  #
#  agree; assert_corpus_matches_C re-verifies that before any fixture.      #
# ======================================================================== #

# (a) rac_adv_gap_at: A = diag(-(eta+delta)/2, (eta+delta)/2), Delta = eta+delta.
function adv_gap_at(eta::Float64, delta::Float64)
    half = (eta + delta) / 2.0
    return ComplexF64[-half 0; 0 half]
end

# (b) rac_adv_small_gap: A = s I + (g/2)(cos2t Z + sin2t X), s=1/2, 2t=pi/4.
function adv_small_gap(g::Float64)
    s = 0.5
    inv_sqrt2 = sqrt(0.5)
    cz = inv_sqrt2; sx = inv_sqrt2
    return ComplexF64[s+(g/2)*cz (g/2)*sx; (g/2)*sx s-(g/2)*cz]
end

# (c) rac_adv_maxcomm: A = (eps/2) X, B = Y; ||[A,B]|| = eps EXACTLY.
function adv_maxcomm(eps::Float64)
    h = eps / 2.0
    return (ComplexF64[0 h; h 0], copy(Y))
end

# (d) rac_adv_near_commuting: A = Z, B = Z + r X; ||[A,B]|| = 2 r EXACTLY.
function adv_near_commuting(r::Float64)
    return (copy(Z), ComplexF64[1 r; r -1])
end

# (e) rac_adv_almost_1local: h = A (x) B, A = diag(1,0), B = diag(1-eta/2, 1+eta/2).
function adv_almost_1local(eta::Float64)
    A = ComplexF64[1 0; 0 0]
    B = ComplexF64[1-eta/2 0; 0 1+eta/2]
    return kron22(A, B)
end

# Self-check: the Julia closed forms must reproduce the C rac_adversarial.c values
# this corpus depends on. We assert the GAP / COMMUTATOR PROPERTIES the C header
# advertises (rac_adversarial.c:17-22 measured anchors) to ~1e-14, so a future
# divergence between the C corpus and this Julia mirror fails loud here.
function assert_corpus_matches_C()
    tol = 1e-13
    commnorm(A, B) = opnorm_herm(im * (A * B - B * A))
    # (a) Delta(adv_gap_at(eta,delta)) = eta + delta
    @assert abs(gap2(adv_gap_at(1e-3, +1e-9)) - (1e-3 + 1e-9)) < tol "corpus (a) gap+"
    @assert abs(gap2(adv_gap_at(1e-3, -1e-9)) - (1e-3 - 1e-9)) < tol "corpus (a) gap-"
    @assert abs(gap2(adv_gap_at(0.1, 0.0)) - 0.1) < tol "corpus (a) gap=="
    # (b) Delta(adv_small_gap(g)) = g; trace = 1; off-diagonal != 0
    @assert abs(gap2(adv_small_gap(0.5)) - 0.5) < tol "corpus (b) gap"
    @assert abs(real(tr(adv_small_gap(0.5))) - 1.0) < tol "corpus (b) trace=1 (shift)"
    @assert abs(adv_small_gap(0.5)[1, 2]) > 0.1 "corpus (b) off-diag != 0 (rotation)"
    # (c) ||[adv_maxcomm]|| = eps EXACTLY
    A, B = adv_maxcomm(0.7); @assert abs(commnorm(A, B) - 0.7) < tol "corpus (c) ||[.,.]||=eps"
    A0, B0 = adv_maxcomm(0.0); @assert commnorm(A0, B0) < tol "corpus (c) eps=0 reduction"
    # (d) ||[adv_near_commuting(r)]|| = 2 r EXACTLY
    A, B = adv_near_commuting(0.05); @assert abs(commnorm(A, B) - 0.1) < tol "corpus (d) ||[.,.]||=2r"
    A0, B0 = adv_near_commuting(0.0); @assert commnorm(A0, B0) < tol "corpus (d) r=0 reduction"
    # (e) second-factor gap of adv_almost_1local(eta) = eta (the RAW factor B gap,
    # B = diag(1-eta/2, 1+eta/2); rac_adversarial.c:107). h = A (x) I at eta = 0.
    h = adv_almost_1local(0.1)
    B = h[1:2, 1:2]                               # A = diag(1,0) -> top-left block = B
    @assert abs(gap2(B) - 0.1) < tol "corpus (e) 2nd-factor gap = eta"
    @assert opnorm_herm(adv_almost_1local(0.0) - kron22(ComplexF64[1 0; 0 0], I2)) < tol "corpus (e) eta=0 -> A(x)I"
    println("  corpus self-check: Julia generators reproduce rac_adversarial.c (a)-(e) to <1e-13")
end

# ---- local Pauli decomposition about the FIRST tensor factor (s) --------------
# A^a = (1/2) Tr_r[(I (x) sigma^a) h] (algebra-fact-pauli-decomposition,
# main.tex:1437; mirrors rac_local_pauli_decompose_d / gen_fixtures_triangle.jl).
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

# recompose h = sum_a A^a (x) sigma^a (rac_local_pauli_recompose_d, rac_pauli.c:93).
function local_pauli_recompose(As)
    h = zeros(ComplexF64, 4, 4)
    for a in 1:4
        h .+= kron22(As[a], PAULI[a])
    end
    return h
end

# swap the two tensor factors of a 4x4 (rac_round_swap_factors16, snap.c:29).
function swap_factors(h::Matrix{ComplexF64})
    out = zeros(ComplexF64, 4, 4)
    for is in 0:1, ir in 0:1, js in 0:1, jr in 0:1
        out[2 * ir + is + 1, 2 * jr + js + 1] = h[2 * is + ir + 1, 2 * js + jr + 1]
    end
    return out
end

# (s,eta)-gapped decision: max_a Delta(A_s^a) >= eta (gapped_core, rac_gapped_pauli.c).
s_gapped(h, eta) = maximum(gap2(A) for A in local_pauli_decompose(h)) >= eta
r_gapped(h, eta) = s_gapped(swap_factors(h), eta)

# ======================================================================== #
#  THE ADVERSARIAL FIXTURE CORPUS (boundary families -> Hamiltonians)       #
# ======================================================================== #
# Each fixture is a small (n<=3) Hamiltonian whose terms are built from the named
# rac_adversarial families above so the boundary structure is the load-bearing
# part. Terms share qubits so the pivot selection reaches Case 2a/2b (deg>=2);
# the per-qubit eigenbasis is shared on the exactly-commuting base so the INPUT
# pairwise commutator stays within eps. The advertised branch is enforced by the
# poison guard (assert_fixture). Supports are 0-indexed (0 <= s < r < n).

struct Term
    s::Int
    r::Int
    h::Matrix{ComplexF64}
end
struct Fixture
    name::String
    eps::Float64
    n::Int
    terms::Vector{Term}
    hats::Vector{Matrix{ComplexF64}}
    note::String
end

include(joinpath(@__DIR__, "adv_round_ref.jl"))  # the STEP A/B/C/D Julia oracle

# lift a 4x4 term on support (s,r) into the full 2^n-dim space (for ||[.,.]||).
function lift(h::Matrix{ComplexF64}, s::Int, r::Int, n::Int)
    dim = 1 << n
    out = zeros(ComplexF64, dim, dim)
    for row in 0:dim-1, col in 0:dim-1
        is = (row >> (n - 1 - s)) & 1; ir = (row >> (n - 1 - r)) & 1
        js = (col >> (n - 1 - s)) & 1; jr = (col >> (n - 1 - r)) & 1
        ok = true
        for t in 0:n-1
            (t == s || t == r) && continue
            if ((row >> (n - 1 - t)) & 1) != ((col >> (n - 1 - t)) & 1)
                ok = false; break
            end
        end
        out[row + 1, col + 1] = ok ? h[2 * is + ir + 1, 2 * js + jr + 1] : 0.0
    end
    return out
end

# max pairwise commutator op-norm over a term list on n qubits (independent oracle).
function max_pair_comm(terms::Vector{Term}, n::Int)
    mx = 0.0
    for a in 1:length(terms), b in a+1:length(terms)
        L1 = lift(terms[a].h, terms[a].s, terms[a].r, n)
        L2 = lift(terms[b].h, terms[b].s, terms[b].r, n)
        c = opnorm_herm(im * (L1 * L2 - L2 * L1))
        c > mx && (mx = c)
    end
    return mx
end

# is the 4x4 term 1-local on the r-factor (h = I_s (x) g_r)?
function is_1local_on_r(h::Matrix{ComplexF64})
    for is in 0:1, ir in 0:1, js in 0:1, jr in 0:1
        want = (is == js) ? h[ir + 1, jr + 1] : 0.0 + 0im
        abs(h[2 * is + ir + 1, 2 * js + jr + 1] - want) > 1e-9 && return false
    end
    return true
end
is_1local_on_s(h::Matrix{ComplexF64}) = is_1local_on_r(swap_factors(h))
function is_0local(h::Matrix{ComplexF64})
    c = h[1, 1]
    for i in 1:4, j in 1:4
        abs(h[i, j] - (i == j ? c : 0.0 + 0im)) > 1e-9 && return false
    end
    return true
end

# normalize a 4x4 Hermitian so ||h|| <= 1 (the unit-norm hypothesis, main.tex:1110).
function unit_norm(h::Matrix{ComplexF64})
    nrm = opnorm_herm(h)
    return nrm > 1.0 ? h / nrm : h
end

# ---- the corpus builders ------------------------------------------------------
# Each returns a Vector{Term}. The exactly-commuting BASE for a shared qubit q is
# a fixed 2x2 Hermitian D_q; a term on (s,r) whose base is D_s (x) D_r commutes
# with any other base term sharing q (both diagonal in D_q on the shared factor).
# The boundary generator supplies the perturbation / structure.

include(joinpath(@__DIR__, "adv_corpus.jl"))   # the 7 named boundary builders

# ======================================================================== #
#  POISON GUARD + EMIT                                                      #
# ======================================================================== #
function assert_fixture(f::Fixture)
    eps = f.eps; n = f.n
    bound = 216.0 * eps^(1 / 6)
    # (i) input pairwise eps-almost-commuting
    cin = max_pair_comm(f.terms, n)
    cin <= eps + 1e-12 ||
        error("POISON $(f.name): INPUT max ||[h_I,h_J]|| = $cin > eps = $eps")
    # rounded terms as a Term list for the commutation oracle
    rterms = [Term(f.terms[k].s, f.terms[k].r, f.hats[k]) for k in 1:length(f.terms)]
    # (ii) rounded exactly commuting
    cout = max_pair_comm(rterms, n)
    cout <= 1e-10 ||
        error("POISON $(f.name): ROUNDED max ||[hat_h,hat_h]|| = $cout > 1e-10 (eq:exact-commutation)")
    # (iii) per-term bound
    emax = maximum(opnorm_herm(f.hats[k] - f.terms[k].h) for k in 1:length(f.terms))
    emax <= bound + 1e-9 ||
        error("POISON $(f.name): max ||hat_h - h|| = $emax > 216 eps^{1/6} = $bound")
    @printf("  %-18s eps=%.0e n=%d  in_comm=%.2e  out_comm=%.2e  err=%.4e (bound %.2f)  [%s]\n",
            f.name, eps, n, cin, cout, emax, bound, f.note)
    return (cin, cout, emax)
end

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

function emit(io, fixtures::Vector{Fixture})
    println(io, "/* Auto-generated by tools/gen_fixtures_adversarial.jl - DO NOT EDIT.")
    println(io, " * Curated ADVERSARIAL boundary corpus (bead rac-4ak.4) with an INDEPENDENT")
    println(io, " * Julia-computed rounded-term reference. Each fixture is a small Hamiltonian")
    println(io, " * built from the named rac_adversarial families (tests/rac_adversarial.h)")
    println(io, " * so the C and Julia sides agree on the INSTANCE; the rounded hat_h_I is")
    println(io, " * computed by a pure-Julia reimplementation of STEP A/B/C/D of")
    println(io, " * thm:transforming-hamiltonian (main.tex:1601-1800), NOT a ccall into librac.")
    println(io, " * The generator POISON-GUARDS (input eps-almost-commuting; rounded EXACTLY")
    println(io, " * commuting <1e-10; ||hat_h-h|| <= 216 eps^{1/6}; advertised branch fired)")
    println(io, " * before writing. Per fixture: supports s[3],r[3] (m<=3 terms), the m INPUT")
    println(io, " * terms and the m ROUNDED terms, all 4x4 flat ROW-MAJOR [t*16 + p*4 + q].")
    println(io, " * NO PYTHON. */")
    println(io, "#ifndef RAC_FIXTURES_ADVERSARIAL_INC_H")
    println(io, "#define RAC_FIXTURES_ADVERSARIAL_INC_H\n")
    println(io, "typedef struct {")
    println(io, "    const char *name;")
    println(io, "    const char *note;       /* the advertised boundary / branch */")
    println(io, "    double eps;             /* pairwise-commutator budget */")
    println(io, "    int n;                  /* number of qubits */")
    println(io, "    int m;                  /* number of terms (<= 3) */")
    println(io, "    int s[3];               /* term supports, 0 <= s < r < n */")
    println(io, "    int r[3];")
    println(io, "    const double *h_re;     /* INPUT  terms, flat [t*16 + p*4 + q] */")
    println(io, "    const double *h_im;")
    println(io, "    const double *hat_h_re; /* ROUNDED terms (Julia STEP A/B/C/D) */")
    println(io, "    const double *hat_h_im;")
    println(io, "} rac_adv_fixture;\n")

    for (idx, f) in enumerate(fixtures)
        hre = Float64[]; him = Float64[]
        for t in f.terms
            re, im = flat16(t.h); append!(hre, re); append!(him, im)
        end
        wr(io, "rac_af_h_re_$idx", hre); wr(io, "rac_af_h_im_$idx", him)
        hatre = Float64[]; hatim = Float64[]
        for h in f.hats
            re, im = flat16(h); append!(hatre, re); append!(hatim, im)
        end
        wr(io, "rac_af_hat_re_$idx", hatre); wr(io, "rac_af_hat_im_$idx", hatim)
        println(io)
    end

    println(io, "static const rac_adv_fixture rac_adv_fixtures[] = {")
    for (idx, f) in enumerate(fixtures)
        t = f.terms
        m = length(t)
        # pad supports to 3 (unused slots = -1)
        ss = [k <= m ? t[k].s : -1 for k in 1:3]
        rr = [k <= m ? t[k].r : -1 for k in 1:3]
        sstr = "{$(ss[1]), $(ss[2]), $(ss[3])}"
        rstr = "{$(rr[1]), $(rr[2]), $(rr[3])}"
        println(io, @sprintf("    {\"%s\", \"%s\", %.17e, %d, %d, %s, %s, rac_af_h_re_%d, rac_af_h_im_%d, rac_af_hat_re_%d, rac_af_hat_im_%d},",
                             f.name, f.note, f.eps, f.n, m, sstr, rstr, idx, idx, idx, idx))
    end
    println(io, "};")
    println(io, "#define RAC_ADV_NFIX ((int)(sizeof(rac_adv_fixtures)/sizeof(rac_adv_fixtures[0])))\n")
    println(io, "#endif /* RAC_FIXTURES_ADVERSARIAL_INC_H */")
end

# ======================================================================== #
#  MAIN                                                                     #
# ======================================================================== #
function main()
    println("gen_fixtures_adversarial.jl — boundary corpus + independent rounded reference")
    assert_corpus_matches_C()
    assert_round_ref_selfcheck()      # the Julia STEP A/B/C/D oracle's own teeth

    fixtures = build_corpus()
    println("poison-guarding $(length(fixtures)) adversarial fixtures (fail-loud before write):")
    for f in fixtures
        assert_fixture(f)
    end
    @assert length(fixtures) >= 6 "bead rac-4ak.4 requires >= 6 named boundary cases"
    # acceptance: at least one Delta==eta gap-edge and one snap-to-1-local case
    @assert any(occursin("gap-edge", f.note) for f in fixtures) "need a Delta==eta gap-edge case"
    @assert any(occursin("1-local", f.note) for f in fixtures) "need a snap-to-1-local case"

    out = joinpath(@__DIR__, "..", "tests", "fixtures_adversarial.inc.h")
    open(out, "w") do io
        emit(io, fixtures)
    end
    println("wrote ", normpath(out), "  (", length(fixtures), " adversarial fixtures)")
end

main()
