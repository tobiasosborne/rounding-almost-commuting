# adv_round_ref.jl — INDEPENDENT pure-Julia reimplementation of the FULL rounding
# pipeline of thm:transforming-hamiltonian (main.tex:1601-1800), mirroring
# src/rac_round.c (orchestration), src/rac_round_snap.c (STEP A/B),
# src/rac_round_pivot.c (STEP C), and the double-cheese pinch (STEP D). Included by
# tools/gen_fixtures_adversarial.jl; uses the helpers defined there (local_pauli_*,
# swap_factors, s_gapped/r_gapped, gap2, lambda_max, kron22, opnorm_herm, PAULI).
# NO ccall into librac — a divergence is a real finding (bead rac-4ak.4, Rules 2,6).
#
# This is the reference that produces the rounded hat_h_I the C cross-check must
# match. It carries the T_2/T_1/T_0 level bookkeeping (FINDINGS §B3) and the
# Case 1/2a/2b pivot selection (main.tex:1714-1719) so EVERY branch in the corpus
# is reproduced from the paper, not ccalled.

# a work-term mirrors rac_work_term_t (rac_round_internal.h): the snapped/unchanged
# 4x4, support (s,r), locality level (2/1/0), and for level-1 the nontrivial qubit
# `loc` and its 2x2 part `g`.
mutable struct WorkTerm
    s::Int
    r::Int
    level::Int
    loc::Int
    h::Matrix{ComplexF64}
    g::Matrix{ComplexF64}
end

# ---- STEP A (rac_round_step_a_term, rac_round_snap.c:40) ----------------------
# snap a NOT-(eta_2)-gapped factor away into a 1-local term. snap_away_s decomposes
# h about s and snaps each component to lambda_max(A_s^a) I (rac_snap_2local.c:54).
function snap_away_s(h::Matrix{ComplexF64})
    As = local_pauli_decompose(h)
    Ahat = [ComplexF64[lambda_max(A) 0; 0 lambda_max(A)] for A in As]
    return local_pauli_recompose(Ahat)            # = I_s (x) (sum_a lmax sigma^a)
end

function step_a_term(hin::Matrix{ComplexF64}, s::Int, r::Int, eta_2::Float64)
    gs = s_gapped(hin, eta_2)
    gr = r_gapped(hin, eta_2)
    if gs && gr                                   # level 2 (H^snp_2, unchanged)
        return WorkTerm(s, r, 2, -1, copy(hin), zeros(ComplexF64, 2, 2))
    end
    if !gs                                         # snap away s -> 1-local on r
        hsnp = snap_away_s(hin)
        g = hsnp[1:2, 1:2]                         # h = I_s (x) g_r -> g_r = top-left block
        return WorkTerm(s, r, 1, r, hsnp, g)
    else                                           # (s)-gapped but NOT (r)-gapped: snap r
        hsw = swap_factors(hin)
        hr = snap_away_s(hsw)                      # 1-local on swapped-r=s
        hsnp = swap_factors(hr)                    # back: 1-local on s
        # g_s with h = g_s (x) I_r: entries where r-index = 0 (rac_round_snap.c:67).
        g = ComplexF64[hsnp[1, 1] hsnp[1, 3]; hsnp[3, 1] hsnp[3, 3]]
        return WorkTerm(s, r, 1, s, hsnp, g)
    end
end

# ---- STEP B (rac_round_step_b_term, rac_round_snap.c:76) ----------------------
# a level-1 term: (i,eta_1)-gapped -> stay level 1; else snap g_i to lambda_max I
# (the whole 4x4 becomes c I_4, 0-local).
function step_b_term!(wt::WorkTerm, eta_1::Float64)
    wt.level == 1 || return wt
    if gap2(wt.g) >= eta_1
        return wt                                  # (i,eta_1)-gapped -> stay level 1
    end
    c = lambda_max(wt.g)                            # rac_2x2_snap_d returns lambda_max
    wt.h = ComplexF64(c) * Matrix{ComplexF64}(I, 4, 4)
    wt.level = 0
    return wt
end

# ---- STEP C (rac_round_select_pivots, rac_round_pivot.c:76) -------------------
# does wt act non-identity on qubit i? (deg_i counter, touches() rac_round_pivot.c:37)
function touches(wt::WorkTerm, i::Int)
    wt.level == 0 && return false                  # ~c I_4
    wt.level == 1 && return wt.loc == i            # 1-local: only its loc qubit
    return wt.s == i || wt.r == i                  # level 2: either factor
end

# Case 2b pivot: first gapped (Delta >= eta_2) Pauli component of the lex-first
# level-2 term about i (rac_round_pivot.c:46 pick_2b).
function pick_2b(wts::Vector{WorkTerm}, i::Int, eta_2::Float64)
    for wt in wts
        wt.level == 2 || continue
        (wt.s == i || wt.r == i) || continue
        hi = wt.s == i ? wt.h : swap_factors(wt.h)
        As = local_pauli_decompose(hi)
        for a in 1:4
            gap2(As[a]) >= eta_2 && return As[a]
        end
        error("Case 2b: level-2 term on $i must have a gapped Pauli component")
    end
    error("Case 2b: no level-2 term touches qubit $i (deg_i contradiction)")
end

# returns (is_identity, R) for each qubit; identity => R = I (Case 1).
function select_pivots(wts::Vector{WorkTerm}, n::Int, eta_1::Float64, eta_2::Float64)
    pivots = Vector{Tuple{Bool,Matrix{ComplexF64}}}(undef, n)
    for i in 0:n-1
        deg = 0; one_local_g = nothing
        for wt in wts
            touches(wt, i) || continue
            deg += 1
            if wt.level == 1 && one_local_g === nothing
                one_local_g = copy(wt.g)
            end
        end
        if deg <= 1                                 # Case 1: R_i = I
            pivots[i + 1] = (true, copy(I2))
        elseif one_local_g !== nothing              # Case 2a: R_i = g_i
            @assert gap2(one_local_g) >= eta_1 - 1e-9 "Case 2a: R_i must be (i,eta_1)-gapped"
            pivots[i + 1] = (false, one_local_g)
        else                                        # Case 2b: gapped Pauli component
            R = pick_2b(wts, i, eta_2)
            @assert gap2(R) >= eta_2 - 1e-9 "Case 2b: R_i must be (eta_2)-gapped"
            pivots[i + 1] = (false, R)
        end
    end
    return pivots
end

# ---- STEP D pinch (lemma:double-extra-cheese, main.tex:1803; the C
# rac_double_cheese_apply_d ordering, src/rac_double_cheese.c) ------------------
function eigprojectors(A::Matrix{ComplexF64})
    @assert gap2(A) > 1e-12 "pinch pivot must have a nonzero gap (thm:pinch)"
    F = eigen(Hermitian((A + A') / 2))
    return [F.vectors[:, a] * F.vectors[:, a]' for a in 1:2]
end
function pinch_factor(h::Matrix{ComplexF64}, A::Matrix{ComplexF64}, which::Int)
    out = zeros(ComplexF64, 4, 4)
    for E in eigprojectors(A)
        L = which == 1 ? kron22(E, I2) : kron22(I2, E)
        out .+= L * h * L
    end
    return out
end

# double-cheese: pinch by R_s on the first factor then R_r on the second. An
# identity pivot is a no-op (Case 1). MUTATION HOOK: dropping the cross-block term.
function double_cheese(h::Matrix{ComplexF64}, Rs, Rr)
    out = copy(h)
    if !Rs[1]
        out = pinch_factor(out, Rs[2], 1)
    end
    if !Rr[1]
        out = pinch_factor(out, Rr[2], 2)
    end
    if get(ENV, "RAC_ADV_ORACLE_BREAK_PINCH", "0") == "1"
        # corrupt STEP D: zero the (0,3)/(3,0) cross blocks -> breaks commutation.
        out[1, 4] = 0; out[4, 1] = 0
    end
    return out
end

# ---- the full pipeline (mirrors rac_round_hamiltonian_d, rac_round.c:49) ------
function round_reference(terms::Vector{Term}, n::Int, eps::Float64)
    eta_2 = eps^(1 / 3)
    eps_1 = eps + 16.0 * eta_2
    eta_1 = sqrt(eps_1)
    wts = [step_a_term(t.h, t.s, t.r, eta_2) for t in terms]
    for wt in wts
        step_b_term!(wt, eta_1)
    end
    pivots = select_pivots(wts, n, eta_1, eta_2)
    hats = Matrix{ComplexF64}[]
    for wt in wts
        Rs = pivots[wt.s + 1]; Rr = pivots[wt.r + 1]
        push!(hats, double_cheese(wt.h, Rs, Rr))
    end
    return hats, wts
end

# Self-check: the reference oracle reproduces the §A3 PUBLISHED triangle rounding
# (main.tex:905-909) when fed the paper's hand-picked pivots through double_cheese
# directly — the same anchor gen_fixtures_triangle.jl uses. This proves the STEP D
# pinch is faithful before any corpus fixture is built (Rule 6 cross-check).
function assert_round_ref_selfcheck()
    P0 = ComplexF64[1 0; 0 0]
    h12 = kron22(X, P0) + (1 / 100) * kron22(Z, ComplexF64[0 0; 0 1])
    h13 = kron22(X, X)
    h23 = kron22(P0, X) + (1 / 100) * kron22(ComplexF64[0 0; 0 1], Z)
    fX = (false, copy(X)); fP0 = (false, copy(P0))
    r12 = opnorm_herm(double_cheese(h12, fX, fP0) - kron22(X, P0))
    r13 = opnorm_herm(double_cheese(h13, fX, fX) - kron22(X, X))
    r23 = opnorm_herm(double_cheese(h23, fP0, fX) - kron22(P0, X))
    tol = 1e-10
    @assert r12 <= tol "round-ref self-check: hat_h_12 != X(x)|0><0| ($r12)"
    @assert r13 <= tol "round-ref self-check: hat_h_13 != X(x)X ($r13)"
    @assert r23 <= tol "round-ref self-check: hat_h_23 != |0><0|(x)X ($r23)"
    println("  round-ref self-check: STEP D pinch reproduces main.tex:905-909 to <1e-10")
end
