# adv_corpus.jl — the 7 named adversarial BOUNDARY fixtures, each a small
# Hamiltonian built from the rac_adversarial families (tests/rac_adversarial.h)
# assembled so the boundary structure is the load-bearing part AND the input terms
# pairwise eps-almost commute. Included by tools/gen_fixtures_adversarial.jl (uses
# its helpers + the round_reference oracle from adv_round_ref.jl). Returns
# build_corpus() :: Vector{Fixture}. Each builder documents which branch it
# exercises; the poison guard (assert_fixture) enforces the advertised branch.
#
# DESIGN. Most fixtures are 3-qubit triangles on supports (0,1),(0,2),(1,2) whose
# EXACTLY-COMMUTING base is diagonal in a fixed per-qubit basis (so base terms
# sharing a qubit commute), perturbed/structured by the boundary generator. A
# qubit touched by >= 2 level-2 terms hits Case 2b; a qubit touched by a level-1
# term hits Case 2a; a deg<=1 qubit is Case 1 (R=I). Supports 0-indexed.

P0 = ComplexF64[1 0; 0 0]      # |0><0|
P1 = ComplexF64[0 0; 0 1]      # |1><1|

# ---- (1) gap_edge_eta2: Delta == eta_2 EXACTLY on the Case-2b pivot ------------
# The CLAUDE.md gap-edge callout. eps chosen so eta_2 = eps^{1/3} is a round value;
# qubit 0's pivot is the s-factor of h_{0,1}, built so its X-Pauli component has gap
# EXACTLY eta_2 (the >= comparison in pick_2b / s_gapped lands precisely on the
# boundary). The C s_gapped uses Delta >= eta_2; at Delta == eta_2 the term IS
# gapped, stays level 2, and the pivot is that boundary component. A wrong-branch
# bug at Delta >< eta_2 flips level-2 vs snap.
function build_gap_edge_eta2()
    eps = 1e-3
    eta_2 = eps^(1 / 3)                  # = 0.1 exactly
    # h_{0,1}: s-factor = (eta_2)-gap X-like component via adv_gap_at(eta_2, 0).
    # adv_gap_at(eta_2,0) = diag(-eta_2/2, eta_2/2) has gap eta_2; tensor it on
    # sigma^z so it is the Z-Pauli component A^3 about s with gap EXACTLY eta_2,
    # and add a gapped r-factor (Z) so the term is level 2 on both.
    As = adv_gap_at(eta_2, 0.0)          # Delta = eta_2 exactly
    h01 = kron22(As, Z) + kron22(I2 * 0.3, I2)   # A^3=As (gap eta_2), A^0=0.3 I (gap 0)
    h01 = unit_norm(h01)
    # h_{0,2}: a firmly gapped level-2 term sharing qubit 0 (so deg_0 = 2 -> Case 2b
    # uses the lex-first level-2 term = h_{0,1}, whose boundary component is picked).
    h02 = unit_norm(kron22(Z, Z))
    # h_{1,2}: firmly gapped, shares qubits 1 and 2.
    h12 = unit_norm(kron22(Z, Z))
    terms = [Term(0, 1, h01), Term(0, 2, h02), Term(1, 2, h12)]
    hats, _ = round_reference(terms, 3, eps)
    return Fixture("gap_edge_eta2", eps, 3, terms, hats,
                   "Delta == eta_2 gap-edge pivot (Case 2b, main.tex:987)")
end

# ---- (2) snap_1local: genuinely 2-local term -> 1-local after STEP A -----------
# term_0 on (0,1) is NEARLY I (x) X with a tiny s=Z component (coeff c) so it is
# NOT (s,eta_2)-gapped -> STEP A snaps qubit 0 away -> 1-local on qubit 1
# (H^snp_1). eps small so eta_1 < Delta(X)=2 keeps it 1-local (Case 2a on qubit 1),
# STEP B does NOT fire. Mirrors test_round.c build_cover (the verified §E5 path).
function build_snap_1local()
    eps = 1e-3
    c = eps / 4                          # 2c < eta_2 = eps^{1/3} so NOT (s)-gapped
    h01 = kron22(I2, X) + c * kron22(Z, X)   # genuinely 2-local (Z component)
    h01 = unit_norm(h01)
    h12 = unit_norm(kron22(X, X))        # gapped, shares qubit 1 (deg_1 = 2)
    h02 = unit_norm(kron22(X, X))        # gapped, shares qubit 0 / 2
    terms = [Term(0, 1, h01), Term(1, 2, h12), Term(0, 2, h02)]
    hats, wts = round_reference(terms, 3, eps)
    @assert !is_1local_on_r(terms[1].h) "snap_1local: INPUT term_0 must be genuinely 2-local"
    @assert wts[1].level == 1 "snap_1local: term_0 must be level 1 after STEP A (STEP B inert)"
    @assert is_1local_on_r(hats[1]) "snap_1local: rounded term_0 must be 1-local on qubit 1"
    return Fixture("snap_1local", eps, 3, terms, hats,
                   "snap to 1-local (STEP A, H^snp_1, Case 2a, main.tex:1638)")
end

# ---- (3) snap_0local: term -> 0-local (c I) after STEP A then STEP B -----------
# Same NOT-(s)-gapped term but eps LARGE so eta_1 = sqrt(eps + 16 eps^{1/3}) >
# Delta(g_1) makes STEP B snap the 1-local g to lambda_max I -> 0-local (H^snp_0).
# The 1-local factor after STEP A is ~X (gap 2); pick eps so eta_1 > 2: at eps=1e-1,
# eta_1 = sqrt(0.1 + 16*0.464) ~ 2.74 > 2 -> STEP B fires.
function build_snap_0local()
    eps = 1e-1
    c = eps / 4
    h01 = kron22(I2, X) + c * kron22(Z, X)
    h01 = unit_norm(h01)
    h12 = unit_norm(kron22(X, X))
    h02 = unit_norm(kron22(X, X))
    terms = [Term(0, 1, h01), Term(1, 2, h12), Term(0, 2, h02)]
    hats, wts = round_reference(terms, 3, eps)
    @assert wts[1].level == 0 "snap_0local: term_0 must be 0-local after STEP B"
    @assert is_0local(hats[1]) "snap_0local: rounded term_0 must be ~c I_4 (0-local)"
    return Fixture("snap_0local", eps, 3, terms, hats,
                   "snap to 0-local (STEP B, H^snp_0, main.tex:1646)")
end

# ---- (4) maxcomm_saturated: ||[h_I,h_J]|| = eps EXACTLY (budget saturated) -----
# Two terms sharing qubit 1 whose SHARED-factor pieces are adv_maxcomm(eps), so
# [h_{0,1}, h_{1,2}] = Z_0 (x) [A,B]_1 (x) Z_2 with ||[A,B]|| = eps -> the induced
# commutator is EXACTLY eps (the tightest input, main.tex:993). h_{0,1} = Z (x) A,
# h_{1,2} = B (x) Z; the non-shared factors are Z (gapped). h_{0,2} = Z (x) Z is
# diagonal in Z on qubits 0 and 2, so it commutes with BOTH (shared Z_0 / Z_2), and
# the ONLY non-trivial commutator is the saturated [h_{0,1}, h_{1,2}] = eps. A =
# (eps/2)X has gap eps (tiny) so qubit 1 is NOT (eta_2)-gapped on h_{0,1}; that is
# the GENUINE adversarial structure (the saturated pair sits at the snap boundary).
function build_maxcomm_saturated()
    eps = 1e-2
    A, B = adv_maxcomm(eps)             # ||[A,B]|| = eps, A = (eps/2)X, B = Y
    h01 = unit_norm(kron22(Z, A))       # Z_0 (x) A_1
    h12 = unit_norm(kron22(B, Z))       # B_1 (x) Z_2
    h02 = unit_norm(kron22(Z, Z))       # Z_0 (x) Z_2: commutes with both
    terms = [Term(0, 1, h01), Term(1, 2, h12), Term(0, 2, h02)]
    hats, _ = round_reference(terms, 3, eps)
    return Fixture("maxcomm_saturated", eps, 3, terms, hats,
                   "||[h_I,h_J]|| = eps saturated (main.tex:993)")
end

# ---- (5) near_commuting: zero-straddling commutator ||[A,B]|| = 2r -> 0 --------
# Two terms sharing qubit 1 whose shared-factor commutator is 2r, a small TUNABLE
# value (the §C8 straddler). h_{0,1} = Z (x) A, h_{1,2} = B (x) Z with
# (A,B) = adv_near_commuting(r): A = Z, B = Z + rX, [A,B] = 2r(iY). r tiny so the
# input commutator hugs 0 but is genuinely > 0; the rounding must still produce
# EXACTLY commuting terms.
function build_near_commuting()
    eps = 1e-3
    r = eps / 8                          # 2r << eps; the zero-straddler
    A, B = adv_near_commuting(r)         # ||[A,B]|| = 2r
    h01 = unit_norm(kron22(Z, A))        # A = Z on qubit 1 (gapped)
    h12 = unit_norm(kron22(B, Z))        # B = Z + rX on qubit 1 (gapped)
    h02 = unit_norm(kron22(Z, Z))
    terms = [Term(0, 1, h01), Term(1, 2, h12), Term(0, 2, h02)]
    hats, _ = round_reference(terms, 3, eps)
    return Fixture("near_commuting", eps, 3, terms, hats,
                   "zero-straddling ||[A,B]|| = 2r -> 0 (main.tex:996)")
end

# ---- (6) small_gap_pivot: ill-conditioned 1/Delta(A) pinch pivot --------------
# qubit 0's Case-2b pivot is an adv_small_gap(g) component with gap g just above
# eta_2 (so it is selected) but small enough that 1/Delta = 1/g is large (the
# FINDINGS §C7 conditioning hazard, rotated + shifted). The pinch must still land
# exactly commuting. h_{0,1} = A (x) Z and h_{0,2} = A (x) Z both carry A as their
# Z-Pauli component (A^3 = A, gap g) about qubit 0, so qubit 0 is Case 2b with pivot
# A; the two A-on-qubit-0 terms COMMUTE (same factor A, disjoint r-qubits), and
# h_{1,2} = Z (x) Z shares only Z with each -> the input is EXACTLY commuting (the
# adversary is the ROTATED+SHIFTED small-gap pivot the STEP D pinch must invert, not
# the commutator). A divergence in the rounded hat_h vs the C impl is the 1/Delta(A)
# conditioning showing up.
function build_small_gap_pivot()
    eps = 1e-3
    eta_2 = eps^(1 / 3)                  # 0.1
    g = eta_2 * 1.2                      # just above eta_2 -> selected, 1/g ~ 8.3
    A = adv_small_gap(g)                 # gap g, rotated + shifted (off-diag != 0)
    h01 = unit_norm(kron22(A, Z))       # A_0 (x) Z_1; A^3 = A (gap g) about qubit 0
    h02 = unit_norm(kron22(A, Z))       # A_0 (x) Z_2; same A on qubit 0 -> commute
    h12 = unit_norm(kron22(Z, Z))       # Z_1 (x) Z_2; commutes with both
    terms = [Term(0, 1, h01), Term(0, 2, h02), Term(1, 2, h12)]
    hats, _ = round_reference(terms, 3, eps)
    return Fixture("small_gap_pivot", eps, 3, terms, hats,
                   "ill-conditioned 1/Delta(A) pinch pivot (main.tex:1232)")
end

# ---- (7) eps_boundary: eps at the hypothesis boundary (eps -> 1) ---------------
# eps = 1 is the upper limit (0 < eps <= 1, main.tex:1611). The bound 216 eps^{1/6}
# = 216 is loose, so the rounding has maximal slack; a firmly gapped triangle.
function build_eps_boundary()
    eps = 1.0
    h01 = unit_norm(kron22(Z, X))
    h02 = unit_norm(kron22(Z, X))
    h12 = unit_norm(kron22(X, X))
    terms = [Term(0, 1, h01), Term(0, 2, h02), Term(1, 2, h12)]
    hats, _ = round_reference(terms, 3, eps)
    return Fixture("eps_boundary", eps, 3, terms, hats,
                   "eps = 1 hypothesis boundary (main.tex:1611)")
end

function build_corpus()
    return Fixture[
        build_gap_edge_eta2(),
        build_snap_1local(),
        build_snap_0local(),
        build_maxcomm_saturated(),
        build_near_commuting(),
        build_small_gap_pivot(),
        build_eps_boundary(),
    ]
end
