/* test_arb_sqrt_zero_straddle.c — the §C8 NaN regression as a DEDICATED,
 * cross-cutting driver (bead rac-a6m.6). FINDINGS §C8 (paper/FINDINGS.md L155-200):
 * every arb norm routine in this repo ends in a sqrt of a MATHEMATICALLY-NONNEGATIVE
 * quantity — the 2x2 gap radicand r = sqrt((a-d)^2 + 4|b|^2) (main.tex:984), and the
 * singular-value norm ||M|| = sqrt(lambda_max(M^dag M)) (main.tex:970-973). Both are
 * lengths / norms, so >= 0; but their CERTIFIED arb enclosure can dip below 0 when
 * the true value is (near) ZERO, and plain arb_sqrt of a ball with a negative lower
 * bound returns nan +/- inf (FLINT's strict real-sqrt semantics). The repo-wide fix
 * is arb_sqrtpos (sqrt of the ball's nonnegative part: [0, sqrt(ubound)] on a
 * straddler — finite, tight, still containing the truth).
 *
 * WHY A SEPARATE FILE, and what EXISTING coverage does NOT do. The single Layer-0
 * site (herm_sr_arb in src/rac_qubit2x2_arb.c) already has a focused regression in
 * test_qubit2x2.c::test_degenerate_arb_finite. This driver is the CROSS-CUTTING one
 * the bead asks for: it feeds the SAME zero-straddling enclosures to EVERY arb
 * sqrt-of-nonnegative consumer SITE and certifies each returns a FINITE ball:
 *   (S1) rac_2x2_opnorm_herm_arb   (herm_sr_arb -> arb_sqrtpos r)
 *   (S2) rac_2x2_gap_arb           (herm_sr_arb -> arb_sqrtpos r)
 *   (S3) rac_transitivity_residual_arb  (commutator_norm_arb -> arb_sqrtpos r)
 *   (S4) rac_commutator_tri_arb    (herm_lambda_max_psd_arb + outer, two sqrtpos)
 *   (S5) rac_simdiag_arb           (commutator_norm_arb on the COMMUTING pair)
 *
 * SKEPTICISM (CLAUDE.md Rule 2/3, FINDINGS L191-196). A matrix built from EXACT
 * doubles via rac_2x2_d_to_acb_mat(c*I) has the EXACT zero ball [0 +/- 0] (lower
 * bound 0), which plain arb_sqrt ALREADY handles — it does NOT discriminate the
 * mutation. The REAL §C8 trigger, the one that bit lem:transitivity, needs INEXACT
 * acb_mat entries STRADDLING the degenerate point: a ~= d, b ~= 0, with radii
 * EXCEEDING the tiny midpoints, so (a-d)^2 + 4|b|^2 has midpoint ~1e-36 but radius
 * ~1e-30 and hence a NEGATIVE lower bound. We therefore build the acb_mat_t entries
 * DIRECTLY with straddling balls (build_straddle_herm), never through the exact
 * double bridge. The mutation check (revert arb_sqrtpos -> arb_sqrt in
 * src/rac_qubit2x2_arb.c herm_sr_arb) flips (S1),(S2) — and through commutator_norm_arb
 * / herm_lambda_max_psd_arb in the consumer files (which carry their own sqrtpos),
 * the full revert across all five sites — from finite to nan +/- inf, taking this
 * test RED.
 *
 * VALUE, not "no crash" (Rule 5). Each site asserts: (i) arb_is_finite (the fix),
 * AND (ii) a VALUE — for a norm of a (near-)ZERO quantity the faithful CERTIFIED
 * statement is a tight UPPER BOUND <= 1e-12 (FINDINGS L175-177: an operator norm's
 * enclosure of a zero value sits JUST ABOVE 0, so its ball need not literally
 * CONTAIN 0; [A,C]=0 is certified as ||[A,C]|| <= 1e-12), and for a norm of an O(1)
 * quantity (the degenerate op-norm |diag|) the ball tightly encloses the truth.
 *
 * Compiled WITHOUT -DNDEBUG so the routines' fail-loud asserts are live.
 */
#include <assert.h>
#include <complex.h>
#include <stdio.h>

#include <flint/acb.h>
#include <flint/acb_mat.h>
#include <flint/arb.h>
#include <flint/arf.h>

#include "rac/rac_commutator_tri.h"
#include "rac/rac_qubit2x2.h"
#include "rac/rac_simdiag.h"
#include "rac/rac_transitivity.h"
#include "rac_test.h" /* RAC_CHECK / RAC_CHECK_CERTIFIED / rac_test_report */

/* The tight UPPER BOUND that certifies "this norm is 0" for a zero-straddling
 * input (FINDINGS L175-177). ~3 orders above the observed worst residual ~2.3e-15,
 * far below any meaningful non-commutation. Mirrors test_transitivity.c's RAC_RES_UB. */
#define RAC_STRADDLE_UB 1e-12

/* Build a near-degenerate Hermitian acb_mat_t with INEXACT STRADDLING entries —
 * the genuine §C8 trigger (FINDINGS L191-196). A = [[diag+e, off+e'],[conj, diag+e'']]
 * with e,e',e'' ~ +/- 2^err_exp. The error balls make (a-d) and b straddle 0, so the
 * gap radicand (a-d)^2 + 4|b|^2 has a NEGATIVE lower bound. diag is the shared
 * diagonal value (the op-norm ~ |diag|), off the tiny off-diagonal midpoint. This is
 * exactly the shape an upstream pinch/commutator residual (P_B(A) - lambda I) hands
 * the spectral primitive; it is NOT reachable through rac_2x2_d_to_acb_mat (exact
 * doubles -> zero-radius balls). Mirrors build_straddle_herm in test_qubit2x2.c. */
static void build_straddle_herm(acb_mat_t M, double diag, double off, slong err_exp)
{
    acb_mat_init(M, 2, 2);
    arb_ptr a = acb_realref(acb_mat_entry(M, 0, 0));
    arb_ptr d = acb_realref(acb_mat_entry(M, 1, 1));
    arb_ptr br = acb_realref(acb_mat_entry(M, 0, 1));
    arb_ptr cr = acb_realref(acb_mat_entry(M, 1, 0));
    arb_set_d(a, diag);  arb_add_error_2exp_si(a, err_exp);
    arb_set_d(d, diag);  arb_add_error_2exp_si(d, err_exp);
    arb_set_d(br, off);  arb_add_error_2exp_si(br, err_exp);
    arb_set(cr, br); /* conj of a real off-diagonal */
}

/* Build a Hermitian acb_mat_t M = s*I + t*X = [[s, t],[t, s]] with INEXACT entries
 * (each carrying a +/- 2^err_exp error ball). Every such M is a polynomial in the
 * Pauli X, so two of them COMMUTE (mathematically [A,C]=0) AND each commutes with
 * X. But because s,t arrive as BALLS, the numerically-formed [A,C] = AC - CA has a
 * near-ZERO enclosure whose entries STRADDLE 0 (radii from input-radius propagation,
 * midpoints cancelling), so its op-norm radicand (a-d)^2+4|b|^2 has a NEGATIVE lower
 * bound — the §C8 trigger inside commutator_norm_arb. (A purely-DIAGONAL straddler
 * does NOT work: diagonal A,C give [A,C] with EXACT zero off-diagonals, zero radius,
 * no straddle — verified.) This is the shape an upstream pinch P_X(A) hands the
 * transitivity residual: diagonal in the gapped pivot's basis, inexact entries. */
static void build_straddle_sX(acb_mat_t M, double s, double t, slong err_exp)
{
    acb_mat_init(M, 2, 2);
    arb_ptr a = acb_realref(acb_mat_entry(M, 0, 0));
    arb_ptr d = acb_realref(acb_mat_entry(M, 1, 1));
    arb_ptr br = acb_realref(acb_mat_entry(M, 0, 1));
    arb_ptr cr = acb_realref(acb_mat_entry(M, 1, 0));
    arb_set_d(a, s);  arb_add_error_2exp_si(a, err_exp);
    arb_set_d(d, s);  arb_add_error_2exp_si(d, err_exp);
    arb_set_d(br, t); arb_add_error_2exp_si(br, err_exp);
    arb_set(cr, br); /* X is real-symmetric; off-diagonal real */
}

/* Assert (i) finiteness (the §C8 fix; nan +/- inf is NOT finite) and (ii) a tight
 * UPPER BOUND <= ub on a norm whose true value is (near) ZERO. With arb_sqrt the
 * straddling input yields nan +/- inf, so arb_is_finite is 0 -> RED. */
static void assert_finite_norm_zero(const arb_t ball, double ub, const char *what)
{
    RAC_CHECK_MSG(arb_is_finite(ball),
                  "§C8 %s: norm ball is nan/inf (arb_sqrt not arb_sqrtpos?)", what);
    arf_t hi;
    arf_init(hi);
    arb_get_ubound_arf(hi, ball, 64);
    double dhi = arf_get_d(hi, ARF_RND_CEIL);
    RAC_CHECK_MSG(dhi <= ub,
                  "§C8 %s: certified upper bound %.3e exceeds %.3e (norm not ~0)",
                  what, dhi, ub);
    arf_clear(hi);
}

/* ---- (S1),(S2): the Layer-0 gap radicand sqrt, fed straddling balls directly ---- */
/* rac_2x2_gap_arb and rac_2x2_opnorm_herm_arb BOTH route through herm_sr_arb's
 * r = arb_sqrtpos((a-d)^2 + 4|b|^2). On a straddling near-degenerate Hermitian the
 * gap is ~0 (its certified ball must be finite with a tight upper bound) and the
 * op-norm is ~|diag| (finite, enclosing |diag|). With arb_sqrt BOTH are nan +/- inf. */
static void check_layer0_sites(const acb_mat_t M, double diag, double gap_ub, slong prec)
{
    arb_t gap, nrm;
    arb_init(gap); arb_init(nrm);
    rac_2x2_gap_arb(gap, M, prec);          /* (S2) */
    rac_2x2_opnorm_herm_arb(nrm, M, prec);  /* (S1) */

    /* gap ~ 0: finite, tight upper bound. */
    assert_finite_norm_zero(gap, gap_ub, "rac_2x2_gap_arb (gap radicand)");
    /* op-norm ~ |diag| (far from 0): finite and tightly encloses |diag|. */
    RAC_CHECK_MSG(arb_is_finite(nrm),
                  "§C8 rac_2x2_opnorm_herm_arb: ball is nan/inf");
    RAC_CHECK_CERTIFIED(nrm, diag); /* containment (widened) + tight radius */

    arb_clear(gap); arb_clear(nrm);
}

static void test_layer0_gap_and_opnorm(void)
{
    const slong prec = 53;
    acb_mat_t M;

    /* diag=2.5, off~1e-18, err 2^-50 (~8.9e-16): radicand midpoint ~1e-36, radius
     * ~1e-30 -> negative lower bound (the §C8 NaN trigger). gap ~ 2*(off+err) <~ 1e-14. */
    build_straddle_herm(M, 2.5, 1e-18, -50);
    check_layer0_sites(M, 2.5, RAC_STRADDLE_UB, prec);
    acb_mat_clear(M);

    /* off-diagonal exactly-0 midpoint, diagonal equal-but-inexact: a-d straddles 0
     * from the diagonal alone. */
    build_straddle_herm(M, 3.0, 0.0, -50);
    check_layer0_sites(M, 3.0, RAC_STRADDLE_UB, prec);
    acb_mat_clear(M);

    /* wider error ball (2^-40 ~ 9e-13) pushes the radicand lower bound further
     * negative; the fix must still return a finite, tight gap. gap ~ 2*(1e-15+9e-13). */
    build_straddle_herm(M, 1.0, 1e-15, -40);
    check_layer0_sites(M, 1.0, 1e-10, prec);
    acb_mat_clear(M);
}

/* ---- (S3): the transitivity residual ||[A,C]|| sqrt site -------------------- */
/* rac_transitivity_residual_arb requires Delta(B) PROVABLY > tol and [A,B],[B,C]
 * not provably non-commuting; it returns ||[A,C]|| via commutator_norm_arb (the
 * arb_sqrtpos gap-radicand site). The §C8 NaN bit EXACTLY here: [A,C] is the lemma's
 * conclusion (=0), so its enclosure straddles 0. We reproduce that with B = X (the
 * GAPPED pivot, gap 2, provable from exact entries) and A,C two DISTINCT straddling
 * matrices s*I + t*X — each a polynomial in X, so both commute with B AND with each
 * other ([A,C]=0 mathematically), yet their numerically-formed [A,C] enclosure
 * straddles 0 with a NEGATIVE radicand lower bound (verified: ~[0 +/- 7.7e-28]).
 * A purely-diagonal straddler does NOT trigger it (its [A,C] has exact-zero
 * off-diagonals). With arb_sqrt the residual is nan +/- inf; with arb_sqrtpos it is
 * a finite ball with a tight UPPER BOUND (the conclusion [A,C]=0, certified <= 1e-12,
 * FINDINGS L175-177). */
static void test_transitivity_residual_site(void)
{
    const slong prec = 53;

    /* B = X: gap 2 >> RAC_TRANS_GAP_TOL = 1e-7, provable (exact entries). */
    const double _Complex Xd[4] = {0, 1, 1, 0};
    acb_mat_t B;
    rac_2x2_d_to_acb_mat(B, Xd);

    /* A, C = DISTINCT straddling s*I + t*X (commute with X and each other). Distinct
     * s,t so [A,C] is a genuine cancellation of inexact balls, not the identical-input
     * exact-zero AC-CA. err 2^-50 (~8.9e-16). */
    acb_mat_t A, C;
    build_straddle_sX(A, 2.5, 0.7, -50);
    build_straddle_sX(C, 1.3, 0.4, -50);

    arb_t res;
    arb_init(res);
    rac_transitivity_residual_arb(res, A, B, C, prec);
    assert_finite_norm_zero(res, RAC_STRADDLE_UB,
                            "rac_transitivity_residual ||[A,C]||");
    arb_clear(res);
    acb_mat_clear(A); acb_mat_clear(C); acb_mat_clear(B);
}

/* ---- (S4): the commutator-triangle bound op-norm sqrt sites ----------------- */
/* rac_commutator_tri_bound_arb has NO precondition (lemma is for arbitrary
 * matrices). bound = 2 ||A-B|| ||C|| + ||[B,C]||; each op-norm is the general
 * singular-value norm sqrt(lambda_max(M^dag M)) (two sqrtpos levels). Feeding A=B=C
 * all a near-ZERO STRADDLING matrix drives ||A-B||, ||C||, ||[B,C]|| all through the
 * zero-straddling sqrt sites: A-B straddles 0, C ~ 0, [B,C] ~ 0. With arb_sqrt any of
 * these op-norms is nan +/- inf and so is the bound; with arb_sqrtpos the bound is a
 * finite ball with a tight upper bound (all three terms ~ 0). */
static void test_commutator_tri_site(void)
{
    const slong prec = 53;

    /* A = B = C = a STRADDLING near-zero Hermitian (diag ~ 0). ||A-B|| straddles 0,
     * ||C|| ~ 0, [B,C] = 0 (B = C) straddles 0. The op-norms are general (not
     * Hermitian), so M^dag M has entries ~1e-32 whose enclosure straddles 0. */
    acb_mat_t M;
    build_straddle_herm(M, 0.0, 1e-16, -50); /* diag ~ 0, tiny off-diagonal */

    arb_t bound;
    arb_init(bound);
    rac_commutator_tri_bound_arb(bound, M, M, M, prec);
    /* bound = 2*||0||*||0|| + ||[0,0]|| ~ 0: finite with a tight upper bound. */
    assert_finite_norm_zero(bound, RAC_STRADDLE_UB,
                            "rac_commutator_tri_bound (op-norm sqrt sites)");
    arb_clear(bound);
    acb_mat_clear(M);

    /* A second shape: C exactly the same straddler but A != B chosen so A-B is itself
     * a straddling near-zero matrix (A,B nearly equal). Confirms the ||A-B|| site
     * specifically straddles even when C carries an O(1) magnitude. */
    acb_mat_t A, B, C;
    build_straddle_herm(A, 1.0, 1e-16, -50);
    build_straddle_herm(B, 1.0, 1e-16, -50); /* A-B straddles 0 (both ~ diag 1) */
    const double _Complex Cd[4] = {0.5, 0, 0, -0.5};
    rac_2x2_d_to_acb_mat(C, Cd);
    arb_t bound2;
    arb_init(bound2);
    rac_commutator_tri_bound_arb(bound2, A, B, C, prec);
    /* ||A-B|| ~ 0 and [B,C] ~ 0 (B ~ I commutes with diagonal C up to the straddle),
     * so bound ~ 0; finite, tight upper bound. */
    RAC_CHECK_MSG(arb_is_finite(bound2),
                  "§C8 rac_commutator_tri_bound: A-B straddle ball is nan/inf");
    {
        arf_t hi;
        arf_init(hi);
        arb_get_ubound_arf(hi, bound2, 64);
        double dhi = arf_get_d(hi, ARF_RND_CEIL);
        RAC_CHECK_MSG(dhi <= 1e-10,
                      "§C8 rac_commutator_tri_bound: ||A-B||~0 bound %.3e too large", dhi);
        arf_clear(hi);
    }
    arb_clear(bound2);
    acb_mat_clear(A); acb_mat_clear(B); acb_mat_clear(C);
}

/* ---- (S5): the simdiag commutator-precondition sqrt site -------------------- */
/* rac_simdiag_arb's Step-0 precondition computes ||[A,B]|| via the file-local
 * commutator_norm_arb (arb_sqrtpos for the gap of iC); Step-1 reads gaps/op-norms
 * (Layer-0 sqrtpos sites, S1/S2) and the eigenprojector. A COMMUTING pair has
 * [A,B] ~ 0, so its certified enclosure straddles 0 — the exact regime simdiag
 * selects a pivot for. This sub-test drives that path on a straddling commuting pair
 * and asserts the full routine completes with FINITE eigenvalue balls enclosing the
 * known truth.
 *
 * HONEST LIMITATION (FINDINGS L181-182, L197-200). Unlike S3/S4, the simdiag
 * commutator-norm site is NOT independently mutation-discriminating: its result feeds
 * ONLY the precondition test arb_gt(cn, ctol), and a nan there falls through as "not
 * provably greater" (the assert passes either way). The eigenvalues a1,a2,b1,b2 come
 * from re_trace_prod, NOT from cn, so they stay finite even with arb_sqrt — verified:
 * reverting simdiag's commutator_norm_arb to arb_sqrt leaves this sub-test GREEN.
 * That is precisely why FINDINGS calls the simdiag workaround REDUNDANT after the
 * Layer-0 root fix. S5 is therefore POSITIVE COVERAGE (the site is exercised, the
 * routine completes finite/correct), not a mutation oracle; the mutation oracle for
 * §C8 is the Layer-0 revert (S1/S2) plus S3/S4. We keep S5 because the bead enumerates
 * rac_simdiag_arb as a sqrt-of-nonnegative site that must return a finite ball. */
static void test_simdiag_commutator_site(void)
{
    const slong prec = 53;

    /* A = 0.5 I + 1.5 X (exact): eigenvalues 0.5 +/- 1.5 = {2, -1}, gap 3 (provable),
     * eigenbasis |+/->. A is the GAPPED pivot. B = 0.5 I + t X with t STRADDLING ~0:
     * a polynomial in X, so [A,B] = 0 mathematically (shared X basis) but its formed
     * enclosure STRADDLES 0 (the commuting regime simdiag selects a pivot for) — the
     * commutator_norm_arb arb_sqrtpos site. B is (near) degenerate (eigenvalues
     * 0.5 +/- t ~ 0.5), so A wins the larger-gap pivot. Pi = A's lambda_min (=-1)
     * projector |-><-|, giving a1 = -1, a2 = 2; b1, b2 ~ 0.5. */
    const double _Complex Ad[4] = {0.5, 1.5, 1.5, 0.5};
    acb_mat_t A;
    rac_2x2_d_to_acb_mat(A, Ad);

    acb_mat_t B;
    build_straddle_sX(B, 0.5, 0.0, -50); /* 0.5 I + (~0) X -> degenerate, [A,B] straddles */

    acb_mat_t Pi;
    acb_mat_init(Pi, 2, 2);
    arb_t a1, a2, b1, b2;
    arb_init(a1); arb_init(a2); arb_init(b1); arb_init(b2);
    rac_simdiag_arb(A, B, Pi, a1, a2, b1, b2, prec);

    /* Finiteness + correctness: the straddling commuting pair yields finite
     * eigenvalue balls (the routine completed; the sqrtpos sites it traverses for the
     * gaps/op-norm/projector returned finite balls). */
    RAC_CHECK_MSG(arb_is_finite(a1) && arb_is_finite(a2) &&
                  arb_is_finite(b1) && arb_is_finite(b2),
                  "§C8 rac_simdiag: eigenvalue ball is nan/inf (commutator-norm site)");
    /* VALUE: A's eigenvalues are {2,-1}, B's are ~{0.5,0.5}. Pi is A's lambda_min
     * (=-1) projector, so (a1 on Pi) = -1, (a2 on complement) = 2; b1,b2 ~ 0.5. */
    RAC_CHECK_CERTIFIED(a1, -1.0);
    RAC_CHECK_CERTIFIED(a2, 2.0);
    /* b1,b2 ~ 0.5: assert finite + close to 0.5 (the straddle only perturbs ~1e-15). */
    {
        arb_t wide, slack;
        arf_t y;
        arb_init(wide); arb_init(slack); arf_init(y);
        arb_set_d(slack, 1e-12);
        arb_set(wide, b1); arb_add_error(wide, slack); arf_set_d(y, 0.5);
        RAC_CHECK_MSG(arb_contains_arf(wide, y), "§C8 simdiag b1 not ~0.5");
        arb_set(wide, b2); arb_add_error(wide, slack);
        RAC_CHECK_MSG(arb_contains_arf(wide, y), "§C8 simdiag b2 not ~0.5");
        arb_clear(wide); arb_clear(slack); arf_clear(y);
    }

    arb_clear(a1); arb_clear(a2); arb_clear(b1); arb_clear(b2);
    acb_mat_clear(Pi); acb_mat_clear(A); acb_mat_clear(B);
}

int main(void)
{
    test_layer0_gap_and_opnorm();      /* (S1),(S2) */
    test_transitivity_residual_site(); /* (S3) */
    test_commutator_tri_site();        /* (S4) */
    test_simdiag_commutator_site();    /* (S5) */
    rac_test_report("test_arb_sqrt_zero_straddle");
    printf("test_arb_sqrt_zero_straddle: all assertions passed\n");
    return 0;
}
