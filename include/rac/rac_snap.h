/* rac_snap.h — the SNAPPING operator S and its exact-equality oracle (the
 * snapping lemma). Layer 1 of paper/DEPENDENCY_GRAPH.md, a sibling of pinching:
 * it sits directly on the 2x2 Hermitian spectral primitive (rac_qubit2x2.h) and
 * is reused by thm:snapping-2-local-hamiltonian-term and the two snapping rounds
 * of thm:transforming-hamiltonian.
 *
 * GROUND TRUTH (paper/src/main.tex, arXiv:2605.26096).
 *  - def:snapping-operator (main.tex:1319-1325). The snapping operation is the
 *    (NONLINEAR) map
 *        "S : Herm(C^2) -> Herm(C^2),   X -> S(X) := lambda_max(X) I"
 *    (main.tex:1322), where lambda_max(X) is the largest eigenvalue of X. The
 *    output is ALWAYS a multiple of the identity, hence commutes with EVERY
 *    matrix — contrast pinching, whose output commutes only with the pivot A
 *    (CLAUDE.md "Pinch lands you in the pivot's eigenbasis, snap removes a
 *    qubit"). S is nonlinear (lambda_max is nonlinear in X): do NOT assume
 *    S(X+Y) = S(X)+S(Y). Idempotent: S(S(X)) = S(X) since lambda_max(c I) = c.
 *  - lemma:snapping-hermitian-qubit-hermitian-operator (main.tex:1326-1337,
 *    EXACT EQUALITY — not an inequality). For B in Herm(C^2) with spectral
 *    decomposition B = lambda_min Pi + lambda_max (I - Pi),
 *        "||B - S(B)|| = lambda_max(B) - lambda_min(B) = Delta(B)"
 *    (main.tex:1333-1334), where Delta(B) is the spectral gap. Proof
 *    (main.tex:1339-1369): diagonalize B WLOG, S(B) = lambda_max I, so
 *    S(B) - B = diag(Delta(B), 0); the operator norm of a Hermitian = max|eig|,
 *    hence = Delta(B). This is one of the two cleanest oracles in the paper (with
 *    thm:pinch); a correct implementation reproduces it to machine precision, NOT
 *    merely an inequality (CLAUDE.md callout; paper/FINDINGS.md §A2).
 *
 * CONVENTION IS LOAD-BEARING (paper/FINDINGS.md §C2, CLAUDE.md §C2). The paper
 * snaps to lambda_max(X) I, costing EXACTLY Delta(X). A midpoint snap
 * ((lambda_max+lambda_min)/2) I would cost Delta(X)/2 and could tighten the
 * headline constant 216 — but the paper uses lambda_max, and so do we, for
 * fidelity. The exact-equality oracle ||B - S(B)|| == Delta(B) REJECTS a midpoint
 * snap (it would give Delta/2), guarding the convention numerically.
 *
 * NO GAP PRECONDITION (contrast pinching). Snapping needs only lambda_max, no
 * eigenvector, so a DEGENERATE B (Delta(B) = 0, e.g. any multiple of I) is fine:
 * S(B) = B and the error is 0. We therefore use the Pi_min == NULL path of
 * rac_2x2_herm_eig_d (eigenvalues only, no gap precondition), which tolerates
 * degeneracy. The only fail-loud guard (Rule 4) is Hermiticity: S is defined on
 * Herm(C^2), so a non-Hermitian B is a loud error.
 *
 * THE NORM (CLAUDE.md callout). B - S(B) = B - lambda_max(B) I is HERMITIAN with
 * eigenvalues (lambda_min - lambda_max, 0) = (-Delta, 0); its operator norm is
 * Delta(B) via the HERMITIAN op-norm max(|lambda_min|,|lambda_max|)
 * (rac_2x2_opnorm_herm_d) — unlike pinch, whose B - P_A(B) is non-Hermitian.
 *
 * STORAGE CONVENTION (rac.h). Every 2x2 operator is a length-4 ROW-MAJOR
 * `double _Complex` buffer [A00, A01, A10, A11], i.e. A[i*2 + j] = entry (i,j).
 *
 * TWO NUMBER PATHS (CLAUDE.md "Implementation stack").
 *  - double path (suffix _d): the fast prec=53 anchor.
 *  - arb  path (suffix _arb): FLINT acb, the certified enclosure. It computes the
 *    SAME S(B) = lambda_max(B) I with the certified lambda_max from
 *    rac_2x2_herm_eig_arb. The primary cross-check is double vs arb@prec=53.
 */
#ifndef RAC_SNAP_H
#define RAC_SNAP_H

#include <complex.h>

#include <flint/acb_mat.h>
#include <flint/arb.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ---- double path (suffix _d) --------------------------------------------- */

/* SNAP the Hermitian B: out = S(B) = lambda_max(B) I (def:snapping-operator,
 * main.tex:1322), the multiple of identity that commutes with everything. Both
 * buffers are length-4 row-major; `out` may alias B. Returns lambda_max(B) (the
 * value placed on the diagonal of out), so callers that already need the cost
 * Delta(B) = lambda_max - lambda_min do not recompute the eigenvalues. Asserts B
 * is Hermitian (S : Herm(C^2) -> Herm(C^2), Rule 4); imposes NO gap precondition
 * — a degenerate B (Delta = 0) snaps to itself with error 0. */
double rac_2x2_snap_d(double _Complex out[4], const double _Complex B[4]);

/* ---- arb path (suffix _arb; certified balls at precision `prec`) ---------- */

/* SNAP the Hermitian B in the certified (acb) path: out = lambda_max(B) I, with
 * lambda_max the certified top eigenvalue from rac_2x2_herm_eig_arb (no
 * eigenvector, so degeneracy is fine). `out` must be an initialized 2x2
 * acb_mat_t; B is a 2x2 acb_mat_t (out may alias B). Asserts B is (numerically)
 * Hermitian. */
void rac_2x2_snap_arb(acb_mat_t out, const acb_mat_t B, slong prec);

#ifdef __cplusplus
}
#endif

#endif /* RAC_SNAP_H */
