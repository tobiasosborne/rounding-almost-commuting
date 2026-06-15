/* rac_pinch_arb.c — certified (arb/acb) path of the PINCHING operator P_A
 * (Layer 1). Computes the SAME P_A(B) = Pi B Pi + (I-Pi) B (I-Pi) as the double
 * path (rac_pinch.c) with FLINT acb arithmetic, returning a verified enclosure.
 *
 * DEFINITION (def:pinching-operator, main.tex:1213-1214):
 *     P_A(B) = Pi B Pi + (I - Pi) B (I - Pi),  Pi the lambda_min projector of A.
 * thm:pinch (main.tex:1229-1234) gives the exact equalities
 *     [P_A(B), A] = 0   and   ||B - P_A(B)|| = ||[B,A]|| / Delta(A);
 * the arb path is what CERTIFIES these to tight balls (CLAUDE.md "Implementation
 * stack" (iii)).
 *
 * REUSE (Law 2): Pi comes from rac_2x2_herm_eig_arb (FROZEN Layer-0 primitive),
 * which asserts A Hermitian and a provably positive gap Delta(A) > 0 before
 * forming the projector (paper/FINDINGS.md §C1). All matrix products are
 * acb_mat_mul; no bespoke arb linear algebra.
 */
#include "rac/rac_pinch.h"

#include "rac/rac_qubit2x2.h"

void rac_2x2_pinch_arb(acb_mat_t out, const acb_mat_t A, const acb_mat_t B,
                       slong prec)
{
    /* Pi = certified lambda_min projector of A. Requesting Pi asserts A is
     * (numerically) Hermitian AND Delta(A) > 0 (FINDINGS §C1). */
    acb_mat_t Pi, Qi, t, PiBPi, QiBQi;
    acb_mat_init(Pi, 2, 2);
    arb_t lmin, lmax;
    arb_init(lmin); arb_init(lmax);
    rac_2x2_herm_eig_arb(lmin, lmax, Pi, A, prec);
    arb_clear(lmin); arb_clear(lmax);

    /* Qi = I - Pi. */
    acb_mat_init(Qi, 2, 2);
    acb_mat_one(Qi);                 /* identity */
    acb_mat_sub(Qi, Qi, Pi, prec);   /* I - Pi   */

    acb_mat_init(t, 2, 2);
    acb_mat_init(PiBPi, 2, 2);
    acb_mat_init(QiBQi, 2, 2);

    acb_mat_mul(t, Pi, B, prec);        /* Pi B            */
    acb_mat_mul(PiBPi, t, Pi, prec);    /* Pi B Pi         */
    acb_mat_mul(t, Qi, B, prec);        /* (I-Pi) B        */
    acb_mat_mul(QiBQi, t, Qi, prec);    /* (I-Pi) B (I-Pi) */

    acb_mat_add(out, PiBPi, QiBQi, prec); /* P_A(B) */

    acb_mat_clear(Pi); acb_mat_clear(Qi); acb_mat_clear(t);
    acb_mat_clear(PiBPi); acb_mat_clear(QiBQi);
}
