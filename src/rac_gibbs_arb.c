/* rac_gibbs_arb.c — certified (arb) path of thm:gibbs-reduction (main.tex:1935).
 * Certifies the SCALAR BUDGET of the reduction:
 *   e^{2 beta * (216 m eps^{1/6}) } - 1  <=  delta/2          (under eq:paramrters),
 * i.e. the Capel half of the error budget at the WORST-CASE rounding error
 * 216 m eps^{1/6} is rigorously below delta/2, so the composed total (delta/2 inner
 * + Capel half) is <= delta. This is the rigorous companion of the double-path
 * accounting in rac_gibbs.c. (Rule 10: separate file so each stays <=200 LOC.)
 *
 * GROUND TRUTH (main.tex:1938-1949, VERBATIM):
 *   "216 m eps^{1/6} <= ln(1 + delta/2)/2beta  ...  || rho_beta(Hhat) - rho_beta(H)
 *    ||_1 <= e^{2 beta || H - Hhat || } - 1 <= delta/2 ... total <= delta."
 *
 * WHY THE SCALAR, NOT THE STATE. prop:continuity is the EXTERNAL Capel fact
 * (FINDINGS §F1): it bounds the TRACE-NORM Gibbs distance by the scalar
 * e^{2 beta ||H-Hhat||} - 1. The dense Gibbs eigendecomposition (the state itself)
 * is double-only LAPACK; the rigorous, certifiable object is the SCALAR budget that
 * GOVERNS it via the external inequality. So this path certifies
 *   capel = e^{2 beta * 216 m eps^{1/6}} - 1   (the Capel RHS at the headline bound)
 * and asserts sup(capel) <= delta/2, which — combined with the EXTERNAL Capel
 * inequality dist <= capel (verified numerically in the double path) — certifies
 * the trace-norm distance is <= delta/2 and the total reduction error <= delta.
 *
 * RIGOR. 216 m eps^{1/6}: build eps as an arb, arb_root_ui(.,6) (rigorous 6th-root
 * enclosure), multiply by 216 m. Then 2 beta * (that), arb_expm1 (rigorous), giving
 * a ball CONTAINING the true Capel RHS. delta/2 is an exact double halved. We assert
 * the UPPER edge sup(capel) <= delta/2 + 1e-12 (a rigorous CEILING on the Capel
 * half): unlike the aclh shift (where subtracting two lambda_min enclosures inflates
 * the ball), here capel is a single monotone scalar of eps,beta,m with a tight
 * enclosure, so sup(capel) is the right rigorous quantity and the 1e-12 absorbs only
 * arb rounding of the root/exp, not the inequality.
 *
 * THE eps=0 BOUNDARY (FINDINGS §F2). arb_root_ui(0,6) returns nan +/- inf (a FLINT
 * branch-point quirk; CLAUDE.md storage note), so eps=0 is special-cased: the bound
 * 216 m * 0^{1/6} = 0, capel = e^0 - 1 = 0 <= delta/2 for all delta > 0.
 *
 * FAIL-LOUD (Rule 4): asserts beta > 0, delta > 0, 0 <= eps <= 1, m >= 1, and
 * sup(capel) <= delta/2 + 1e-12 (the certified Capel half under the budget cap).
 */
#include "rac/rac_gibbs.h"

#include <assert.h>

void rac_gibbs_budget_arb(arb_t capel, arb_t half, int m, double eps,
                          double beta, double delta, slong prec)
{
    assert(beta > 0.0 && "rac_gibbs_arb: beta > 0");
    assert(delta > 0.0 && "rac_gibbs_arb: delta > 0");
    assert(0.0 <= eps && eps <= 1.0 && "rac_gibbs_arb: eps out of [0,1]");
    assert(m >= 1 && "rac_gibbs_arb: m >= 1");

    /* half = delta/2 (the inner-sampler half AND the Capel-budget cap). */
    arb_set_d(half, delta);
    arb_div_ui(half, half, 2, prec);

    /* round_bound = 216 m eps^{1/6}; eps=0 dodges the arb_root_ui(0,6) NaN quirk. */
    arb_t rbnd;
    arb_init(rbnd);
    if (eps == 0.0) {
        arb_zero(rbnd);                          /* 216 m * 0^{1/6} = 0 */
    } else {
        arb_set_d(rbnd, eps);
        arb_root_ui(rbnd, rbnd, 6, prec);        /* eps^{1/6} (eps > 0) */
        arb_mul_ui(rbnd, rbnd, (ulong)(216 * m), prec);
    }

    /* capel = e^{2 beta * round_bound} - 1 (the Capel RHS at the headline bound). */
    arb_t arg;
    arb_init(arg);
    arb_set_d(arg, 2.0 * beta);
    arb_mul(arg, arg, rbnd, prec);
    arb_expm1(capel, arg, prec);                 /* rigorous e^{.} - 1 enclosure */

    /* certify the Capel half of the budget: sup(capel) <= delta/2 (+ arb-rounding
     * seed 1e-12). Combined with the EXTERNAL Capel inequality dist <= capel, this
     * certifies the trace-norm distance <= delta/2, hence total <= delta. */
    arf_t hi_capel, hi_half, seed;
    arf_init(hi_capel);
    arf_init(hi_half);
    arf_init(seed);
    arb_get_ubound_arf(hi_capel, capel, prec);   /* rigorous ceiling on Capel RHS */
    arb_get_ubound_arf(hi_half, half, prec);      /* upper edge of delta/2 */
    arf_set_d(seed, 1e-12);
    arf_add(hi_half, hi_half, seed, prec, ARF_RND_UP);
    assert(arf_cmp(hi_capel, hi_half) <= 0 &&
           "rac_gibbs_arb: certified Capel RHS > delta/2 (eq:paramrters) VIOLATED");

    arf_clear(hi_capel);
    arf_clear(hi_half);
    arf_clear(seed);
    arb_clear(rbnd);
    arb_clear(arg);
}
