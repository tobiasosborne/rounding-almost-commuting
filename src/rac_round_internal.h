/* rac_round_internal.h — private shared types/declarations for the rounding
 * algorithm (thm:transforming-hamiltonian), split across rac_round.c,
 * rac_round_pivot.c, rac_round_verify.c, rac_round_arb.c (Rule 10). NOT a public
 * header (lives in src/, not include/); the public surface is rac_round.h.
 */
#ifndef RAC_ROUND_INTERNAL_H
#define RAC_ROUND_INTERNAL_H

#include <complex.h>

#include "rac/rac_opnxn.h"

/* a Hamiltonian term as it travels through STEPS A/B: the snapped/unchanged 4x4
 * term, its support (s,r), its locality LEVEL (2/1/0 = H^snp_{2,1,0}), and for a
 * level-1 term the nontrivial qubit `loc` and its 2x2 part `g`. */
typedef struct {
    int s, r;                 /* support, 0 <= s < r < n. */
    int level;                /* 2, 1, or 0 (H^snp_2 / H^snp_1 / H^snp_0). */
    int loc;                  /* level-1: the qubit acted on nontrivially. */
    double _Complex h[16];    /* the H^snp term (4x4 row-major). */
    double _Complex g[4];     /* level-1: the 2x2 nontrivial factor on `loc`. */
} rac_work_term_t;

/* a per-qubit pivot R_i with its lemma parameters (kappa_i, zeta_i). */
typedef struct {
    int is_identity;          /* 1 => R_i = I (Case 1); 0 => R holds a 2x2 pivot. */
    double _Complex R[4];     /* the 2x2 gapped pivot (valid iff !is_identity). */
    double kappa;             /* kappa_i (commutativity param, main.tex:1716). */
    double zeta;              /* zeta_i (gap param; lemma eta_i := zeta_i, §E6). */
} rac_pivot_t;

/* STEP A: gapped-both (level 2) or snap one factor (level 1) (rac_round_snap.c). */
void rac_round_step_a_term(rac_work_term_t *wt, const double _Complex hin[16],
                           int s, int r, double eta_2);

/* STEP B: (i,eta_1)-gapped (keep level 1) or snap to c I (level 0)
 * (rac_round_snap.c). */
void rac_round_step_b_term(rac_work_term_t *wt, double eta_1);

/* STEP C: assign (R_i, kappa_i, zeta_i) for every qubit (rac_round_pivot.c). */
void rac_round_select_pivots(rac_pivot_t *piv, int n, const rac_work_term_t *wt,
                             int m, double eps, double eta_1, double eta_2,
                             double eps_1);

/* swap the two tensor factors of a 4x4 (defined in rac_round_snap.c). */
void rac_round_swap_factors16(double _Complex out[16], const double _Complex h[16]);

#endif /* RAC_ROUND_INTERNAL_H */
