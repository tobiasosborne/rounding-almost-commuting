# types_apps.jl — the Section-6 APPLICATION value-types: the native-Julia mirrors of
# the C result structs the application cores return (rac_npc_t, rac_gibbs_t,
# rac_comham_t, rac_hamsim_t), plus the ACLH->CLH reduction result RacAclh (the
# rac_aclh_to_clh_d output tuple). bead rac-8f7.8.
#
# Split out per house Rule 10 (<=200 LOC, by concern): the INPUT/OUTPUT rounding
# types live in types.jl / types_rounded.jl; THIS file holds the four application
# result types. Same conventions as the sibling
# ../almost-idempotent-channels/julia/.../src/types_*.jl: immutable structs, one
# field per C struct member with the SAME name, accessors next to the type, NO ccall
# (the ccall verbs that POPULATE these live in ccall_apps.jl / api.jl).
#
# FIELD FIDELITY (Rule 5/acceptance — "each value-type's fields match the C struct").
# Each struct mirrors a C typedef VERBATIM in field name and order; the ccall layer
# copies each member into the value-type, so a renamed/reordered field is caught by the
# field-name assertions in test_apps.jl. These are PLAIN report types: the result
# structs (rac_npc_t/rac_gibbs_t/rac_comham_t) are pure scalars; rac_hamsim_t owns
# buffers C-side but we copy out Hhat (RacRounded) and Delta (RacHamiltonian) into
# native Julia and free the C side (ccall_apps_sim.jl), so RacHamsim too is plain data.

# ============================================================================
# RacAclh — the (gamma,eps)-2-ACLH -> (gamma')-2-CLH reduction result
# (rac_aclh_to_clh_d, rac_aclh.h:123; thm:aclh-to-clh-reduction, main.tex:1881)
# ============================================================================

"""
    RacAclh

The result of the linear-time `(gamma, eps)-2-ACLH -> (gamma')-2-CLH` reduction
(thm:aclh-to-clh-reduction, main.tex:1881), `gamma' = gamma - 432 eps^{1/6}`. The
C entry point `rac_aclh_to_clh_d` (rac_aclh.h:123) writes the rounded EXACTLY
COMMUTING `Hhat` plus the shifted thresholds; this collects them. Fields:
  * `Hhat`   — the rounded commuting Hamiltonian `H'` (`rac_rounded_t *Hp`);
  * `a`,`b`  — the ORIGINAL promise thresholds (echoed for the record);
  * `ap`     — `a + 216 m eps^{1/6}` (the YES floor rises; `*ap`);
  * `bp`     — `b - 216 m eps^{1/6}` (the NO ceiling drops; `*bp`);
  * `gammap` — `(b-a)/m - 432 eps^{1/6} = gamma - 432 eps^{1/6}` (`*gammap`; §A6);
  * `shift`  — the realized `|lambda_min(H') - lambda_min(H)|`, certified
               `<= 216 m eps^{1/6}` (the function's return value).
The 216-vs-432 distinction (paper/FINDINGS.md §A6) is delegated to the C side: BOTH
thresholds move inward by `216 m eps^{1/6}`, so the RELATIVE gap shrinks by
`432 eps^{1/6}`.
"""
struct RacAclh
    Hhat::RacRounded      # the rounded commuting H'             (rac_rounded_t *Hp)
    a::Float64            # original YES threshold               (input a)
    b::Float64            # original NO threshold                (input b)
    ap::Float64           # a + 216 m eps^{1/6}                  (*ap)
    bp::Float64           # b - 216 m eps^{1/6}                  (*bp)
    gammap::Float64       # gamma - 432 eps^{1/6}                (*gammap)
    shift::Float64        # |lambda_min(H')-lambda_min(H)| <= 216 m eps^{1/6}  (return)
end

rounded(R::RacAclh) = R.Hhat

# ============================================================================
# RacNpc — the NP-containment verdict (rac_npc_t, rac_npc.h:97-105;
# corollary:NP-Containment, main.tex:1896)
# ============================================================================

"""
    RacNpc

The NP-containment verdict + the certification scalars the decision rests on.
Mirrors the C struct (rac_npc.h:97-105) VERBATIM:

    typedef struct {
        int    in_np;          double gamma;   double gammap;  double thr;
        double margin;         double max_pair_comm;
    } rac_npc_t;

returned by `rac_npc_in_np_d` (rac_npc.h:126). The verdict is
`gamma - 432 eps^{1/6} >= thr` (corollary:NP-Containment, main.tex:1898): TRUE
places the reduced (gammap)-2-CLH instance in NP via the EXTERNAL Bravyi-Vyalyi
thm:clh-in-np (main.tex:1186). Fields:
  * `in_np`         — the verdict (`gammap >= thr`; C `int` -> Julia `Bool`);
  * `gamma`         — input relative gap `(b-a)/m` (defn:k-LH, main.tex:1111);
  * `gammap`        — reduced gap `gamma - 432 eps^{1/6}` (§A6);
  * `thr`           — the `1/poly(n)` admissibility threshold tested against;
  * `margin`        — `gammap - thr` (`>= 0` iff `in_np`; the decision distance);
  * `max_pair_comm` — `max ‖[ĥ_I, ĥ_J]‖` of the reduced `Ĥ` (~0; the NP-witness
                      existence certificate, exact commutation).
"""
struct RacNpc
    in_np::Bool          # verdict gammap >= thr               (rac_npc_t.in_np)
    gamma::Float64       # input relative gap (b-a)/m          (rac_npc_t.gamma)
    gammap::Float64      # gamma - 432 eps^{1/6}               (rac_npc_t.gammap)
    thr::Float64         # 1/poly(n) admissibility threshold   (rac_npc_t.thr)
    margin::Float64      # gammap - thr                        (rac_npc_t.margin)
    max_pair_comm::Float64  # max ‖[ĥ_I,ĥ_J]‖ of reduced Ĥ    (rac_npc_t.max_pair_comm)
end

# ============================================================================
# RacGibbs — the Gibbs-sampling reduction verdict (rac_gibbs_t, rac_gibbs.h:125-133;
# thm:gibbs-reduction, main.tex:1935)
# ============================================================================

"""
    RacGibbs

The Gibbs-reduction verdict + the certification scalars. Mirrors the C struct
(rac_gibbs.h:125-133) VERBATIM:

    typedef struct {
        int    param_ok;       double rounding_err;  double round_bound;
        double capel_rhs;      double gibbs_dist;     double total_err;
        double delta;
    } rac_gibbs_t;

returned by `rac_gibbs_reduction_d` (rac_gibbs.h:186), realizing thm:gibbs-reduction
(main.tex:1935): a `(H, beta, delta)`-Gibbs-sampling task reduces to a
`(Ĥ, beta, delta/2)` one for the commuting `Ĥ`. Fields:
  * `param_ok`     — eq:paramrters `216 m eps^{1/6} <= ln(1+delta/2)/2beta`
                     (C `int` -> Julia `Bool`);
  * `rounding_err` — `‖H - Ĥ‖` (assembled; `<= round_bound`);
  * `round_bound`  — `216 m eps^{1/6}` (the HEADLINE op-norm bound);
  * `capel_rhs`    — `e^{2 beta ‖H-Ĥ‖} - 1` (the EXTERNAL Capel RHS, prop:continuity);
  * `gibbs_dist`   — `‖ρ_β(H) - ρ_β(Ĥ)‖₁` (measured, the trace-norm distance);
  * `total_err`    — `delta/2 + capel_rhs` (the composed budget; `<= delta` when
                     `param_ok`);
  * `delta`        — the outer target precision.
The Capel inequality `gibbs_dist <= capel_rhs` (prop:continuity, main.tex:1925) is
VERIFIED on this witness, not proved (it is EXTERNAL).
"""
struct RacGibbs
    param_ok::Bool       # eq:paramrters holds                 (rac_gibbs_t.param_ok)
    rounding_err::Float64  # ‖H - Ĥ‖                            (rac_gibbs_t.rounding_err)
    round_bound::Float64   # 216 m eps^{1/6}                    (rac_gibbs_t.round_bound)
    capel_rhs::Float64   # e^{2 beta ‖H-Ĥ‖} - 1                (rac_gibbs_t.capel_rhs)
    gibbs_dist::Float64  # ‖ρ_β(H) - ρ_β(Ĥ)‖₁ (measured)       (rac_gibbs_t.gibbs_dist)
    total_err::Float64   # delta/2 + capel_rhs                 (rac_gibbs_t.total_err)
    delta::Float64       # outer target precision              (rac_gibbs_t.delta)
end

# ============================================================================
# RacComham — the e^{iHt} = prod e^{ih_i t} factorization verdict (rac_comham_t,
# rac_comham.h:115-120; lem:com-ham-fast, main.tex:1959)
# ============================================================================

"""
    RacComham

The commuting-Hamiltonian factorization verdict + certification scalars. Mirrors
the C struct (rac_comham.h:115-120) VERBATIM:

    typedef struct {
        double residual;       double max_pair_comm;  int commuting;  double t;
    } rac_comham_t;

returned by `rac_comham_factorize_d` (rac_comham.h:167), realizing the load-bearing
exact fact of lem:com-ham-fast (main.tex:1968):
`e^{iHt} = prod_i e^{i h_i t}` PRECISELY when the terms commute. Fields:
  * `residual`      — `‖e^{iHt} - prod_i e^{i h_i t}‖` (the exact oracle: ~0 iff
                      the input commutes, `>> 0` otherwise — the discriminating power);
  * `max_pair_comm` — `max_{i,j} ‖[h_i,h_j]‖` of the INPUT (commuting <=> ~0);
  * `commuting`     — `max_pair_comm <= comm_tol` (C `int` -> Julia `Bool`);
  * `t`             — the evolution time used.
"""
struct RacComham
    residual::Float64    # ‖e^{iHt} - prod e^{ih_i t}‖         (rac_comham_t.residual)
    max_pair_comm::Float64  # max ‖[h_i,h_j]‖ of the INPUT      (rac_comham_t.max_pair_comm)
    commuting::Bool      # max_pair_comm <= comm_tol           (rac_comham_t.commuting)
    t::Float64           # the evolution time                  (rac_comham_t.t)
end

# ============================================================================
# RacHamsim — the H = Hat-H + Delta interaction-picture decomposition (rac_hamsim_t,
# rac_hamsim.h:94-104; sketch:ham-sim, main.tex:1975)
# ============================================================================

"""
    RacHamsim

The `H = Ĥ + Δ` decomposition + certification scalars. Mirrors the C struct
(rac_hamsim.h:94-104) VERBATIM in scalar fields:

    typedef struct {
        rac_rounded_t   Hhat;        rac_hamiltonian_t Delta;
        double alpha_A;  double alpha_B;  double bound_B;  double bound_A;
        double decomp_resid;
    } rac_hamsim_t;

returned by `rac_hamsim_decompose_d` (rac_hamsim.h:122), realizing the numeric
content of sketch:ham-sim (main.tex:1977): the "fast" commuting part `Ĥ` and the
"slow" part `Δ_I = h_I - ĥ_I`. The C side owns malloc'd buffers (`Hhat`,
`Delta.terms`); the ccall layer copies them into native Julia and frees the C side
(rac_hamsim_clear). Fields:
  * `Hhat`         — the exactly-commuting "fast" part `Ĥ` (the HEADLINE output);
  * `Delta`        — the "slow" part `Δ_I = h_I - ĥ_I`, same supports as the input;
  * `alpha_A`      — `‖Ĥ_full‖` (= `‖H'‖`; `<= m(1+216 eps^{1/6})`, §F5);
  * `alpha_B`      — `‖Δ_full‖` (= `‖H - Ĥ‖`; `<= 216 m eps^{1/6}`; the norm the
                     speedup scales in — the headline feature);
  * `bound_B`      — the spec `216 m eps^{1/6}` (the `alpha_B` ceiling);
  * `bound_A`      — the rigorous `m(1+216 eps^{1/6})` (the `alpha_A` ceiling, §F5);
  * `decomp_resid` — `‖H_full - (Ĥ_full + Δ_full)‖` (~0, asserted).
"""
struct RacHamsim
    Hhat::RacRounded     # the commuting "fast" part Ĥ          (rac_hamsim_t.Hhat)
    Delta::RacHamiltonian  # the "slow" part Δ_I = h_I - ĥ_I    (rac_hamsim_t.Delta)
    alpha_A::Float64     # ‖Ĥ_full‖                            (rac_hamsim_t.alpha_A)
    alpha_B::Float64     # ‖Δ_full‖ = ‖H - Ĥ‖                  (rac_hamsim_t.alpha_B)
    bound_B::Float64     # 216 m eps^{1/6}                     (rac_hamsim_t.bound_B)
    bound_A::Float64     # m(1+216 eps^{1/6})                  (rac_hamsim_t.bound_A)
    decomp_resid::Float64  # ‖H_full-(Ĥ_full+Δ_full)‖          (rac_hamsim_t.decomp_resid)
end

rounded(R::RacHamsim) = R.Hhat
