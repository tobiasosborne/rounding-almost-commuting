# MODULE_PLAN.md — rounding-almost-commuting

Module plan for implementing arXiv:2605.26096 (Faisal, Natarajan, Poremba,
*Rounding Almost Commuting Hamiltonians*) as a faithful, bound-certified C core
with a Julia `ccall` layer. Read `CLAUDE.md` first (the mandate, the Laws, the
rules); read the relevant `paper/shards/shard-*.md` before touching a module.
This file is the shard index, the result→module map, the module DAG, and the
ABI sketch; it is durable and is updated when the structure changes.

> **Status: the C core is COMPLETE.** Unlike the sibling at MODULE_PLAN time,
> every labelled result of the paper (Layers 0–5) already has a faithful, double-
> /arb-certified, adversarially-reviewed C implementation (see `HANDOFF.md`;
> beads epics `rac-bsi`, `rac-iu1`, `rac-h2h`, all closed). Each row below carries
> a **DONE** annotation with the realizing `src/` file(s). The plan therefore
> reads as a *map of the built artifact* and the contract for the remaining work
> (the Julia high-level API marshaling, deferred to a later wave).

> **Not constructivization — faithful realization + bound certification.** This
> paper's main theorem is already a constructive, finite, terminating algorithm
> built from elementary 2x2 Hermitian linear algebra (`CLAUDE.md` "What this is").
> Our value-add is the literate implementation, the double-vs-arb cross-check, and
> the numerical certification of every error bound the paper proves. The bound is
> the spec; the arb path certifies it.

## Goal recap

Given a 2-local qubit Hamiltonian `H = sum_I h_I` on `n` qubits, `m` terms, each
`||h_I|| <= 1`, whose terms pairwise `eps`-almost commute (`||[h_I,h_J]|| <= eps`,
`0 < eps <= 1`), compute in deterministic classical time `O(m)` a nearby
**exactly commuting** 2-local qubit Hamiltonian `Hhat = sum_I hat_h_I` with

- `[hat_h_I, hat_h_J] = 0` (`eq:exact-commutation`, `main.tex:1614`),
- `||hat_h_I - h_I|| <= 216 eps^{1/6}` (`eq:overall-rounding-term-error`, `main.tex:1620`),
- `||Hhat - H|| <= 216 m eps^{1/6}` (`eq:rounding-error`, `main.tex:1623`).

The headline is `thm:transforming-hamiltonian` (`main.tex:1601`). Consequences
(Section 6): the `eps`-almost-commuting 2-local qubit LH problem is in NP when the
relative gap `gamma >> eps^{1/6}` (`corollary:NP-Containment`); plus a Gibbs-
sampling reduction (`thm:gibbs-reduction`) and a Hamiltonian-simulation sketch
(`sketch:ham-sim`). Tight C + FLINT/arb (certified) cores; Julia `ccall` package.

**Two distinct small parameters** (`CLAUDE.md` callout): `eps` (the commutator
budget) and `eta` (the gap threshold). Never identify them. The algorithm runs two
snapping rounds, `eta_2 = eps^{1/3}` then `eta_1 = sqrt(eps + 16 eta_2) <= 5 eps^{1/6}`,
tracking two commutator budgets `eps_2 = eps`, `eps_1 = eps + 16 eta_2`
(`main.tex:1779`). **The norm is the operator norm throughout** (`main.tex:993`),
not the cb-norm (contrast the sibling).

## Shard index (the per-result analysis lives here)

The paper is a single file (`paper/src/main.tex`, 1993 lines) decomposed into six
per-region shards. Each shard carries the faithful statement (exact constants),
proof method, the numeric primitive realizing it, the inequality to certify, a
cross-check oracle, precision notes, dependencies, and risks/typos. Do not
duplicate them here; read the shard before the code.

| Shard | Region | `main.tex` lines | Drives modules |
|---|---|---|---|
| A | §1 Introduction + Technical Overview | 161–965 | (roadmap, worked oracles `main.tex:483`, `main.tex:748`) `rac_round`, `rac_double_cheese` |
| B | §2 Preliminaries | 966–1192 | `rac_pauli`, `rac_simdiag`, `rac_commutator_tri`, `rac_op_norm_ptrace`, `rac_weyl`; problem defs (types) |
| C | §3 Commutativity in qubit world | 1195–1422 | `rac_pinch`, `rac_snap`, `rac_transitivity`, `rac_transitivity_almost` |
| D | §4 Local-to-global framework | 1424–1596 | `rac_pauli` (local decomp), `rac_gapped_pauli`, `rac_opnorm_orthog`, `rac_comm_propagates`, `rac_snap_2local` |
| E | §5 Main rounding theorem | 1598–1875 | `rac_double_cheese`, `rac_round` (`{,_snap,_pivot,_verify,_arb}`) |
| F | §6 Applications | 1877–1989 | `rac_aclh`, `rac_npc`, `rac_gibbs`, `rac_comham`, `rac_hamsim` |

## Result → module map

Each labelled result maps to the `src/` file realizing it. Every nontrivial
module ships **two number paths** (double `_d`, arb `_arb`), cross-checked
double-vs-arb@prec=53. `[ext]` marks a cited result we rely on but do not reprove
(realized as a numerical oracle / non-vacuity witness only). Status:
**DONE** = built, double+arb, adversarially reviewed, in the green suite.

| Result (`.tex` line) | Module (`src/`) | Header | Status |
|---|---|---|---|
| Pauli matrices (1078), `fact:pauli-properties` (1084) | `rac_pauli{,_arb}.c` | `rac_pauli.h` | DONE (§B1 `1/2` typo guarded) |
| `algebra-fact-pauli-decomposition` (1437) | `rac_pauli{,_arb}.c` (`local_pauli_decompose`) | `rac_pauli.h` | DONE |
| 2x2 Hermitian spectral infra (eig, gap, projector, op-norm, commutator) | `rac_qubit2x2{,_arb}.c` | `rac_qubit2x2.h` | DONE (closed-form vs `zheev`) |
| `fact:sim-diag` (1022) | `rac_simdiag{,_arb}.c` | `rac_simdiag.h` | DONE (larger-gap pivot) |
| `lem:transitivity-of-almost-commutatitivty` (999) | `rac_commutator_tri{,_arb}.c` | `rac_commutator_tri.h` | DONE |
| `fact:op-norm-ptrace` (1055) | `rac_op_norm_ptrace{,_arb}.c` | `rac_op_norm_ptrace.h` | DONE (general-PSD, §B2) |
| `fact:weyl-corollary` (1042) `[ext` Weyl`]` | `rac_weyl{,_arb}.c` | `rac_weyl.h` | DONE (lambda_min stability) |
| `def:pinching-operator` (1207), **`thm:pinch`** (1221, exact eq) | `rac_pinch{,_arb}.c` | `rac_pinch.h` | DONE (`||B-P_A(B)||=||[B,A]||/Delta(A)`) |
| `def:snapping-operator` (1319), **snapping lemma** (1326, exact eq) | `rac_snap{,_arb}.c` | `rac_snap.h` | DONE (`||B-S(B)||=Delta(B)`) |
| `lem:transitivity` (1373, gapped) | `rac_transitivity{,_arb}.c` | `rac_transitivity.h` | DONE |
| `lem:transitivity-almost` (1406, `<=6 eps/xi`) | `rac_transitivity_almost{,_arb}.c` | `rac_transitivity_almost.h` | DONE (§C9 self-term slack) |
| `def:gapped-pauli-decomp` (1470) | `rac_gapped_pauli{,_arb}.c` | `rac_gapped_pauli.h` | DONE (tri-state arb decision) |
| `lem:opnorm-orthog-components` (1483) | `rac_opnorm_orthog{,_arb}.c` | `rac_opnorm_orthog.h` | DONE |
| `thm:comm-propagates-down` (1534) | `rac_comm_propagates{,_arb}.c` | `rac_comm_propagates.h` | DONE (8x8 lift) |
| `thm:snapping-2-local-hamiltonian-term` (1570) | `rac_snap_2local{,_arb}.c` | `rac_snap_2local.h` | DONE (snap-to-lambda_max, `<=4 eta`) |
| `lemma:double-extra-cheese` (1803, multi-qubit pinch) | `rac_double_cheese{,_arb}.c` | `rac_double_cheese.h` | DONE (§A3 triangle `hat_h_ij` ~2e-16) |
| **`thm:transforming-hamiltonian`** (1601, HEADLINE) | `rac_round.c` + `rac_round_{snap,pivot,verify}.c` + `rac_round_arb.c` | `rac_round.h` | DONE (exact-comm 3.66e-16; ratio 0.0185) |
| `thm:aclh-to-clh-reduction` (1881) | `rac_aclh{,_arb}.c` | `rac_aclh.h` | DONE (`gamma' = gamma - 432 eps^{1/6}`) |
| `corollary:NP-Containment` (1896) `[ext` Bravyi-Vyalyi`]` | `rac_npc.c` | `rac_npc.h` | DONE (threshold + NP witness) |
| `thm:gibbs-reduction` (1935) `[ext` Capel`]` | `rac_gibbs{,_arb}.c` | `rac_gibbs.h` | DONE (Gibbs state + continuity) |
| `lem:com-ham-fast` (1959) `[ext` Solovay-Kitaev`]` | `rac_comham{,_arb}.c` | `rac_comham.h` | DONE (`e^{iHt} = prod e^{i h_i t}`) |
| `sketch:ham-sim` (1975) `[ext` Low-Wiebe`]` | `rac_hamsim.c` | `rac_hamsim.h` | DONE (`H = Hhat + Delta`, `||Delta|| <= 216 m eps^{1/6}`) |

**Infrastructure modules** (beyond the paper, needed by the certified path):

| Module (`src/`) | Header | Role | Status |
|---|---|---|---|
| `rac_op4x4{,_arb}.c` | `rac_op4x4.h` | 4x4 Hermitian operator norm (`LAPACKE_zheev` / `acb_mat_eig_global_enclosure`) | DONE |
| `rac_opnxn{,_arb}.c` | `rac_opnxn.h` | general n×n Hermitian operator norm (anchors on `rac_op4x4`) | DONE |
| `rac.c` | `rac.h` | `rac_version()`; storage-layout contract | DONE (tracer bullet) |

**External boundary** (relied on, NOT reproved; marked in docstrings): Weyl's
inequality (`fact:weyl-corollary`, `rac_weyl`), Bravyi-Vyalyi CLH∈NP
(`corollary:NP-Containment`, `rac_npc`), KKR baseline (context only, not built),
Capel Gibbs continuity (`thm:gibbs-reduction`, `rac_gibbs`), Solovay-Kitaev /
Dawson-Nielsen (`lem:com-ham-fast`, `rac_comham`), Low-Wiebe interaction-picture
simulation (`sketch:ham-sim`, `rac_hamsim`), Watrous Thm 6.12 contractivity of
positive unital maps (`lemma:double-extra-cheese`, `rac_double_cheese`). See
`paper/DEPENDENCY_GRAPH.md` "External dependencies" for the full table.

## Module DAG / build order

The full result DAG (registry table, edge-by-edge adjacency cited to the `.tex`
line where each dependency is invoked, mermaid render, edge corrections) lives in
**`paper/DEPENDENCY_GRAPH.md`** — the canonical source; this section summarizes it.
The build order is leaves-first topological, six layers ending at the headline
theorem, then the applications fan out. Within a layer the items are independent.
`<=200 LOC` per file (split as needed); each module ships double + arb, cross-
checked double-vs-arb@prec=53.

```
Layer 0  leaves (no internal deps)
  rac_pauli (Paulis + fact:pauli-properties)   rac_simdiag (fact:sim-diag)
  rac_commutator_tri (commutator triangle)     rac_op_norm_ptrace (ptrace bound)
  rac_weyl (fact:weyl-corollary; ext Weyl)      problem defs (types)
  rac_qubit2x2 / rac_op4x4 / rac_opnxn (Hermitian spectral infra)
  def:pinching-operator, def:snapping-operator
        |
Layer 1  qubit toolbox equalities + local decomposition
  rac_pinch (thm:pinch, EXACT eq)   rac_snap (snapping lemma, EXACT eq)
  rac_transitivity (lem:transitivity)
  rac_pauli::local_pauli_decompose (algebra-fact-pauli-decomposition)
  rac_opnorm_orthog (lem:opnorm-orthog-components)
        |
Layer 2  composite toolbox + local-to-global
  rac_transitivity_almost (lem:transitivity-almost)   <- pinch, transitivity, tri
  rac_gapped_pauli (def:gapped-pauli-decomp)          <- local decomp
  rac_comm_propagates (thm:comm-propagates-down)       <- local decomp, ptrace orthog
  rac_snap_2local (thm:snapping-2-local-hamiltonian-term) <- local decomp, gapped, snap
        |
Layer 3  main-theorem helper
  rac_double_cheese (lemma:double-extra-cheese)  <- local decomp, pinch, transitivity,
                                                    comm-propagates (+ ext Watrous)
        |
Layer 4  headline
  rac_round (thm:transforming-hamiltonian)  <- snap_2local, commutator_tri,
            comm_propagates, transitivity_almost, double_cheese, gapped_pauli,
            snap, pinch   [STEP A snap-2local -> B snap-1local -> C pivot -> D pinch]
        |
Layer 5  applications (fan-out, mutually independent)
  rac_aclh (thm:aclh-to-clh-reduction)  <- rac_round, rac_weyl
  rac_npc (corollary:NP-Containment)    <- rac_aclh (+ ext Bravyi-Vyalyi)
  rac_gibbs (thm:gibbs-reduction)        <- rac_round (+ ext Capel)
  rac_comham (lem:com-ham-fast)          <- (ext Solovay-Kitaev)
  rac_hamsim (sketch:ham-sim)            <- rac_round, rac_comham (+ ext Low-Wiebe)
```

The headline `rac_round` is the unique sink within the body; the four applications
consume it. The headline's four internal stages and their primitives:

```
STEP A  snap each 2-local term, gap eta_2 = eps^{1/3}         rac_snap_2local
STEP B  snap residual 1-local terms, gap eta_1 = sqrt(eps+16 eta_2)  rac_snap
STEP C  per-qubit pivot R_i (Case 1 / 2a / 2b), kappa_i, zeta_i  rac_gapped_pauli, rac_pauli
STEP D  global pinch by all R_i (the multi-qubit lemma)        rac_double_cheese
```

## C ABI surface (`include/rac/`)

The header `include/rac/rac.h` pins the **storage-layout contract**: complex
matrices crossing the ABI are ROW-MAJOR flat `double _Complex` arrays
(`A[i*c + j] = entry (i,j)`); a 2x2 qubit operator is 4 contiguous entries
`[A00, A01, A10, A11]`; a 2-local 4x4 term is 16 contiguous entries in the
`|i_s i_r>` basis (qubit `s` = HIGH bit). This matches FLINT `acb_mat` indexing,
so array<->`acb_mat` conversion is a transcription with no transpose. Any layout
change is an ABI break.

**Two number paths per module** (`CLAUDE.md` "Implementation stack"):

- **double path** — suffix `_d`, C99 `double _Complex`, LAPACK / closed-form 2x2;
  the fast prec=53 anchor.
- **arb path** — suffix `_arb` with an explicit `slong prec` argument, FLINT
  `acb_mat_t`/`arb_t`; the certified error balls. **The arb path is the point**
  (`CLAUDE.md` Law 2): it certifies the paper's inequalities to verified balls.

Fail-loud (`CLAUDE.md` Rule 4): routines `assert` Hermiticity, `||h|| <= 1`,
`0 < eps <= 1`, and the gapped precondition `Delta(A) > 0` before a pinch. The
library is compiled WITHOUT `-DNDEBUG` so these asserts stay live.

The certified-bound entry points return an **upper ball on the realized quantity
plus the paper's bound, and assert (rigorously) realized <= bound**. The exact-
equality oracles (`thm:pinch`, the snapping lemma) are certified as tight balls
around zero residual.

### Representative `_d` / `_arb` pairs (selected; see headers for the full list)

```c
/* qubit spectral infra (rac_qubit2x2.h) */
void   rac_2x2_herm_eig_d(const double _Complex A[4], double *lmin, double *lmax, ...);
double rac_2x2_gap_d(const double _Complex A[4]);
double rac_2x2_commutator_norm_d(const double _Complex A[4], const double _Complex B[4]);
void   rac_2x2_herm_eig_arb(arb_t lmin, arb_t lmax, acb_mat_t Pi_min, ...);
void   rac_2x2_gap_arb(arb_t gap, const acb_mat_t A, slong prec);

/* thm:pinch (rac_pinch.h) — EXACT equality oracle */
void rac_2x2_pinch_d  (double _Complex out[4], const double _Complex A[4], ...);
void rac_2x2_pinch_arb(acb_mat_t out, const acb_mat_t A, const acb_mat_t B, ...);

/* snapping lemma (rac_snap.h) — EXACT equality oracle, returns Delta(B) */
double rac_2x2_snap_d  (double _Complex out[4], const double _Complex B[4]);
void   rac_2x2_snap_arb(acb_mat_t out, const acb_mat_t B, slong prec);

/* Pauli extraction + local decomposition (rac_pauli.h) */
double _Complex rac_pauli_coeff_d(const double _Complex A[4], int a);   /* (1/2)Tr[sigma^a A], §B1 */
void rac_local_pauli_decompose_d(double _Complex As[4][4], const double _Complex h[16], ...);
void rac_pauli_coeff_arb(acb_t c, const acb_mat_t A, int a, slong prec);

/* gapped Pauli decision (rac_gapped_pauli.h) — tri-state under arb */
int                    rac_2x2_s_gapped_d  (const double _Complex h[16], double eta, ...);
rac_gapped_decision_t  rac_2x2_s_gapped_arb(const acb_mat_t h, double eta, ...);

/* lemma:double-extra-cheese (rac_double_cheese.h) */
double rac_double_cheese_term_d  (double _Complex out[16], ...);   /* returns ||hat_h - h^snp|| */
void   rac_double_cheese_term_arb(arb_t err, arb_t bound, const acb_mat_t h, ...);

/* THE HEADLINE (rac_round.h) — runs STEPS A,B,C,D */
double rac_round_hamiltonian_d (rac_rounded_t *out, const rac_hamiltonian_t *H, double eps);
double rac_round_max_pair_comm_d(const rac_hamiltonian_t *Hhat);
void   rac_round_term_err_arb  (arb_t err, arb_t bound, const rac_rounded_t *out,
                                const rac_hamiltonian_t *H, int idx, double eps, slong prec);
void   rac_round_max_pair_comm_arb(arb_t res, const rac_hamiltonian_t *Hhat, slong prec);

/* applications (rac_aclh.h, rac_npc.h, rac_gibbs.h, rac_comham.h, rac_hamsim.h) */
double rac_aclh_to_clh_d   (const rac_hamiltonian_t *H, double eps, ...);   /* gamma' shift */
int    rac_npc_in_np_d     (rac_npc_t *out, const rac_hamiltonian_t *H, double eps, ...);
int    rac_gibbs_reduction_d(rac_gibbs_t *out, const rac_hamiltonian_t *H, double eps, ...);
double rac_comham_factorize_d(rac_comham_t *out, double _Complex *prod_out, ...);
double rac_hamsim_decompose_d(rac_hamsim_t *out, ...);
```

### Aggregate data types (`rac_round.h`)

```c
typedef struct { int s, r; double _Complex h[16]; } rac_term_t;            /* 2-local term on pair (s,r) */
typedef struct { int n, m; rac_term_t *terms; }      rac_hamiltonian_t;    /* H = sum_{(s,r)} h_{s,r} */
typedef struct {                                                            /* rounded output + Law-3 cert data */
    rac_hamiltonian_t Hhat;   /* rounded terms, same supports */
    double *term_err;         /* realized ||hat_h_I - h_I|| per term */
    double  bound;            /* 216 eps^{1/6} */
    double  max_term_err;     /* <= bound, asserted */
    double  max_pair_comm;    /* ~0, asserted (exact commutation) */
} rac_rounded_t;
```

### Julia `ccall` shim boundary (`julia/RoundingAlmostCommuting.jl`)

Mirrors the sibling `AlmostIdempotentChannels.jl`: `dlopen`/`dlsym` against a
local `librac.so` (Preferences libpath; libgmp preload + `RTLD_DEEPBIND` kept
verbatim — load-bearing for FLINT symbol resolution). The marshaling contract is
the **flat row-major `ComplexF64`** layout above: a Julia `Matrix{ComplexF64}` is
passed as a length-`r*c` flat buffer with no transpose, matching `rac.h`.

**Currently wrapped:** `rac_version()` only (the tracer bullet). **Deferred to a
later wave** (high-level API marshaling): `RoundingAlmostCommuting.round` over a
`Hamiltonian` type that marshals `rac_hamiltonian_t`/`rac_rounded_t`, plus
`pinch`, `snap`, `gapped_pauli_decompose`, and the certified-ball accessors
returning the arb upper balls. The Julia gold-standard cross-check
(`test/runtests.jl`) will assert the headline `216 eps^{1/6}` bound and the
exact-commutation residual end-to-end, matching the C suite.

## Arb-precision-critical modules (where `double` will lie to you)

Most of the paper's bounds are explicit polynomials in `eps`, so the double path
suffices and arb is the certificate. Where precision is load-bearing
(`CLAUDE.md` "Implementation stack"; `paper/FINDINGS.md`):

1. **The gapped/degenerate decision `Delta(R_i) >< eta`** (`rac_gapped_pauli`,
   STEP C of `rac_round`). Right at `Delta ~ eta` a wrong branch flips "gap or
   snap". The arb path returns a **tri-state** decision (`rac_gapped_decision_t`)
   rather than a fragile boolean. The *bound* is robust to the choice (both arms
   are individually bounded), but the *witness* is not.
2. **Pinching near a singular denominator** `||B - P_A(B)|| = ||[B,A]||/Delta(A)`
   when `Delta(A)` approaches the threshold `eta` (`rac_pinch`). The residual
   conditions as `~eps_mach/Delta` through **two channels** (projector/rotation +
   commutator/shift; the O(1) shift is the load-bearing anti-vacuity element —
   `FINDINGS §C7`). Operating envelope `Delta(A) >> sqrt(DBL_EPSILON) ~ 1.5e-8`
   documented in `rac_pinch.h`.
3. **Certifying the exact equalities** of `thm:pinch` and the snapping lemma to
   tight balls (`rac_pinch_arb`, `rac_snap_arb`): the cleanest oracles in the
   paper, asserted as `radius < 1e-10` containment.
4. **`arb_sqrt` on a zero-straddling ball** in the gap chase (`FINDINGS §C8`):
   never `arb_sqrt` a ball that straddles the degenerate point; use `arb_sqrtpos`
   (root-fixed at the Layer-0 source `herm_sr_arb`).
5. **The composed end-to-end `216 m eps^{1/6}`** (`rac_round_arb`, `rac_aclh_arb`,
   `rac_gibbs_arb`): many per-lemma balls compose along the chain; only arb gives
   a trustworthy end-to-end certificate.

## Cross-check strategy

Per-module ladder (`CLAUDE.md` Rule 6 "cross-checks > unit tests"): internal
sanity -> **double vs arb@prec=53** (the primary cross-check) -> exact special
case / closed form -> arb bound certification at the hypothesis boundary, with the
empirical constant asserted to NOT exceed the paper's. Every cross-check is
written *before* the code and mutation-proven non-vacuous (perturb the impl,
confirm the test goes RED, restore — `CLAUDE.md` Rule 7). Plus the global oracles:

- **`eps = 0` oracle (the cleanest ground truth):** already-commuting terms must
  be left essentially unchanged, and the output must commute exactly with zero
  rounding. Every module on the path asserts its error -> 0 as `eps -> 0`.
- **The two worked triangle examples** as end-to-end oracles: the abstract
  triangle (`main.tex:483`) and the concrete triangle (`main.tex:748`, which gives
  explicit `hat_h_{ij}`). The concrete triangle reproduces the published terms
  (`main.tex:905-909`) to ~2e-16 **when the paper's hand-chosen pivots are
  injected**; the mechanical Case-2b argmax picks a different, equally-valid
  gapped pivot (`FINDINGS §A3`), so the full mechanical algorithm is certified
  against the weaker theorem guarantees (exact commutation + `216 eps^{1/6}`).
- **Exact-equality oracles:** `thm:pinch` and the snapping lemma are *equalities*,
  not inequalities (`CLAUDE.md` callout) — the code must agree to a tight ball, or
  the code is wrong.
- **Post-rounding commutation:** `max_{I,J} ||[hat_h_I, hat_h_J]|| ~ 0`
  (`eq:exact-commutation`), asserted by `rac_round_max_pair_comm_{d,arb}` (terms
  sharing one qubit lifted to 8x8, same-pair to 4x4).

Verified green (see `HANDOFF.md`): full C suite, exact-commutation
`max ||[hat_h_I, hat_h_J]|| = 3.66e-16` over 480 random almost-commuting `H`,
per-term ratio `err / (216 eps^{1/6}) = 0.0185`.

## Open / deferred work (carry these; do not paper over)

1. **Julia high-level API marshaling** (deferred wave). Only `rac_version` is
   wrapped; the `round`/`pinch`/`snap`/certified-ball surface and its gold-standard
   `test/runtests.jl` cross-check remain. The flat row-major `ComplexF64`
   marshaling contract is fixed (above); no ABI change needed.
2. **§A3 pivot divergence** (understood, recorded). The mechanical Case-2b pivot
   differs from the paper's hand-chosen "convenient" pivots, giving a different
   but equally-valid rounding. The exact published terms are reproduced only with
   injected paper pivots. Not a bug; a documented degree of freedom.
3. **Optional consumer simplifications** (untracked). The §C8 root fix at
   `herm_sr_arb` makes some downstream §C8 workarounds redundant
   (`rac_transitivity_arb`, `rac_transitivity_almost_arb`,
   `rac_commutator_tri_arb`, `rac_simdiag_arb`); they can be simplified back to the
   root-fixed frontier primitive.
4. **Abstract-triangle second oracle** (optional). Add `main.tex:483` as a second
   end-to-end oracle alongside the concrete triangle.
5. **install/export/pkg-config** (deferred from the build skeleton). Library +
   tests build today; packaging is a later increment.
