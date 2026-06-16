# ALGORITHM.md — canonical math+code narrative

Per CLAUDE.md Rule 11, this is the math+code narrative for each implemented
module: which `paper/src/main.tex` result it realizes, the paper's proof technique
vs the algorithmic realization, the numeric primitive it reduces to, the defensive
checks that guard which degeneracy, the precision argument, and the cross-check
ladder (CLAUDE.md Rule 6). Every formula is cited to a `main.tex` line and, where
load-bearing, the verbatim statement is pasted (Law 1).

The whole edifice rounds a pairwise-`eps`-almost-commuting 2-local qubit
Hamiltonian to a nearby *exactly* commuting one with per-term error
`<= 216 eps^(1/6)` (`thm:transforming-hamiltonian`, `main.tex:1601`). It is built
from elementary 2x2 Hermitian linear algebra organized in five layers
(`paper/DEPENDENCY_GRAPH.md`). Sections below follow that build order, leaves
first: Layer 0 primitives → Layer 1 qubit toolbox → Layer 2 local-to-global →
Layer 3 multi-qubit pinching → Layer 4 the headline → Layer 5 applications.

Conventions used throughout (CLAUDE.md domain callouts):
- **The norm is the OPERATOR norm everywhere** (`main.tex:970,993`), not the
  cb-norm (contrast the sibling `../almost-idempotent-channels`).
- **Two distinct small parameters:** `eps` (commutator budget,
  `||[h_I,h_J]|| <= eps`) and `eta` (gap threshold, `Delta >< eta`). Never
  silently identify them.
- **Storage** (`include/rac/rac.h`): row-major flat `double _Complex`, a 2x2 op is
  `[A00,A01,A10,A11]`; a two-qubit 4x4 `h[16]` is `|i_s i_r>`-ordered with qubit
  `s` the HIGH bit (`row = 2*i_s + i_r`).
- **Two number paths:** double (`_d`, LAPACK / closed-form 2x2, the prec=53
  anchor) and arb (`_arb`, FLINT acb/arb certified balls). The primary cross-check
  is double-vs-arb@prec=53; the arb path is what *certifies* each paper bound.
- **Fail loud** (Rule 4, compiled without `-DNDEBUG`): every routine asserts its
  preconditions (Hermiticity, `||h|| <= 1`, `0 < eps <= 1`, the gap precondition
  for a pinch) and aborts rather than silently returning.

---

# Layer 0 — primitives / leaves

## Module `rac_qubit2x2` — 2x2 Hermitian spectral primitive (FROZEN)

Files: `src/rac_qubit2x2.c` (double), `src/rac_qubit2x2_arb.c` (arb),
`include/rac/rac_qubit2x2.h`. Tests: `tests/test_qubit2x2.c` (45 checks).

Realizes the 2x2 spectral decomposition (`main.tex:980`), the spectral gap
(`main.tex:983-985`), the operator norm (`main.tex:970-973`), and the commutator
(`main.tex:989-991`). This is the single FROZEN substrate every later module reuses
(Law 2): nothing else re-derives a 2x2 eigendecomposition.

### The closed form (the realization)

For `A = [[a,b],[conj(b),d]]` with `a,d` real, set `s = (a+d)/2` and the gap
radicand
```
r = sqrt((a-d)^2 + 4|b|^2)        [derived closed form; equals Delta(A) of main.tex:984]
lambda_min = s - r/2,  lambda_max = s + r/2,  Delta(A) = r.
```
The `lambda_min` eigenprojector (when `r > 0`) is the closed form
```
Pi_min = (A - lambda_max I) / (lambda_min - lambda_max).
```
The pinch proof fixes `Pi` as the `lambda_min` projector (`main.tex:1240-1248`).
Preferred over `zheev` (Law 2): exact up to rounding for the 2x2 case with no
aborting degenerate branch, and validated against `zheev` in the tests. The general
(non-Hermitian) operator norm is the largest singular value,
`||A|| = sqrt(lambda_max(A^dag A))`; the commutator norm routes through it.

### Defensive checks

- Hermiticity asserted on every eig / gap / Hermitian-op-norm call, to a slack
  scaled by the largest entry magnitude.
- `Delta(A) > 0` asserted before forming a projector (`paper/FINDINGS.md §C1`): a
  pinch by a numerically degenerate pivot is a LOUD error, not a
  divide-by-near-zero. `lambda_max` alone (snapping) does NOT require a gap and
  tolerates degeneracy.

### Precision argument (the §C8 root fix)

`herm_sr_arb` uses `arb_sqrtpos` (not `arb_sqrt`) for the gap radicand
`r = sqrt((a-d)^2 + 4|b|^2)` (`paper/FINDINGS.md §C8 ROOT FIX, rac-iu1.13`).
`arb_sqrt` returns `nan +/- inf` on a zero-straddling ball; `arb_sqrtpos` takes the
sqrt of the ball's nonnegative part. This is the single site feeding
`rac_2x2_gap_arb`, `rac_2x2_opnorm_herm_arb`, `rac_2x2_herm_eig_arb`, so the fix
propagates to every arb consumer. It is byte-identical to `arb_sqrt` on any ball
with a nonnegative lower bound, so no non-degenerate output moved.

### Cross-check ladder

1. Closed form vs `zheev`: eigenvalues, gap, projector agree to ~1e-13.
2. Double-vs-arb@53: gap, op-norm, eig agree.
3. Degenerate input `c*I`: gap 0, `lambda_min = lambda_max = c`; the arb path on an
   INEXACT zero-straddling ball (`test_degenerate_arb_finite`) returns a finite
   gap, not `nan` (§C8 regression).
4. `Pi Pi = Pi`, `Pi + (I-Pi) = I` (projector idempotency).

## Module `rac_commutator_tri` — commutator triangle inequality

Files: `src/rac_commutator_tri.c`, `src/rac_commutator_tri_arb.c`. Tests:
`tests/test_commutator_tri.c` (17 checks).

Realizes `lem:transitivity-of-almost-commutatitivty` (`main.tex:999`).

### Verbatim statement (`main.tex:1000-1003`)

> "Let A,B,C in C^{d x d} be arbitrary matrices. Then,
>     `|| [A,C] || <= 2 . ||A-B|| . ||C|| + || [B,C] ||`."

Proof (`main.tex:1006-1019`): `[A,C] = [A-B,C] + [B,C]` by linearity, then the
operator-norm triangle inequality and sub-multiplicativity give
`||[A,C]|| <= ||(A-B)C|| + ||C(A-B)|| + ||[B,C]|| <= 2||A-B|| ||C|| + ||[B,C]||`.

### The realization (the bound is the spec)

`A,B,C` are ARBITRARY (not necessarily Hermitian, `main.tex:1000`), so every norm
is the general singular-value op-norm:
```
bound = 2 * ||A-B|| * ||C|| + ||[B,C]||,
```
with `||.|| = rac_2x2_opnorm_d` and `||[.,.]|| = rac_2x2_commutator_norm_d`. **The
constant 2 is EXACT** (`main.tex:1002`, CLAUDE.md callout): do not loosen it.

### Defensive checks

The lemma holds for arbitrary matrices, so there is NO Hermiticity or gap
precondition; the load-bearing invariant is the inequality `||[A,C]|| <= bound`,
which the test asserts against this realized bound. (The arb path carries the §C8
latent `sqrt`-of-`M^dag M` pattern but it is harmless here — the tri-bound inputs
are non-commuting, hence non-zero norm; `paper/FINDINGS.md §C8`.)

### Cross-check ladder

1. `||[A,C]|| <= bound` on random and adversarial triples.
2. `B = A` → bound collapses to `||[A,C]||` (tightness, exact equality).
3. Double-vs-arb@53.

## Module `rac_pauli` — Pauli basis + local 2-qubit decomposition

Files: `src/rac_pauli.c`, `src/rac_pauli_arb.c`, `include/rac/rac_pauli.h`. Tests:
`tests/test_pauli.c` (25 checks).

Realizes the Pauli matrices (`main.tex:1078-1081`), `fact:pauli-properties`
(`main.tex:1084-1094`), and `algebra-fact-pauli-decomposition`
(`main.tex:1437-1467`).

### THE 1/2 (`paper/FINDINGS.md §B1`, LOAD-BEARING typo)

`Tr[sigma^a sigma^b] = 2 delta_ab`, so the single-qubit Pauli coefficient is
```
c_a = (1/2) Tr[sigma^a A]          (NOT Tr[sigma^a A]).
```
The printed expansion `A = sum_a Tr[sigma^a A] sigma^a` at `main.tex:1092` DROPS
the `1/2` and reconstructs `2A`. Every extraction below multiplies by `1/2`; the
local decomposition inherits it via `A_s^(a) = (1/2) Tr_r[(I (x) sigma^a) h]`
(`main.tex:1457`). Any implementation that omits the `1/2` is wrong.

### The local decomposition (the realization)

A two-qubit `h` (4x4) decomposes about qubit `s` (first slot) as
`h = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)` (`main.tex:1438`) with each
`A_s^(alpha)` a 2x2 obtained by the half partial-trace
`A_s^(alpha) = (1/2) Tr_r[(I (x) sigma^alpha) h]`. This is exact linear algebra (no
spectral branch). The recompose is the inverse sum.

### Defensive checks

`assert 0 <= a <= 3` in the accessor. The decomposition holds for general linear
`h` (`main.tex:1438`), so no Hermiticity precondition; when `h` IS Hermitian each
`A_s^(alpha)` is Hermitian (`main.tex:1442`), a downstream cross-check.

### Cross-check ladder

1. Round-trip: decompose → recompose reproduces `h` (exact up to rounding).
2. Orthogonality `Tr[sigma^a sigma^b] = 2 delta_ab` reproduced.
3. Closed forms: a product term `M (x) sigma^b` decomposes to `A_s^(b) = M`, others
   zero.
4. Double-vs-arb@53 on the four components.

## Module `rac_op_norm_ptrace` — partial-trace op-norm lower bound

Files: `src/rac_op_norm_ptrace.c`, `src/rac_op_norm_ptrace_arb.c`. Tests:
`tests/test_op_norm_ptrace.c` (17 checks).

Realizes `fact:op-norm-ptrace` (`main.tex:1055`), the GENERAL-HERMITIAN/PSD version
(`paper/FINDINGS.md §B2`).

### Statement and the §B2 widening (`main.tex:1056-1059`, with d_2 = 2)

```
||M|| >= (1/d_2) ||Tr_2(M)||.
```
The fact is STATED for density operators `rho in D` (PSD, trace-1) and proved via
`||rho|| = max_{tau in D} Tr(rho tau)`. It is APPLIED at `main.tex:1514` (inside
`lem:opnorm-orthog-components`) to `T^dag T`, which is PSD but NOT trace-1. The
conclusion holds for all Hermitian/PSD `M` by the same homogeneous variational
argument; we implement and test the GENERAL-PSD version, not the density-matrix
version.

### The realization (the inequality is the spec, Law 3)

For a 4x4 Hermitian `M` on qubits `s` (system 1, high bit) and `r` (system 2, low
bit), `Tr_2` traces out `r` by block contraction:
```
Tr_2(M)_{i_s j_s} = sum_{k_r} M[(2 i_s + k_r)*4 + (2 j_s + k_r)]
lhs = ||M||              via rac_op4x4_opnorm_herm_d  (= max_i |lambda_i|)
rhs = (1/d_2)||Tr_2 M||  via rac_2x2_opnorm_herm_d    (= max(|lmin|,|lmax|))
check: assert lhs >= rhs.
```

### Defensive checks

The op-norm primitives assert Hermiticity; the check asserts `lhs >= rhs` to a
scaled tolerance, so a VIOLATED bound aborts loudly (never a silent "ok"). No
spectral precondition (`max|lambda|` is defined on any spectrum).

### Cross-check ladder

1. `||M|| >= (1/2)||Tr_2 M||` on random/adversarial Hermitian `M`.
2. `Tr_2(M)` via block contraction agrees with the independent route
   `Tr_2(M) = 2*A_s^(0)` from `rac_local_pauli_decompose_d`.
3. Tightness probe: `M = rho (x) I/2` style inputs approach equality.
4. Double-vs-arb@53.

## Module `rac_weyl` — `lambda_min` extractor + Weyl corollary

Files: `src/rac_weyl.c`, `src/rac_weyl_arb.c`, plus the n×n op-norm helpers
`src/rac_opnxn.c` / `_arb.c` and `src/rac_op4x4.c` / `_arb.c`. Tests:
`tests/test_weyl.c` (17 checks), `tests/test_opnxn.c` (14), `tests/test_op4x4.c`
(12).

Realizes `fact:weyl-corollary` (`main.tex:1042`) and the `lambda_min` extractor.

### Verbatim statement (`main.tex:1042-1044`)

> "Let A,B in Herm(C^d) and eps >= 0. Then, `||A - B|| <= eps` implies
>  `|lambda_min(A) - lambda_min(B)| <= eps`."

This is a DIRECT consequence of Weyl's inequality (`lem:spectral-stab`,
`main.tex:1033`, **EXTERNAL** — cited, not reproved; `tao2010eigenvalues`):
`|lambda_i(A+B) - lambda_i(A)| <= ||B||`. With perturbation `P = B - A`,
`|lambda_min(A) - lambda_min(B)| <= ||A - B||`. The sharp eps-free RHS `||A-B||` is
the spec the verifier asserts.

### The realization (Law 2 — reuse LAPACK)

`LAPACKE_zheev(LAPACK_ROW_MAJOR, 'N', 'U', n, ...)` returns eigenvalues in
ASCENDING order; `lambda_min = w[0]`. The verifier forms `A-B` and takes `||A-B||`
via the frozen `rac_opnxn_opnorm_herm_d`. The n×n op-norm helper
(`rac_opnxn` / `rac_op4x4`) returns `max_i |lambda_i|` for a Hermitian input; for a
general (anti-Hermitian commutator) input the consumers wrap it as `||i*C||`
(`i*C` Hermitian, `||i*C|| = ||C||`).

### Defensive checks

`assert n >= 1`, Hermiticity. NO spectral precondition — `lambda_min` is defined on
a degenerate spectrum (unlike a pinch). The verifier additionally asserts the paper
inequality holds with a rounding tolerance scaled by `||A-B||` (a strict `<=` would
spuriously fire at the tightness/equality case).

### Cross-check ladder

1. `|lambda_min(A)-lambda_min(B)| <= ||A-B||` on random/adversarial Hermitian
   pairs.
2. `B = A` → both sides 0 (tightness).
3. Closed forms: diagonal `A` → `lambda_min = min(diag)`.
4. Double-vs-arb@53.

---

# Layer 1 — qubit toolbox equalities + decomposition

## Module `rac_pinch` — pinching operator P_A and `thm:pinch` (EXACT equality)

Files: `src/rac_pinch.c`, `src/rac_pinch_arb.c`, `include/rac/rac_pinch.h`. Tests:
`tests/test_pinch.c` (31 checks).

Realizes `def:pinching-operator` (`main.tex:1207-1217`) and the headline
exact-equality oracle `thm:pinch` (`main.tex:1221-1235`).

### Definition + exact equalities (`main.tex:1213-1214, 1229-1234`)

For `A in Herm(C^2)` with `A = lambda_min Pi + lambda_max (I - Pi)` and any
`X in C^{2x2}` (general, not necessarily Hermitian):
```
P_A(X) = Pi X Pi + (I - Pi) X (I - Pi).
```
Equivalently (`main.tex:1276-1283`): in `A`'s eigenbasis this keeps `X`'s diagonal
and drops its off-diagonal block. `thm:pinch` then gives, for any `B`, the two
**EXACT EQUALITIES** (not inequalities; CLAUDE.md callout, `paper/FINDINGS.md §A2`):
```
[P_A(B), A] = 0,        ||B - P_A(B)|| = ||[B,A]|| / Delta(A).
```
These are asserted as VALUES in `tests/test_pinch.c` (the oracle): the residual
`| ||B-P_A(B)|| - ||[B,A]||/Delta(A) |` is the cleanest exact oracle in the paper.

### The numeric primitive

`Pi` is the `lambda_min` projector from the frozen `rac_2x2_herm_eig_d`
(`Pi = (A - lambda_max I)/(lambda_min - lambda_max)`, convention
`main.tex:1240-1248`); `(I - Pi)` is formed entrywise; `P_A(X)` is two
triple-products.

### Defensive checks + the §C7 conditioning trap

`rac_2x2_herm_eig_d` asserts `A` Hermitian and, because the projector is requested,
asserts `Delta(A) > 0` — a pinch by a numerically degenerate pivot is a LOUD error
(`paper/FINDINGS.md §C1`). At small gap the double-path residual grows like
`~DBL_EPSILON/Delta(A)` (NOT `1/Delta^2`) through TWO independent channels
(`paper/FINDINGS.md §C7`): the **LHS rotation channel** (active only when `A` is
off-diagonal) and the **RHS shift channel** (active whenever `A` has an O(1)
diagonal shift `s`, even for diagonal `A` — the commutator `[B,A]` cancels the O(1)
`s`-terms to O(Delta) with O(DBL_EPSILON) error, divided by `Delta`). The
load-bearing anti-vacuity element of the near-threshold test is the O(1) shift, not
the rotation. Operating envelope `Delta(A) >> sqrt(DBL_EPSILON) ~ 1.5e-8`; the
pipeline meets it by construction (pivots `eta`-gapped, `eta_2 = eps^(1/3)`,
`eta_1 <= 5 eps^(1/6)`, all `>> 1.5e-8`). The arb path reports this honestly: its
ball widens `~2^(-prec)/Delta`.

### Cross-check ladder

1. EXACT oracle: `||B-P_A(B)|| == ||[B,A]||/Delta(A)` to ~half machine precision.
2. `[P_A(B),A] == 0` (commutation).
3. `eps=0` reduction: `[B,A]=0` ⇒ `P_A(B) = B` (pinch is identity on commuting B).
4. Near-threshold (`test_near_threshold_{double,arb,mechanism}`): residual scaling
   verified, each §C7 channel isolated.
5. Double-vs-arb@53.

## Module `rac_snap` — snapping operator S and the snapping lemma (EXACT equality)

Files: `src/rac_snap.c` (both number paths fit; the impl is tiny),
`include/rac/rac_snap.h`. Tests: `tests/test_snap.c` (24 checks).

Realizes `def:snapping-operator` (`main.tex:1319-1325`) and the exact-equality
oracle `lemma:snapping-hermitian-qubit-hermitian-operator` (`main.tex:1326-1369`).

### Definition + exact equality (`main.tex:1322, 1333-1334`)

For `B in Herm(C^2)`:
```
S(B) := lambda_max(B) I        (a multiple of identity; commutes with EVERYTHING).
```
The snapping lemma gives the **EXACT EQUALITY**
```
||B - S(B)|| = lambda_max(B) - lambda_min(B) = Delta(B).
```
`B - S(B) = B - lambda_max I` is Hermitian with eigenvalues `(-Delta, 0)`, so this
is the HERMITIAN op-norm (contrast pinch's non-Hermitian `B - P_A(B)`). Asserted as
a VALUE in `tests/test_snap.c`.

### Convention sets the constant (`paper/FINDINGS.md §C2`)

Snap to `lambda_max`, NOT the midpoint. A midpoint snap `((lmax+lmin)/2) I` costs
`Delta/2` and could tighten the headline 216; the paper's choice of `lambda_max` is
a convention and the headline constant is convention-dependent at this primitive.
We MATCH the paper; the test oracle rejects a midpoint snap.

### Defensive checks

`lambda_max` is requested with `Pi_min == NULL`: snapping needs no eigenvector, so
it tolerates a DEGENERATE `B` (`Delta = 0`, a multiple of `I`) where the
eigenprojector path would assert. NO gap precondition (that would wrongly reject the
legitimate degenerate input). Hermiticity is asserted (`S` is defined on
`Herm(C^2)`).

### Cross-check ladder

1. EXACT oracle: `||B-S(B)|| == Delta(B)`.
2. `eps=0`-style degenerate input `c*I` → `S = identity map`, cost 0.
3. Midpoint-snap rejection (convention fidelity, §C2).
4. Double-vs-arb@53.

## Module `rac_simdiag` — simultaneous diagonalization of a commuting pair

Files: `src/rac_simdiag.c`, `src/rac_simdiag_arb.c`, `include/rac/rac_simdiag.h`.
Tests: `tests/test_simdiag.c` (23 checks).

Realizes `fact:sim-diag` (`main.tex:1022-1028`).

### Verbatim statement (`main.tex:1023-1027`)

> "Let A,B in Herm(C^2) be exactly commuting Hermitian matrices. Then A and B can
>  be simultaneously diagonalized: there exist common eigenspace projectors Pi and
>  (I-Pi) such that A = a_1 Pi + a_2 (I-Pi) and B = b_1 Pi + b_2 (I-Pi), where
>  a_1,a_2,b_1,b_2 in R are the eigenvalues of A and B."

### The finite procedure (pivot selection by spectral gap)

0. Fail loud unless `||[A,B]|| <= COMM_TOL` (the hypothesis; a non-commuting pair
   has no common eigenbasis — Rule 4).
1. Pick the LARGER-GAP pivot (unique eigenprojector, §C1):
   `Delta := max(Delta(A), Delta(B))`. The gapped pivot's `lambda_min` projector is
   the COMMON eigenprojector (the other matrix is block-diagonal in that unique
   basis). If both are `propto I`, any basis works (`Pi = diag(1,0)`). **Why the
   larger gap, not the first above threshold:** projector conditioning is
   `~DBL_EPSILON/Delta(pivot)` (§C7), so the better-gapped valid pivot minimizes
   reconstruction error. Both are mathematically valid; the choice is purely
   numerical.
2. Read eigenvalues as Rayleigh quotients against rank-1 `Pi` (`Tr[Pi]=1`):
   `a_1 = Tr[Pi A]`, `a_2 = Tr[(I-Pi) A]`, `b_1 = Tr[Pi B]`, `b_2 = Tr[(I-Pi) B]`.

Reuse (Law 2): `Delta` from `rac_2x2_gap_d`, `Pi` from `rac_2x2_herm_eig_d`,
`||[A,B]||` from `rac_2x2_commutator_norm_d`.

### Cross-check ladder

1. Reconstruction `A = a_1 Pi + a_2 (I-Pi)`, `B = b_1 Pi + b_2 (I-Pi)` exact.
2. `a_i, b_i` are the actual eigenvalues (sorted match).
3. Non-commuting input rejected loudly.
4. Double-vs-arb@53.

## Module `rac_transitivity` — gapped transitivity (EXACT, `lem:transitivity`)

Files: `src/rac_transitivity.c`, `src/rac_transitivity_arb.c`. Tests:
`tests/test_transitivity.c` (30 checks).

Realizes `lem:transitivity` (`main.tex:1373-1396`).

### Verbatim statement (`main.tex:1373-1378`)

> "Let A,B,C in Herm(C^2) and suppose that B has non-zero spectral gap
>  Delta(B) = lambda_max(B) - lambda_min(B) > 0. Then, `[A,B] = 0` and `[B,C] = 0`
>  implies `[A,C] = 0`."

Footnote (`main.tex:1382`): if `B propto I` (`Delta(B) = 0`) the implication FAILS
— any two non-commuting `A,C` are a counterexample. So `Delta(B) > 0` is essential.
**This is the qubit-only miracle** (CLAUDE.md callout; fails for `d >= 3`,
`main.tex:951`): the gapped pivot `B` has a UNIQUE eigenbasis, and `A,C` both being
block-diagonal in it forces `[A,C]=0`.

### The realization (CHECKED residual — implication theorem)

Verify the hypotheses fail-loud, then RETURN the conclusion's residual `||[A,C]||`:
1. Assert `A,B,C` Hermitian.
2. Assert the ESSENTIAL gap precondition `Delta(B) > GAP_TOL` (below it the lemma is
   false, footnote).
3. Assert the commutation hypotheses `||[A,B]||, ||[B,C]|| <= ctol`.
4. Return `||[A,C]||` (operator norm). The lemma guarantees this is 0; the test
   certifies it (~1e-12 for O(1) inputs).

Arb path: the residual `||[A,C]||` of a provably-zero commutator must use the §C8
`arb_sqrtpos` discipline (the root fix in `rac_qubit2x2_arb` provides it); the
faithful certified statement of `[A,C]=0` is a tight UPPER BOUND `<= 1e-12`
(`paper/FINDINGS.md §C8`).

### Cross-check ladder

1. `||[A,C]|| ~ 0` on random commuting `(A,B),(B,C)` with gapped `B`.
2. Degenerate-`B` counterexample is rejected loudly (footnote, §C6 distinction:
   this EXACT lemma feeds `lemma:double-extra-cheese`, not the main theorem).
3. Double-vs-arb@53 (certified upper bound on the residual).

## Module `rac_transitivity_almost` — robust transitivity (`lem:transitivity-almost`)

Files: `src/rac_transitivity_almost.c`, `src/rac_transitivity_almost_arb.c`. Tests:
`tests/test_transitivity_almost.c` (29 checks).

Realizes `lem:transitivity-almost` (`main.tex:1406-1422`).

### Verbatim statement (`main.tex:1407-1411`)

> "Let A,B,C in Herm(C^2) and suppose that B has non-zero spectral gap
>  Delta(B) = lambda_max(B) - lambda_min(B) > xi. Then, `||[A,B]|| <= eps` and
>  `||[B,C]|| <= eps` implies
>  `||[A,C]|| <= (2 eps / xi) ( ||A|| + ||C|| + eps/xi )`."

(`paper/FINDINGS.md §C3`: the `.tex` doubles `Delta(B)=Delta(B)`; read once.)

### The realization (the bound is the spec, Law 3)

Realized as its certified RHS `bound = (2 eps / xi)(||A|| + ||C|| + eps/xi)` with
`||A||,||C||` the Hermitian op-norm. The proof (`main.tex:1414-1422`) pinches `A,C`
by the gapped `B` (`A'=P_B(A)`, `C'=P_B(C)`), uses `thm:pinch`
`||A-A'|| = ||[A,B]||/Delta(B) <= eps/xi`, `lem:transitivity` `[A',C']=0`, and the
commutator triangle twice. The `eps/xi` self-term is the `||A-A'||` building block
(`||A'|| <= ||A|| + eps/xi`, triangle ineq; `paper/FINDINGS.md §C4`: the `.tex`
margin annotation should be `<=`).

### The §C9 non-vacuity subtlety (qubit slack)

The trailing `+eps/xi` is genuine SLACK that no qubit input forces: over 2×10^7
adversarial triples (incl. `||A||,||C|| ~ eps/xi`), `||[A,C]||` never exceeds even
the REDUCED bound `(2eps/xi)(||A||+||C||)` — max ratio 0.895. So the faithful
non-vacuity oracle for the self-term is the EXACT-FORMULA equality
`bound == (2eps/xi)(||A||+||C||+eps/xi)`, NOT a "reduced-bound violation" witness
(which cannot exist for `d=2`). The paper's bound is still a correct upper bound; it
is just not tight at this primitive in the qubit case (`paper/FINDINGS.md §C9`).

### Cross-check ladder

1. `||[A,C]|| <= bound` on adversarial gapped triples; empirical ratio `<= 1`.
2. Self-term non-vacuity: exact-formula equality (§C9), and the dropped-self-term
   mutation goes RED.
3. Pinch witness: `rac_transitivity_almost_pinch_residual_d(X,B) ==
   ||[X,B]||/Delta(B)` (thm:pinch building block).
4. Double-vs-arb@53.

---

# Layer 2 — composite toolbox + local-to-global

## Module `rac_gapped_pauli` — the (s,eta)-gapped / (r,eta)-gapped decision

Files: `src/rac_gapped_pauli.c`, `src/rac_gapped_pauli_arb.c`,
`include/rac/rac_gapped_pauli.h`. Tests: `tests/test_gapped_pauli.c` (31 checks).

Realizes `def:gapped-pauli-decomp` (`main.tex:1470-1477`).

### Definition (`main.tex:1470-1477`)

`h_{s,r} in Herm(H_s (x) H_r)` is `(s, eta)`-gapped iff some local component of
`h = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)` (`main.tex:1473`) is `eta`-gapped,
i.e. there is an `alpha*` with `Delta(A_s^(alpha*)) >= eta` (`main.tex:1475`).
Equivalently `max_{alpha=0..3} Delta(A_s^(alpha)) >= eta`. **This is the
thresholded gapped/degenerate decision `Delta >< eta`** (CLAUDE.md callout): right
at `Delta ≈ eta` it is finite-precision-sensitive, but the bound is robust because
both arms (gap or snap) are individually bounded.

### The realization (Law 2)

The four `A_s^(alpha)` come from `rac_local_pauli_decompose_d`; each
`Delta(A_s^(alpha))` from `rac_2x2_gap_d`; take the max and compare against `eta`.
The `(r, eta)`-gapped property SWAPS the two tensor factors and reuses the SAME
s-decomposition (the swap exchanges the high/low qubit index).

### Defensive checks

`assert h` Hermitian; then `A_s^(alpha)` Hermitian (`main.tex:1442`) and
`rac_2x2_gap_d`'s own Hermiticity assert holds (a cross-check, not a free pass).

### Cross-check ladder

1. Boundary inputs `Delta ≈ eta`: the decision matches the certified arb gap.
2. Product `M (x) sigma^b` with gapped `M` → `(s,eta)`-gapped; `c*I (x) sigma^b` →
   not gapped.
3. `(r,eta)`-gapped via swap agrees with a direct r-decomposition.
4. Double-vs-arb@53.

## Module `rac_opnorm_orthog` — orthogonal-component op-norm lower bound

Files: `src/rac_opnorm_orthog.c`, `src/rac_opnorm_orthog_arb.c`. Tests:
`tests/test_opnorm_orthog.c` (24 checks).

Realizes `lem:opnorm-orthog-components` (`main.tex:1483`).

### Statement + core identity (`main.tex:1493-1497, 1510-1513`, d_2 = 2)

For a 4x4 Hermitian `T` decomposed about `s` into `M_alpha = A_s^(alpha)`
(`T = sum_alpha M_alpha (x) sigma_r^(alpha)`):
```
||T|| >= ||M_alpha||        for every alpha,
Tr_2[T^dag T] = 2 sum_alpha M_alpha^dag M_alpha     (the proof's core identity).
```
The proof applies `fact:op-norm-ptrace` to `T^dag T` (PSD, NOT trace-1 — the §B2 /
§D2 widening; we use the general-PSD form).

### The realization (Law 2 — reuse frozen primitives)

`M_alpha` via `rac_local_pauli_decompose_d`; `||T||` via `rac_op4x4_opnorm_herm_d`;
`||M_alpha||` via `rac_2x2_opnorm_d` (general SVD norm); the core RHS
`2 sum_alpha M_alpha^dag M_alpha`. Check: `||T|| >= ||M_alpha||` for every alpha,
return `slack[alpha] >= 0`.

### Cross-check ladder

1. `||T|| >= ||M_alpha||` every alpha (the spec) on random/adversarial Hermitian
   `T`.
2. Core identity: `2 sum M_alpha^dag M_alpha` vs the LHS `Tr_2[T^dag T]` (via the
   frozen `rac_op_norm_ptrace_tr2_d`).
3. Single-component `T = M (x) sigma^b` → equality `||T|| = ||M||`.
4. Double-vs-arb@53.

## Module `rac_comm_propagates` — commutation propagates down (`thm:comm-propagates-down`)

Files: `src/rac_comm_propagates.c`, `src/rac_comm_propagates_arb.c`,
`include/rac/rac_comm_propagates.h`. Tests: `tests/test_comm_propagates.c` (18
checks).

Realizes `thm:comm-propagates-down` (`main.tex:1534`).

### Statement (`main.tex:1562-1564`)

For two 4x4 Hermitian two-qubit operators `h_{s,r}`, `h_{s,q}` on a shared qubit
`s`:
```
||[A_s^(alpha), B_s^(beta)]|| <= ||[h_{s,r}, h_{s,q}]||       for all alpha,beta.
```
(`paper/FINDINGS.md §D1`: the `.tex` case-slips `H_{s,r}` vs `h_{s,r}`; same
objects.)

### The realization — the 3-qubit lift (load-bearing tensor ordering)

Lift to 3 qubits `|i_s i_r i_q>` (`s` high bit):
```
h_{s,r}_up = h_{s,r} (x) I_q
h_{s,q}_up = sum_beta B_s^(beta) (x) I_r (x) sigma_q^(beta)
C = [h_{s,r}_up, h_{s,q}_up]              (main.tex:1556-1560).
```
`||C||` is computed as `max|lambda(i*C)|` via the n=8 Hermitian op-norm
(`rac_opnxn_opnorm_herm_d`). **Why `i*C`:** `[Herm,Herm]` is anti-Hermitian
(`C^dag = -C`), eigenvalues imaginary; `i*C` IS Hermitian with `||i*C|| = ||C||`.
This is the standard trick used throughout; never the `M^dag M` closed form (§C8
zero-straddling sqrt). Then assert `||[A^al,B^be]|| <= ||C||` for every
`(alpha,beta)`.

### Cross-check ladder

1. `||[A^al,B^be]|| <= ||C||` every `(alpha,beta)` on random/adversarial pairs.
2. Exactly-commuting `h_{s,r}, h_{s,q}` → all component commutators ~0.
3. Lift identity cross-checked (the proof's decomposition).
4. Double-vs-arb@53.

## Module `rac_snap_2local` — snap a 2-local term to 1-local (`thm:snapping-2-local-...`)

Files: `src/rac_snap_2local.c`, `src/rac_snap_2local_arb.c`,
`include/rac/rac_snap_2local.h`. Tests: `tests/test_snap_2local.c` (23 checks).

Realizes `thm:snapping-2-local-hamiltonian-term` (`main.tex:1570-1577`).

### Construction (`main.tex:1584-1594`)

Decompose `h = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)`
(`algebra-fact-pauli-decomposition`). The NOT-`(s,eta)`-gapped hypothesis gives
`Delta(A_s^(alpha)) < eta` for all alpha (`main.tex:1584`); snap each to
`S(A_s^(alpha)) = lambda_max(A_s^(alpha)) I` and recompose
```
hat{h}_r = sum_alpha lambda_max(A_s^(alpha)) sigma_r^(alpha)      (main.tex:1587),
```
a 1-local term on `r`. The returned `cost = sum_alpha Delta(A_s^(alpha))` is the
proof's controlling quantity (`main.tex:1594`): each summand is the EXACT
per-component snapping error `||A_s^(alpha) - S(A_s^(alpha))||` (snapping lemma,
`main.tex:1333`), so `cost` upper-bounds `||h - hat{h}_r||` and is `<= 4 eta`.

### The load-bearing bound form (`paper/FINDINGS.md §D3`)

The theorem gives `<= 4 eta` as a sum of four strict `< eta` gaps, so it is
actually strict and loose. Certification asserts the load-bearing `<= 4 eta` (the
form the main theorem propagates), not the tighter `sum_a Delta`.

### Defensive checks

`assert h` is NOT `(s,eta)`-gapped before snapping (via `rac_2x2_s_gapped_d`). The
theorem holds ONLY under that hypothesis; a `(s,eta)`-gapped `h` is a LOUD error
(some component gap `>= eta` would make its snapping cost `>= eta`, breaking the
`4 eta` accounting). Hermiticity is asserted transitively.

### Cross-check ladder

1. `||h - hat{h}_r|| <= cost <= 4 eta` on not-gapped random/adversarial `h`.
2. `hat{h}_r` is genuinely 1-local on `r` (s-factor is `I`).
3. `(s,eta)`-gapped input rejected loudly.
4. Double-vs-arb@53.

---

# Layer 3 — main-theorem helper

## Module `rac_double_cheese` — multi-qubit pinching (`lemma:double-extra-cheese`)

Files: `src/rac_double_cheese.c`, `src/rac_double_cheese_arb.c`,
`include/rac/rac_double_cheese.h`. Tests: `tests/test_double_cheese.c` (18 checks).

Realizes `lemma:double-extra-cheese` (`main.tex:1803-1875`), THE multi-qubit
pinching lemma. "Extra cheese" is whimsy, no math content (`paper/FINDINGS.md §E6`):
pinching each qubit by its gapped pivot makes all terms commute via `thm:pinch` +
the EXACT `lem:transitivity` through the shared pivot.

### The two properties (`main.tex:1813, 1815`)

```
Property 1 (commutativity): after the global pinch all terms commute exactly.
Property 2 (rounding error): ||hat_h - h^snp|| <= 4(kappa_i/eta_i + kappa_j/eta_j).
```
Its parameter `eta_i` is bound to the main theorem's `zeta_i` at the call site
(`main.tex:1776-1777`; symbol rebinding, §E6). The external Watrous Thm 6.12
(`main.tex:1867`) — pinching is operator-norm contractive,
`||P_i(sigma)|| <= ||sigma|| = 1` — is RELIED ON, not reproved.

### The realization (Law 2 — reuse rac_pinch + rac_pauli)

`(P_R (x) id)(h)` pinches the FIRST factor: decompose putting `A^a` on the first
factor (`sigma^a` on the second), pinch each `A^a` by `R` (`rac_2x2_pinch_d`),
recompose. `(id (x) P_R)(h)` swaps factors, pinch_first, swaps back.
`(P_i (x) P_j)(h) = pinch_second(pinch_first(h, R_i), R_j)`; NULL pivot = identity
superoperator. `kappa = ||[R(x)I, h]||` via `max|lambda(i*[.,.])|` (n=4 Hermitian
op-norm; never the `M^dag M` form, §C8). Property-1 residual lifts to 3 qubits
(`|i_i i_j i_k>`, matching `rac_comm_propagates.h`) and takes
`max|lambda(i*[.,.])|` at n=8.

### Defensive checks

`rac_2x2_pinch_d` asserts each pivot Hermitian + `Delta(R) > 0`; the term certifier
asserts property 2 to a scaled tolerance; the op-norms assert their input
Hermitian.

### Cross-check ladder

1. Property 2: `||hat_h - h^snp|| <= 4(kappa_i/eta_i + kappa_j/eta_j)` on
   random/adversarial gapped pivots.
2. Property 1: pinched terms commute ~0.
3. NULL pivot = identity superoperator (no-op check).
4. Double-vs-arb@53.

---

# Layer 4 — THE HEADLINE

## Module `rac_round` — `thm:transforming-hamiltonian` (the main rounding theorem)

Files: `src/rac_round.c` (orchestrator), `src/rac_round_snap.c` (STEPS A,B),
`src/rac_round_pivot.c` (STEP C), `src/rac_round_verify.c` (exact-commutation
check), `src/rac_round_arb.c` (arb certifiers), `src/rac_round_internal.h`,
`include/rac/rac_round.h`. Tests: `tests/test_round.c` (24 checks).

Realizes `thm:transforming-hamiltonian` (`main.tex:1601-1800`), THE HEADLINE: a
deterministic O(m)-time classical algorithm that rounds a pairwise-`eps`-almost-
commuting 2-local qubit Hamiltonian `H = sum_I h_I` to a nearby EXACTLY commuting
2-local qubit Hamiltonian `Hhat = sum_I hat_h_I` with
```
||hat_h_I - h_I|| <= 216 eps^(1/6)    (per term, eq:overall-rounding-term-error),
||Hhat - H||      <= 216 m eps^(1/6)  (total).
```
**The constant is 216 and the exponent is 1/6** (CLAUDE.md callout; do NOT quote
the technical-overview's simplified `eps^(1/3)`, which assumes a single snapping
round, `paper/FINDINGS.md §A1`).

### The verbatim 4-stage pipeline (`main.tex:1638-1797`)

Transcribed from `rac_round.c` / `rac_round_snap.c` / `rac_round_pivot.c`:

**STEP A — first snapping round (`main.tex:1638-1645`).** `eta_2 = eps^(1/3)`. For
each term `h_{s,r}`: if `(s,eta_2)`-gapped AND `(r,eta_2)`-gapped, keep it (level 2,
`H^snp_2`, unchanged). Else snap the NOT-gapped factor away
(`rac_snap_2local`) → a 1-local term `g_i (x) I_j`, error `||h' - h|| <= 4 eta_2`.

**STEP B — second snapping round (`main.tex:1646-1653`).** `eta_1 = sqrt(eps + 16
eta_2)`. For a 1-local term `g_i`: if `(i,eta_1)`-gapped, keep it (level 1,
`H^snp_1`). Else snap `g_i` to `c I` (`rac_2x2_snap`), cost `Delta(g_i) <= 4 eta_1`
→ level 0 (`H^snp_0`, `~c I_4`). (`paper/FINDINGS.md §E5`: the `.tex` writes bare
`H_1` for `H^snp_1` at `main.tex:1690-1691` — cosmetic.)

**STEP C — per-qubit pivot selection (`main.tex:1701-1773`).** For each qubit `i`
assign `(R_i, kappa_i, zeta_i)` (`rac_round_pivot.c`), where `deg_i` = number of
`H^snp` terms acting non-identity on `i` (`paper/FINDINGS.md §B3`: a level-0 term
`~c I_4` counts on NEITHER qubit; a level-1 term counts only on its `loc` qubit):
- **Case 1** (`deg_i <= 1`): `R_i = I`, `kappa_i = 0`, `zeta_i = 1`.
- **Case 2a** (some level-1 term on `i`): `R_i = g_i`, `kappa_i = eps_1`,
  `zeta_i = eta_1`.
- **Case 2b** (all level-2 on `i`): `R_i =` a gapped Pauli component `A_i^alpha`
  with `Delta >= eta_2`, `kappa_i = 24 eps_2/eta_2`, `zeta_i = eta_2`.

The three properties the pivots satisfy (`main.tex:1714-1719`, VERBATIM):
> "1. For any term h^snp_{i,j}, `||[h^snp_{i,j}, R_i (x) I_j]|| <= kappa_i` ...
>  2. For each i, either R_i is identity or the spectral gap of R_i `>= zeta_i`.
>  3. For each i, `kappa_i/zeta_i <= max{eps_1/eta_1, 24 eps_2/eta_2^2}`."

`kappa` vs ratio (`paper/FINDINGS.md §E2`): Case 2b sets `kappa_i = 24 eps_2/eta_2`
(ONE `eta_2`), but with `zeta_i = eta_2` the RATIO `kappa_i/zeta_i = 24
eps_2/eta_2^2`. Do not hard-code the ratio as `kappa`.

**STEP D — global pinch (`main.tex:1774-1777`).** `Hhat = P(H^snp)`, the global
pinch by all `R_i` (`lemma:double-extra-cheese` /
`rac_double_cheese_term_d`, passing `eta_i := zeta_i`). Property 2 gives
```
||hat_h - h^snp|| <= 4(kappa_s/zeta_s + kappa_r/zeta_r) <= 192 eps^(1/6).
```

**FINAL accounting (`main.tex:1788-1797`).**
```
||hat_h - h|| <= 192 eps^(1/6) + 4 eta_2 + 4 eta_1 <= 216 eps^(1/6),
||Hhat - H|| <= 216 m eps^(1/6).
```

### The constant chase (`paper/FINDINGS.md §E1`, VERIFIED — re-derive, do not trust)

Two distinct commutator budgets are tracked, `eps_2 = eps` and
`eps_1 = eps + 16 eta_2` (`main.tex:1779`):
- 2-local arm: `24 eps_2/eta_2^2 = 24 eps^(1/3) <= 24 eps^(1/6)` (since `eps <= 1`);
  after the `*8` factor → `192 eps^(1/3)`, tight at `eps=1`.
- 1-local arm: `eps_1 = eps + 16 eps^(1/3)`, `eta_1 = sqrt(eps_1) <= 5 eps^(1/6)`,
  so `eps_1/eta_1 = eta_1 <= 5 eps^(1/6)`; the `8 eta_1 <= 40 eps^(1/6)` arm.
- Pinch error `8 max{...} <= 192 eps^(1/6)` (`main.tex:1777`).
- Term error `192 eps^(1/6) + 4 eta_2 + 4 eta_1 <= 192 + 4 + 20 = 216 eps^(1/6)`
  (`main.tex:1794`); max total ratio 0.984 at `eps=1`.

Side conditions, both met for `eps <= 1` (`paper/FINDINGS.md §E3`): `eta_2 <= 6`
(`main.tex:1755`) and `eps_2 <= eta_2` (`main.tex:1772`). The exact-commutation
verification (`rac_round_verify.c`) computes `max_{I,J} ||[hat_h_I, hat_h_J]||`
over the union of supports (disjoint → 0; share one qubit → lift to 8x8; same pair
→ 4x4 directly), via `max|lambda(i*[.,.])|`; the headline guarantees EXACTLY 0, the
test certifies `<= ~1e-10`.

### Defensive checks

`rac_round_hamiltonian_d` asserts `0 < eps <= 1` (the §E3 schedule needs
`eta_2 = eps^(1/3) > 0`), each input term Hermitian, `||h|| <= 1`, and
`0 <= s < r < n`. It does NOT verify the input pairwise-`eps` hypothesis (the
caller's contract; tests build instances that provably satisfy it). It ASSERTS each
paper inequality at each stage AND the final per-term error `<= 216 eps^(1/6)` AND
exact commutation `~0`. STEP C asserts that a Case-2b gapped component EXISTS (it
must, having survived STEP A in `H^snp_2`; Rule 4).

### The two triangle oracles (Rule 6, the end-to-end ground truth)

- **Abstract triangle** (`main.tex:483-495`, unlabeled roadmap example): fixes the
  3-term setup `H = hat_h_{1,2} + hat_h_{1,3} + hat_h_{2,3}` (`paper/FINDINGS.md
  §A4`: the `.tex` at `main.tex:491` repeats `hat h_{1,3}`; the last term should be
  `hat h_{2,3}`).
- **Concrete 3-qubit triangle** (`main.tex:748-910`, unlabeled worked example):
  the DEFINITIVE numerical oracle. Inputs (`main.tex:826-830`):
  ```
  h_{1,2} = X (x) |0><0| (x) I  + (1/100) Z (x) |1><1| (x) I,
  h_{2,3} = I (x) |0><0| (x) X  + (1/100) I (x) |1><1| (x) Z,
  h_{1,3} = X (x) I (x) X.
  ```
  Pivots `A_1 = X_1` (`main.tex:879`), `A_2 = (|0><0|)_2` (`main.tex:861`),
  `A_3 = X_3` (`main.tex:894`). The explicit rounded terms (`main.tex:905-909`):
  ```
  hat_h_{1,2} = X_1 (x) |0><0|_2,
  hat_h_{1,3} = X_1 (x) X_3,
  hat_h_{2,3} = |0><0|_2 (x) X_3,
  ```
  which commute EXACTLY (`main.tex:910`). Using `|0><0| = (I+Z)/2`,
  `|1><1| = (I-Z)/2` the qubit-1/qubit-3 components are `(1/2)(X ± (1/100)Z)`
  (`main.tex:869-871, 885-888`); pinching in the `X` basis drops the `(1/100)Z`
  pieces (`paper/FINDINGS.md §A3`). This example rules out a naive sequential
  rounding (`main.tex:760`+).

### Precision argument

The schedule parameters `eta_2 = eps^(1/3)`, `eta_1 = sqrt(eps+16 eta_2) <= 5
eps^(1/6)` are all `>> sqrt(DBL_EPSILON) ~ 1.5e-8`, so every gapped pivot is well
inside the §C7 pinch operating envelope: the double path resolves the per-term error
and the exact-commutation residual to ~1e-10. The arb path
(`rac_round_term_err_arb`, `rac_round_max_pair_comm_arb`) returns CERTIFIED balls
and asserts `err <= bound = 216 eps^(1/6)` rigorously.

### Cross-check ladder

1. Concrete triangle (`main.tex:826`): rounded terms match the paper's explicit
   `hat_h_{1,2}, hat_h_{1,3}, hat_h_{2,3}` and commute exactly.
2. `eps=0` oracle: already-commuting input is left exactly commuting, rounding error
   0 (serviced upstream — `rac_round` itself asserts `eps > 0`).
3. Bound certification: random/adversarial almost-commuting inputs at the hypothesis
   boundary satisfy `max_term_err <= 216 eps^(1/6)` and the empirical constant does
   NOT exceed 216.
4. Post-rounding `max_pair_comm ~ 0` (exact commutation).
5. Double-vs-arb@53 (certified per-term error and pair-commutator).

---

# Layer 5 — applications (fan-out, mutually independent)

These compose THE HEADLINE with frozen primitives; none introduces new linear
algebra or a new bound (beyond the one EXTERNAL inequality each verifies). The
external results are RELIED ON, not reproved (`paper/FINDINGS.md §F1`).

## Module `rac_aclh` — ACLH → CLH reduction (`thm:aclh-to-clh-reduction`)

Files: `src/rac_aclh.c`, `src/rac_aclh_arb.c`, `include/rac/rac_aclh.h`. Tests:
`tests/test_aclh.c` (34 checks).

Realizes `thm:aclh-to-clh-reduction` (`main.tex:1881`): the
`(gamma,eps)`-2-ACLH → `(gamma')`-2-CLH reduction.

### Verbatim core (`main.tex:1885-1892`)

> "let `a' = a + 216 m eps^(1/6)` and `b' = b - 216 m eps^(1/6)`. From the operator
>  norm bound in the theorem, together with [fact:weyl-corollary],
>      `|lambda_min(H') - lambda_min(H)| <= 216 m eps^(1/6)`.
>  ... `gamma' = gamma - 432 eps^(1/6)`."

### The realization + the 432 doubling (`paper/FINDINGS.md §A6`)

1. `Hp <- rac_round_hamiltonian_d(H, eps)` (THE HEADLINE; exact commutation).
2. `M := 216 * m * eps^(1/6)` (the rounding op-norm bound).
3. `*ap = a + M`, `*bp = b - M`, `*gammap = (b-a)/m - 432 eps^(1/6)`. **432 = 2*216:
   BOTH `a` and `b` move inward by `M`, so the ABSOLUTE gap `b-a` shrinks by `2M`
   and the RELATIVE gap `gamma = (b-a)/m` shrinks by `2M/m = 432 eps^(1/6)`.** Using
   216 here is the slip this file refuses.
4. Assemble the full `2^n` Hermitians, extract `lambda_min` via
   `rac_lambda_min_herm_d`, and CERTIFY (Law 3)
   `|lambda_min(Hp_full) - lambda_min(H_full)| <= 216 m eps^(1/6)`. The `2^n`
   diagonalization (`n <= RAC_ACLH_MAX_QUBITS = 4`) is the certification engine, not
   the asymptotically-linear reduction (step 1 emits `H'`).

### The eps=0 boundary (`paper/FINDINGS.md §F2`)

`thm:aclh-to-clh-reduction` states `0 <= eps <= 1` but the headline requires
`0 < eps <= 1`. At `eps=0` the inputs already commute (`H` is itself a CLH instance)
and the map is the identity: `M = 0`, `H' = H`, `gamma' = gamma`. `rac_aclh_to_clh_d`
SPECIAL-CASES `eps == 0.0` so the full stated range is honored rather than crashing
inside `rac_round`.

### Cross-check ladder

1. `|lambda_min(Hp)-lambda_min(H)| <= 216 m eps^(1/6)` on random/adversarial ACLH.
2. `gamma' = gamma - 432 eps^(1/6)` (the §A6 doubling, mutation-guarded vs 216).
3. `eps=0`: identity reduction, `gamma'=gamma`.
4. Double-vs-arb@53.

## Module `rac_npc` — NP containment (`corollary:NP-Containment`)

Files: `src/rac_npc.c`, `include/rac/rac_npc.h`. Tests: `tests/test_npc.c` (27
checks). DEPTH: LIGHT — a complexity-threshold composition, no new linear algebra,
no arb path (the certified work lives upstream in `rac_aclh_arb` / `rac_round_arb`).

Realizes `corollary:NP-Containment` (`main.tex:1896`).

### Verbatim statement (`main.tex:1896-1902`)

> "The `(gamma, eps)`-2-ACLH promise problem is in NP when
>  `gamma - 432 eps^(1/6) >= 1/poly(n)`."
> "This is a direct consequence of [thm:aclh-to-clh-reduction] and
>  [thm:clh-in-np]."

### The realization

1. `Hp, gammap <- rac_aclh_to_clh_d(...)` (the reduction; emits the exactly
   commuting `Hp` and `gammap = (b-a)/m - 432 eps^(1/6)`).
2. CERTIFY the reduced instance is a bona fide CLH instance (the Bravyi-Vyalyi
   precondition): re-assemble `Hp`'s pairwise commutators
   (`rac_round_max_pair_comm_d`) and ASSERT `~0` — the NP-witness existence
   certificate (a common eigenbasis exists, so a Bravyi-Vyalyi witness exists).
3. DECIDE `gammap >= thr`: TRUE ⇒ `gammap` admissible (footnote `main.tex:1188`:
   `gamma`-2-CLH requires `gamma >= 1/poly(n)`), so by the EXTERNAL `thm:clh-in-np`
   the reduced instance is in NP, hence the ACLH instance is in NP via a linear-time
   many-one reduction.

### External boundary

`thm:clh-in-np` (Bravyi-Vyalyi, `main.tex:1186`) is EXTERNAL: relied on, NOT
reproved (no CLH NP-verifier is implemented). We certify only what we can — the
reduced instance is a valid CLH instance (admissible gap + exact commutation), the
precondition their theorem consumes. KKR (`main.tex:1180`) is a CONTRAST baseline,
not a dependency.

### Cross-check ladder

1. Verdict pinned: `gammap >= thr` decision on admissible / inadmissible inputs.
2. The reduced instance commutes exactly (the Bravyi-Vyalyi precondition).
3. `eps=0` boundary inherited from `rac_aclh`.

## Module `rac_gibbs` — Gibbs reduction (`thm:gibbs-reduction`) + `prop:continuity`

Files: `src/rac_gibbs.c`, `src/rac_gibbs_arb.c`, `include/rac/rac_gibbs.h`. Tests:
`tests/test_gibbs.c` (27 checks).

Realizes `thm:gibbs-reduction` (`main.tex:1935`, UNLABELED) + a numeric
sanity-check of `prop:continuity` (`main.tex:1925`, Capel, EXTERNAL).

### Verbatim core (`main.tex:1909-1949`)

```
rho_beta(H) = e^{-beta H}/Tr[e^{-beta H}]                       (eq:Gibbs-state @1909);
prop:continuity: ||rho_beta(H) - rho_beta(Hhat)||_1 <= e^{2 beta ||H-Hhat||} - 1;
thm:gibbs-reduction: 216 m eps^(1/6) <= ln(1+delta/2)/2beta
                     => (H,beta,delta) reduces to (Hhat,beta,delta/2),
                     error delta/2 + delta/2 = delta.
```
Budget split (`paper/FINDINGS.md §F4`): instantiate `prop:continuity` with
`delta/2`; the condition is `216 m eps^(1/6) <= ln(1+delta/2)/2beta`
(`main.tex:1938`); the split `delta/2 + delta/2 = delta` is tight. Track the three
`delta`'s (outer, inner `delta/2`, log argument) distinctly.

### The realization (Law 2 — LAPACK, never a hand-rolled expm)

`rac_gibbs_state_d`: `H = U diag(lambda) U^dag` (`zheev('V')`) ⇒
`e^{-beta H} = U diag(e^{-beta lambda}) U^dag`, normalized by `Z`; shift by
`lambda_min` before exp to avoid overflow at large `beta*||H||`.
`rac_gibbs_trace_norm_d`: `||A||_1 = sum_k |mu_k|` (`zheev('N')`).
`rac_gibbs_continuity_check_d`: build both Gibbs states, ASSERT
`dist <= e^{2 beta ||H-Hhat||} - 1` (Capel, VERIFIED on the witness).
`rac_gibbs_reduction_d`: round `H -> Hhat` (THE HEADLINE), measure, ASSERT (when
`param_ok`) `capel_rhs <= delta/2` and `total_err <= delta`.

### External boundary + mutation guards

`prop:continuity` is Capel 2025 [Prop 15] (`paper/FINDINGS.md §F1`): cited, NOT
reproved. We numerically VERIFY the inequality on concrete witnesses (a witness
cannot prove an operator inequality) and certify the scalar budget it feeds. The
Gibbs SAMPLER for `Hhat` is a black box. Mutation guards (Rule 7): `MUTANT_NO_FACTOR2`
(`e^{beta||.||}-1` instead of `e^{2 beta||.||}-1` → RHS too small → `dist <= rhs`
fails) and `MUTANT_FROB_NORM` (Frobenius instead of trace norm → margin mismatch).
`eps=0` boundary: `Hhat = H`, all errors 0, `param_ok` for all `beta,delta`.

### Cross-check ladder

1. Capel inequality verified on random/adversarial witnesses.
2. Budget accounting `total_err <= delta` when `param_ok`.
3. Mutation guards go RED then restore.
4. `eps=0` identity reduction.
5. Double-vs-arb@53 (the scalar budget certificate).

## Module `rac_comham` — fast commuting-Hamiltonian simulation (`lem:com-ham-fast`)

Files: `src/rac_comham.c`, `src/rac_comham_arb.c`, `include/rac/rac_comham.h`.
Tests: `tests/test_comham.c` (31 checks).

Realizes `lem:com-ham-fast` (`main.tex:1959`, folklore): the time-evolution of an
O(1)-local COMMUTING Hamiltonian factors into a product of term exponentials.

### Verbatim core (`main.tex:1968`)

For COMMUTING `H = sum_i h_i`:
```
e^{iHt} = e^{i sum_i h_i t} = prod_i e^{i h_i t}.
```
EXACT because `[h_i,h_j]=0` (`e^{A+B}=e^A e^B` iff `[A,B]=0`). The gate count
`O(m poly(log(m/delta), log t))` is EXTERNAL (Solovay-Kitaev,
`dawson2006solovay`).

### The realization (Law 2 — LAPACK, never a hand-rolled expm/Pade)

`rac_comham_unitary_d`: `M = U diag(lambda) U^dag` (`zheev('V')`) ⇒
`e^{i M t} = U diag(e^{i lambda t}) U^dag`, ASSERT `U U^dag = I`.
`rac_comham_term_product_d`: lift each term to `2^n`, exponentiate, multiply in
stored order, ASSERT unitary. `rac_comham_factorize_d`: residual
`= ||e^{iHt} - prod e^{ih_i t}||`; `max_pair_comm = rac_round_max_pair_comm_d(H)`;
when `require_commuting` ASSERT input commutes AND residual `~0` (the exact oracle).

### External boundary + mutation guards

Solovay-Kitaev / Dawson-Nielsen synthesis cited, NOT reproved
(`paper/FINDINGS.md §F1`). Each `e^{i h_i t}` is computed to machine precision; the
finite-gate realization and gate count are the external piece, returned as a
documented estimate (`rac_comham_sk_gate_count`). Mutation guards (Rule 7):
`MUTANT_DROP_FACTOR` (only the first term's exponential → residual `>> 0` on
commuting `H` → RED) and `MUTANT_NO_I` (`e^{Mt}`, non-unitary → the `U U^dag = I`
assert fires).

### Cross-check ladder

1. EXACT factorization oracle: residual `~0` on commuting `H`.
2. Non-commuting `H` → residual `>> 0` (non-vacuity probe).
3. Mutation guards go RED then restore.
4. Double-vs-arb@53 (certified factorization residual).

## Module `rac_hamsim` — faster Hamiltonian simulation (Ham-sim sketch, `main.tex:1975`)

Files: `src/rac_hamsim.c`, `include/rac/rac_hamsim.h`. Tests: `tests/test_hamsim.c`
(25 checks). DEPTH: SKETCH / LIGHT — the simulation circuit (Low-Wiebe) is EXTERNAL;
this file realizes the CERTIFIABLE decomposition `H = Hhat + Delta` and its two
op-norm bounds.

Realizes the Hamiltonian-simulation sketch (`main.tex:1975`; unlabeled in the paper,
"sketch:ham-sim" is this project's shorthand).

### Verbatim core (`main.tex:1977-1989`)

> "`H = H' + Delta`, where H' is a commuting Hamiltonian with `||H'|| := alpha_A
>  <= m`, and Delta is a local Hamiltonian with `||Delta|| := alpha_B <=
>  216 m eps^(1/6)` ... gate complexity `~O(m(T_block + m) eps^(1/6) t)` ... scales
>  in the norm of Delta and the commutator error, rather than in the total norm of
>  the Hamiltonian."

### The realization + the §F5 alpha_A correction

1. `Hhat <- rac_round_hamiltonian_d(H, eps)` (THE HEADLINE; exact commutation).
2. `Delta_I := h_I - hat_h_I` per term (EXACT subtraction).
3. `alpha_A = ||Hhat_full||`, `alpha_B = ||Delta_full||` via the frozen op-norm on
   the assembled `2^n` Hermitians; `decomp_resid = ||H_full - (Hhat + Delta)_full||`.
4. ASSERT (Law 3): `alpha_B <= 216 m eps^(1/6)` (eq:rounding-error),
   `alpha_A <= m(1 + 216 eps^(1/6))` (`paper/FINDINGS.md §F5`: the paper's
   `alpha_A <= m` is asserted without derivation; the rigorous triangle-inequality
   bound is `m(1 + 216 eps^(1/6))`), and `decomp_resid ~ 0`.

### External boundary

Low-Wiebe interaction-picture simulation [`low2018hamiltonian`, Thm 7] and the
block encoding of `Delta/alpha_B` (cost `T_block`) are EXTERNAL — cited, NOT
reproved (`paper/FINDINGS.md §F1, §F5`). The gate-complexity routine is a documented
estimate whose SHAPE the test pins, not a certification. The oracle-vs-explicit
input-model mismatch is acknowledged at `main.tex:1975`.

### Cross-check ladder

1. `alpha_B <= 216 m eps^(1/6)` and `alpha_A <= m(1+216 eps^(1/6))` on
   random/adversarial inputs.
2. `decomp_resid ~ 0` (`H = Hhat + Delta` exact).
3. Gate-count estimate shape pinned (external, documented).

---

## External dependencies (relied on, NOT proved here)

Per `paper/DEPENDENCY_GRAPH.md` and `paper/FINDINGS.md §F1`. Each bounds what is in
scope.

| external result | cite | gates |
|---|---|---|
| Weyl's inequality | `tao2010eigenvalues` (`lem:spectral-stab`, `main.tex:1033`) | `fact:weyl-corollary` → `rac_aclh` (the eigenvalue-shift step) |
| Bravyi-Vyalyi CLH in NP | `thm:clh-in-np` (`main.tex:1186`) | `rac_npc` (the NP endpoint after rounding) |
| KKR QMA-completeness | KKR theorem (cite `kkr`, `main.tex:1180`; unlabeled in the paper) | CONTRAST baseline only — NOT a build dependency |
| Capel Gibbs continuity | `prop:continuity` (Capel 2025 Prop 15, `main.tex:1925`) | `rac_gibbs` (trace-norm continuity under the perturbation) |
| Solovay-Kitaev / Dawson-Nielsen | `dawson2006solovay` (`main.tex:1969`) | `rac_comham` (gate synthesis of each commuting exponential) |
| Low-Wiebe interaction-picture sim | `low2018hamiltonian` Thm 7 (`main.tex:1975`) | `rac_hamsim` (interaction-picture composition) |
| Watrous contractivity of positive unital maps | `Watrous_2018` Thm 6.12 (`main.tex:1867`) | `rac_double_cheese` (pinch op-norm contractive, `||P_i(sigma)|| <= 1`) |
