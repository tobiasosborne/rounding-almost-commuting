# Shard C — Commutativity in the World of Qubit Operators (L1195-L1422)

## Scope
This shard covers Section 3 of the paper, the single-qubit algebraic toolbox on
which the whole rounding algorithm rests. It contains four labelled results plus
two definitions, in three subsections:
(i) **Pinching** — `def:pinching-operator` (L1207) and the keystone equality
`thm:pinch` (L1221), which projects a matrix into a pivot's eigenbasis and
controls the cost by `||[B,A]|| / Delta(A)` *exactly*;
(ii) **Snapping** — `def:snapping-operator` (L1319) and the exact-equality
`lemma:snapping-hermitian-qubit-hermitian-operator` (L1326), which replaces a
near-degenerate 2x2 Hermitian by `lambda_max * I` at cost exactly `Delta(B)`;
(iii) **Transitivity** — `lem:transitivity` (L1373), the qubit-only miracle that
commutation is transitive through a *gapped* pivot, and its robust form
`lem:transitivity-almost` (L1406).
All proofs are inline in this region. Two prior facts are pulled in from §2
(Preliminaries): `lem:transitivity-of-almost-commutatitivty` @999 (the leading
commutator triangle bound) and `fact:sim-diag` @1022. The four results here are
consumed throughout §4 (local-to-global) and §5 (the main theorem and
`lemma:double-extra-cheese`); see Dependencies OUT.

The two equalities (`thm:pinch`, snapping lemma) are the cleanest test oracles
in the paper: a correct implementation must reproduce them to machine precision,
not merely satisfy an inequality.

---

## Results

### def:pinching-operator — Definition "Pinching operator" (statement L1207-L1217)
- **Statement (faithful):** For `A in Herm(C^2)` with spectral decomposition
  `A = lambda_min(A) Pi + lambda_max(A) (I - Pi)`, where `Pi`, `(I - Pi)` are the
  orthogonal eigenspace projectors, the pinching operator
  `P_A : L(C^2) -> L(C^2)` is defined by
  `P_A(X) = Pi X Pi + (I - Pi) X (I - Pi)` for all `X in C^{2x2}`.
- **Proof:** none (definition).
- **Algorithmic realization:** Inputs: a 2x2 Hermitian `A` and an arbitrary 2x2
  `X`. (1) Eigendecompose `A` (2x2 Hermitian eigendecomposition; closed form or
  library); obtain the projector `Pi` onto one eigenvector and `I - Pi` onto the
  other. (2) Return `Pi X Pi + (I - Pi) X (I - Pi)`. Equivalently, in the
  eigenbasis of `A` this zeroes the off-diagonal block of `X`, keeping only the
  diagonal entries `X_{1,1}, X_{2,2}`. Already constructive. Numerical primitive:
  2x2 Hermitian eigendecomposition + rank-1 projector formation
  `Pi = v v^dagger`. Note the pinching operator is *linear* in `X` (unlike
  snapping).
- **Bound / correctness spec:** The represented object must satisfy: `P_A` is
  linear; `P_A(I) = I`; `P_A` is idempotent (`P_A(P_A(X)) = P_A(X)`); for
  Hermitian `X`, `P_A(X)` is Hermitian; `[P_A(X), A] = 0` for every `X` (proved
  in `thm:pinch`). When `A` has a degenerate spectrum (`Delta(A) = 0`) the
  projectors are not unique, so `P_A` is only defined up to choice of eigenbasis
  — this is the precondition that `thm:pinch` and the algorithm must guard
  (pinching is only used in the gapped branch).
- **Cross-check / oracle:** Idempotency `P_A(P_A(X)) = P_A(X)`; in the eigenbasis
  of `A`, `P_A(X)` equals the diagonal part of `X`. If `A = c I` (degenerate),
  pinching is basis-dependent and must not be invoked.
- **Numerical precision notes:** When `Delta(A)` is near zero the eigenvectors of
  `A` are numerically ill-defined (eigenvector rotation is amplified by
  `1/Delta`), so `Pi` is unstable. The algorithm only pinches in the gapped
  branch `Delta(A) >= eta`, which is exactly what keeps `Pi` well-conditioned.
- **Depends on:** `fact:pauli-properties`@1084 (only implicitly, for spectral
  decomposition / projectors); standard 2x2 spectral theorem.
- **Used by:** `thm:pinch`@1221 (defines the operator it bounds);
  `lem:transitivity-almost`@1406 (pinch by `B`); `lemma:double-extra-cheese`@1803
  (the `P_j(...)` operators @1835, @1856).
- **Risks / subtleties / suspected typos:** None in the definition itself. The
  load-bearing subtlety is that `P_A` is only canonical when `A` is gapped; the
  definition does not state this, but every downstream use restricts to gapped
  pivots.

---

### thm:pinch — Lemma "Pinching by a Hermitian qubit operator" (statement L1221-L1235, proof L1237-L1310 inline) [KEYSTONE, EXACT EQUALITY]
- **Statement (faithful):** Let `A in Herm(C^2)` have spectral decomposition
  `A = lambda_min(A) Pi + lambda_max(A) (I - Pi)`, and let `P_A` be the pinching
  operator of `def:pinching-operator`. Then for any `B in C^{2x2}`,
  ```
  [P_A(B), A] = 0    and    ||B - P_A(B)|| = ||[B,A]|| / Delta(A),
  ```
  where `Delta(A) = lambda_max(A) - lambda_min(A)` is the spectral gap.
  (Note: the conclusion is an EXACT EQUALITY, not an inequality; the bound
  `<= eps/Delta(A)` used elsewhere follows by inserting `||[B,A]|| <= eps`.)
- **Proof:** L1237-L1310, inline. Steps:
  1. By unitary invariance of operator norm and commutator, WLOG `A` is diagonal,
     `A = diag(lambda_min, lambda_max)`, `Pi = diag(1,0)`.
  2. Write `B = [[B11, B12],[B21, B22]]`. Direct computation:
     `[B,A] = Delta(A) * [[0, B12],[-B21, 0]]`.
  3. By definition, `P_A(B) = diag(B11, B22)`, which is diagonal in `A`'s basis,
     hence `[P_A(B), A] = 0`.
  4. `B - P_A(B) = [[0, B12],[B21, 0]]`. Using the Pauli-`Z = diag(1,-1)`,
     observe `B - P_A(B) = Delta(A)^{-1} * Z * [B,A]`.
  5. Unitary invariance under `Z` gives
     `||B - P_A(B)|| = ||Z [B,A]|| / Delta(A) = ||[B,A]|| / Delta(A)`.
- **Algorithmic realization:** Inputs: 2x2 Hermitian `A` (with `Delta(A) > 0`),
  arbitrary 2x2 `B`. Outputs: `P_A(B)` (the pinched matrix) and its error
  `||B - P_A(B)||`. Procedure: eigendecompose `A` -> projectors; form
  `P_A(B) = Pi B Pi + (I - Pi) B (I - Pi)`; the error can be computed two ways
  that must agree: directly as `||B - P_A(B)||` (operator norm of a 2x2) and via
  the formula `||[B,A]|| / Delta(A)`. Already constructive. Primitives: 2x2
  Hermitian eigendecomposition, spectral gap `Delta(A) = |lambda1 - lambda2|`,
  2x2 operator norm (largest singular value).
- **Bound / correctness spec:** Two assertions a test must enforce, to machine
  precision: (a) `[P_A(B), A] = 0` (commutator Frobenius/op norm = 0); (b) the
  EXACT equality `||B - P_A(B)|| == ||[B,A]|| / Delta(A)`. This is an equality
  oracle: any discrepancy beyond rounding means the code is wrong. Corollary used
  downstream (gapped branch): if `||[B,A]|| <= eps` and `Delta(A) >= eta`, then
  `||B - P_A(B)|| <= eps/eta`.
- **Cross-check / oracle:** eps=0 reduction: if `[B,A] = 0` then `B = P_A(B)`
  exactly (pinching a commuting matrix is the identity). Worked example: the
  technical-overview pinch at L513-525 (`||B_hat - B|| <= ||[A,B]||/Delta(A)`)
  is exactly this lemma's inequality form, cross-referenced at L521. Idempotency:
  `P_A(P_A(B)) = P_A(B)`. Note `B` need not be Hermitian; if `B` is Hermitian so
  is `P_A(B)`.
- **Numerical precision notes:** The right-hand side divides by `Delta(A)`; when
  `Delta(A) -> 0` the equality still holds mathematically but both sides blow up,
  and the eigenbasis of `A` becomes ill-conditioned (see def note). Guard with
  the gapped precondition `Delta(A) >= eta > 0`. A pinch by a numerically
  degenerate `A` should be a loud failure (Rule 4), not a silent
  divide-by-near-zero. The equality is robust to which eigenvector convention is
  chosen because both sides are unitary-conjugation invariant.
- **Depends on:** `def:pinching-operator`@1207; unitary invariance of operator
  norm (standard); the 2x2 spectral theorem. (No nontrivial prior lemma invoked
  in the proof; the `Z`-conjugation trick is elementary.)
- **Used by:** technical overview @521 (informal); `lem:transitivity-almost`@1406
  (produces `A'`, `C'` with `||A - A'|| <= eps/xi`); `lemma:double-extra-cheese`
  @1803 (commutation of `P_j(...)` with `R_j` @1835; rounding-error bound @1856).
- **Risks / subtleties / suspected typos:** The header KIND in the registry says
  "lemma" though the label prefix is `thm:`; the environment is
  `\begin{lemma}` (it IS a lemma despite the `thm:` label). The equality is often
  quoted downstream as the inequality `<= eps/Delta`, which is correct but loses
  information; keep the equality form as the test oracle. The technical overview
  at L525 writes `Delta(A) = |lambda_max - lambda_min|` with absolute value,
  whereas this lemma writes `Delta(A) = lambda_max - lambda_min` without bars;
  these agree because `lambda_max >= lambda_min` by definition.

---

### def:snapping-operator — Definition "Snapping operation" (statement L1319-L1325)
- **Statement (faithful):** The snapping operation is the **(nonlinear)** map
  `S : Herm(C^2) -> Herm(C^2)`, `X -> S(X) := lambda_max(X) * I`, where
  `lambda_max(X)` is the largest eigenvalue of `X`.
- **Proof:** none (definition).
- **Algorithmic realization:** Input: 2x2 Hermitian `X`. (1) Compute
  `lambda_max(X)` (top eigenvalue of a 2x2 Hermitian; closed form or library).
  (2) Return `lambda_max(X) * I`. Already constructive. Primitive: 2x2 Hermitian
  largest eigenvalue. The output is always a multiple of identity, hence commutes
  with EVERY matrix (this is the property exploited in the rounding argument —
  contrast pinching, which only makes the result commute with the pivot `A`).
- **Bound / correctness spec:** Invariant: `S(X) = lambda_max(X) I` is Hermitian
  and `[S(X), Y] = 0` for all `Y`. `S` is nonlinear (because `lambda_max` is
  nonlinear in `X`), so it is NOT a pinching-style projection; do not assume
  `S(X + Y) = S(X) + S(Y)`. Idempotency: `S(S(X)) = S(X)` (since
  `lambda_max(c I) = c`).
- **Cross-check / oracle:** For `X = c I`, `S(X) = c I = X` (snapping a multiple
  of identity is the identity map). For `X = diag(a,b)` with `a <= b`,
  `S(X) = b I`.
- **Numerical precision notes:** `lambda_max` ties (degenerate `X`, `Delta(X)=0`)
  are harmless here — `lambda_max` is still well-defined even when eigenvalues
  coincide (no eigenvector needed, unlike pinching). The choice of which
  eigenvalue is "max" is unambiguous up to the tie itself.
- **Depends on:** standard 2x2 spectral theorem (`lambda_max`).
- **Used by:** `lemma:snapping-hermitian-qubit-hermitian-operator`@1326 (bounds
  its cost); `thm:snapping-2-local-hamiltonian-term`@1570 (snaps all
  `A_s^alpha`); `thm:transforming-hamiltonian`@1601 (the two snapping rounds).
- **Risks / subtleties / suspected typos:** The choice `lambda_max` (rather than
  `lambda_min` or the midpoint `(lambda_max+lambda_min)/2 * I`) is a deliberate
  convention; the cost is `Delta(X)` either way for max/min, but the midpoint
  would give cost `Delta(X)/2`. The paper uses `lambda_max`; keep it for fidelity
  even though midpoint snapping would tighten the constant.

---

### lemma:snapping-hermitian-qubit-hermitian-operator — Lemma "Snapping a Hermitian qubit operator to the identity" (statement L1326-L1337, proof L1339-L1369 inline) [KEY, EXACT EQUALITY]
- **Statement (faithful):** Let `B in Herm(C^2)` with spectral decomposition
  `B = lambda_min(B) Pi + lambda_max(B) (I - Pi)`, and let `S` be the snapping
  operator. Then
  ```
  ||B - S(B)|| = lambda_max(B) - lambda_min(B) = Delta(B),
  ```
  where `Delta(B)` is the spectral gap. (EXACT EQUALITY.)
- **Proof:** L1339-L1369, inline. Steps:
  1. By unitary invariance, WLOG `B = diag(lambda_min, lambda_max)`.
  2. `S(B) = lambda_max(B) I = diag(lambda_max, lambda_max)`.
  3. `S(B) - B = diag(lambda_max - lambda_min, 0) = diag(Delta(B), 0)`.
  4. Operator norm of a Hermitian = max absolute eigenvalue, hence
     `||B - S(B)|| = Delta(B)`.
- **Algorithmic realization:** Input: 2x2 Hermitian `B`. Output: `S(B)` and its
  error `Delta(B)`. Procedure: eigendecompose `B`; `S(B) = lambda_max(B) I`;
  error `= lambda_max(B) - lambda_min(B)`. Already constructive. Primitives: 2x2
  Hermitian eigenvalues, spectral gap.
- **Bound / correctness spec:** EXACT equality `||B - S(B)|| == Delta(B)`. Test
  oracle: compute the operator norm of `B - S(B)` directly and assert it equals
  `Delta(B)` to machine precision. Corollary used in the nearly-degenerate branch
  (cross-referenced @533): if `Delta(B) < eta`, then `||B - S(B)|| < eta`.
- **Cross-check / oracle:** eps-free oracle: for `B = c I`, `Delta(B) = 0` and
  `S(B) = B`, so error 0. Technical-overview cross-ref @533 (`||A_hat - A||` is
  at most `Delta(A) < eta`). The decisive oracle: `||B - S(B)||` (a direct 2x2
  operator-norm computation) equals `|lambda_max - lambda_min|`.
- **Numerical precision notes:** No eigenvector is needed, only eigenvalues, so
  this is stable even at full degeneracy. Tie in `lambda_max` is harmless. The
  branch decision `Delta(B) < eta` vs `>= eta` is the finite-precision-sensitive
  comparison (see CLAUDE.md callout), but the bound is robust because both arms
  ("gap or snap") are individually bounded.
- **Depends on:** `def:snapping-operator`@1319; the fact that a Hermitian
  matrix's operator norm = max absolute eigenvalue (standard).
- **Used by:** technical overview @533 (informal); `thm:snapping-2-local-`
  `hamiltonian-term`@1570 (per-component snapping cost `< eta`, summed to the
  `4 eta` term); `thm:transforming-hamiltonian`@1601 (both snapping rounds, error
  budgets `4 eta_2`, `4 eta_1`).
- **Risks / subtleties / suspected typos:** None found. Clean equality. Note that
  the proof writes `S(B) - B` (L1358) while the statement bounds `B - S(B)`
  (L1333); these have equal operator norm so it is harmless.

---

### lem:transitivity — Lemma "Gapped spectra imply transitivity of commutativity" (statement L1373-L1378, proof L1379-L1396 inline) [QUBIT-ONLY MIRACLE]
- **Statement (faithful):** Let `A, B, C in Herm(C^2)` and suppose `B` has
  non-zero spectral gap `Delta(B) = lambda_max(B) - lambda_min(B) > 0`. Then
  ```
  [A,B] = 0   and   [B,C] = 0   implies   [A,C] = 0.
  ```
- **Proof:** L1379-L1396, inline. Steps:
  1. Since `Delta(B) > 0`, `B` has a UNIQUE eigenbasis; let `{Pi, Pi^perp}` be
     the orthogonal eigenspace projectors.
  2. `A` commutes with `B` and `C` commutes with `B`, so by simultaneous
     diagonalization (`fact:sim-diag`) AND the uniqueness from `Delta(B) > 0`,
     all THREE matrices are diagonal in the *same* basis `{Pi, Pi^perp}`:
     `A = a1 Pi + a2 Pi^perp`, `B = b1 Pi + b2 Pi^perp`, `C = c1 Pi + c2 Pi^perp`.
  3. By orthogonality of `{Pi, Pi^perp}` (all cross-commutators of projectors
     vanish), `[A,C] = a1 c2 [Pi, Pi^perp] + a2 c1 [Pi^perp, Pi] + ... = 0`.
  - Footnote (L1381) records the failure mode: without `Delta(B) > 0`, one can
    only conclude pairwise simultaneous diagonalizability, not joint; if `B` is a
    multiple of identity, any two non-commuting `A, C` are a counterexample.
- **Algorithmic realization:** Not an algorithm to run on its own; it is the
  *correctness certificate* for the pinch-then-share-eigenbasis step. Realized in
  code as the assertion that after pinching by a gapped pivot, two distinct
  pinched operators on the same qubit commute with each other (verified by
  computing their commutator and asserting it is 0). The gap precondition
  `Delta(B) > 0` (in practice `>= eta`) is checked before relying on this. This
  is the qubit-specific property that FAILS for `d >= 3` (degenerate eigenspaces)
  — see CLAUDE.md callout; do not generalize to qudits.
- **Bound / correctness spec:** `[A,C] = 0` exactly, given `[A,B]=[B,C]=0` and
  `Delta(B) > 0`. A test must include the negative case: with `B = I`
  (`Delta(B) = 0`) and `A, C` non-commuting (e.g. Pauli `X`, `Z`), the
  conclusion FAILS — the gap precondition is load-bearing.
- **Cross-check / oracle:** Positive: random gapped `B`, `A` and `C` chosen to
  commute with `B` (i.e. diagonal in `B`'s basis), assert `[A,C] = 0`. Negative
  (decisive): `B = I`, `A = X`, `C = Z`, then `[A,B]=[B,C]=0` but
  `[A,C] = 2i Y != 0` — confirms the gap hypothesis is necessary.
- **Numerical precision notes:** "Non-zero spectral gap" is an exact hypothesis;
  numerically it must be `Delta(B) >= eta` for the unique-eigenbasis claim to be
  stable. Near `Delta(B) = 0` the shared-basis conclusion is fragile because the
  eigenbasis is ill-defined; this is precisely why the algorithm snaps rather
  than pinches in that regime.
- **Depends on:** `fact:sim-diag`@1022 (simultaneous diagonalization of commuting
  Hermitians); the uniqueness of eigenbasis when `Delta(B) > 0` (standard).
- **Used by:** technical overview @254 (footnote forward-ref);
  `lem:transitivity-almost`@1406 (invoked at L1414 to get `[C', A'] = 0`);
  `lemma:double-extra-cheese`@1803 (L1835: `P_j(A_j^alpha)` and `P_j(B_j^beta)`
  commute because both commute with the gapped pivot `R_j`).
- **Risks / subtleties / suspected typos:** None in the math. The registry KIND
  is "lemma" and label is `lem:transitivity` — consistent. The footnote about the
  failure for non-gapped `B` is important for tests (it gives the canonical
  counterexample).

---

### lem:transitivity-almost — Lemma "Gapped spectra imply transitivity of almost-commutativity" (statement L1406-L1412, proof L1413-L1422 inline) [KEY, robust version]
- **Statement (faithful):** Let `A, B, C in Herm(C^2)` and suppose `B` has
  non-zero spectral gap `Delta(B) = lambda_max(B) - lambda_min(B) > xi`. Then
  ```
  ||[A,B]|| <= eps  and  ||[B,C]|| <= eps
     implies  ||[A,C]|| <= (2 eps / xi) ( ||A|| + ||C|| + eps/xi ).
  ```
  When `||A|| <= 1`, `||C|| <= 1`, and `xi >= eps > 0`, the bound becomes
  ```
  ||[A,C]|| <= 4 eps/xi + 2 eps^2 / xi^2 <= 6 eps/xi.
  ```
- **Proof:** L1413-L1422, inline. Steps:
  1. By `thm:pinch` (pinch `A` and `C` by `B`), there exist `A'`, `C'` with
     `[A', B] = [B, C'] = 0` and `||A - A'|| <= eps/xi`, `||C - C'|| <= eps/xi`
     (since `||[A,B]||, ||[B,C]|| <= eps` and `Delta(B) > xi`).
  2. By `lem:transitivity` (gap `Delta(B) > xi > 0`), `[C', A'] = 0`.
  3. Triangle-bound via `lem:transitivity-of-almost-commutatitivty`:
     `||[A,C]|| <= 2 ||A - A'|| ||C|| + ||[A', C]||`.
  4. Apply the same fact again to `[A', C] = -[C, A']`:
     `||[C, A']|| <= 2 ||C - C'|| ||A'|| + ||[C', A']||`, and `[C', A'] = 0`.
  5. Substitute `||A - A'||, ||C - C'|| <= eps/xi` to get
     `||[A,C]|| <= (2 eps/xi) ||C|| + (2 eps/xi) ||A'||`, and bound
     `||A'|| <= ||A|| + eps/xi`, giving
     `||[A,C]|| <= (2 eps/xi)( ||C|| + ||A|| + eps/xi )`.
- **Algorithmic realization:** Not run standalone; it is the correctness
  certificate for the "transitivity" step in the main proof (`thm:transforming-`
  `hamiltonian` Case 2 @1757-1768, where `||[B_i^beta, A_i^{alpha*}]|| <= eps_2`
  and `||[A_i^{alpha*}, R_i]|| <= eps_2` yield a bound on `||[B_i^beta, R_i]||`).
  Realized in code as: given two operators each almost-commuting with a gapped
  pivot, certify their mutual commutator is at most `6 eps/xi` (under the
  unit-norm, `xi >= eps` regime). Inputs: `A, B, C`, `eps`, `xi`. Output:
  the certified bound on `||[A,C]||`. Already constructive; the underlying
  primitives are those of `thm:pinch`.
- **Bound / correctness spec:** The test asserts the general inequality
  `||[A,C]|| <= (2 eps/xi)(||A|| + ||C|| + eps/xi)` at the hypothesis boundary,
  and the simplified `<= 6 eps/xi` under `||A||,||C|| <= 1, xi >= eps > 0`. The
  empirical constant must NOT exceed the paper's `6` (Rule 6). Note the two
  tail terms `+ eps/xi` (inside the parenthesis) and `+ 2 eps^2/xi^2` (in the
  simplified form) must be kept — do not drop to `O(eps/xi)`.
- **Cross-check / oracle:** eps=0 reduction: if `||[A,B]|| = ||[B,C]|| = 0` and
  `Delta(B) > xi`, the bound gives `||[A,C]|| <= 0`, recovering `lem:transitivity`
  exactly. Boundary check: at `eps = xi` (unit norms), simplified bound is
  `4 + 2 = 6`; confirm the empirical `||[A,C]||` stays under `6 eps/xi`.
- **Numerical precision notes:** The bound degrades as `1/xi` and `1/xi^2`; near
  `xi -> 0` it is vacuous, consistent with the gapped precondition. The strict
  inequality `Delta(B) > xi` (strict, not `>=`) is what guarantees
  `||A - A'|| <= eps/xi` via `thm:pinch` (`eps/Delta(B) < eps/xi`); using `>=`
  would still give `<= eps/xi` but the paper writes `>`. Robust to the branch
  taken because both pinch errors are individually bounded by `eps/xi`.
- **Depends on:** `thm:pinch`@1221 (produces `A'`, `C'` with `eps/xi` bound,
  L1414); `lem:transitivity`@1373 (gives `[C', A'] = 0`, L1414);
  `lem:transitivity-of-almost-commutatitivty`@999 (the triangle bound, applied
  twice at L1416, L1418).
- **Used by:** `thm:transforming-hamiltonian`@1601 (Case 2, L1757 and L1768 —
  bounding `||[B_i^beta, R_i]||` and similar via transitivity through a gapped
  pivot). NOTE: this is the *only* downstream invocation of the robust
  transitivity lemma; the multi-qubit pinching helper
  `lemma:double-extra-cheese`@1803 uses the EXACT `lem:transitivity` (@1835), not
  the almost version.
- **Risks / subtleties / suspected typos:** TWO confirmed `.tex` slips here, both
  cosmetic but worth logging:
  (1) **L1407 doubled equality:** "`\Delta(B)=\Delta(B)=\lambda_{\max}(B) -
  \lambda_{\min}(B) > \xi`" — `Delta(B)` is written twice. Should read
  `Delta(B) = lambda_max(B) - lambda_min(B) > xi`.
  (2) **L1420 `=` should be `<=`:** the justification reads
  "`\|A'\| = \|A\| + \eps/\xi`" but it must be the inequality
  `||A'|| <= ||A|| + eps/xi` (it comes from `||A'|| <= ||A|| + ||A - A'||` and
  `||A - A'|| <= eps/xi`, a triangle inequality, NOT an equality). The displayed
  bound on the same line correctly uses `<=`; only the right-margin annotation is
  wrong.
  Also note the registry's stated final form "`<= 6eps/xi`" matches the `.tex`
  but only under the side conditions `||A||,||C|| <= 1` and `xi >= eps > 0`; the
  general bound `(2eps/xi)(||A||+||C||+eps/xi)` is the primary statement.

---

## Dependencies OUT / Dependencies INTO this region

- **OUT** (results here used by later shards / sections):
  - `def:pinching-operator`@1207 -> `thm:pinch`@1221; `lem:transitivity-almost`
    @1406 (L1414); `lemma:double-extra-cheese`@1803 (L1835, L1856).
  - `thm:pinch`@1221 -> technical overview @521; `lem:transitivity-almost`@1406
    (L1414); `lemma:double-extra-cheese`@1803 (L1835 commutation with `R_j`,
    L1856 rounding-error bound).
  - `def:snapping-operator`@1319 -> `thm:snapping-2-local-hamiltonian-term`@1570
    (L1584); `thm:transforming-hamiltonian`@1601 (snapping rounds).
  - `lemma:snapping-hermitian-qubit-hermitian-operator`@1326 -> technical
    overview @533; `thm:snapping-2-local-hamiltonian-term`@1570 (L1584);
    `thm:transforming-hamiltonian`@1601.
  - `lem:transitivity`@1373 -> technical overview @254 (footnote);
    `lem:transitivity-almost`@1406 (L1414); `lemma:double-extra-cheese`@1803
    (L1835).
  - `lem:transitivity-almost`@1406 -> `thm:transforming-hamiltonian`@1601
    (L1757, L1768).

- **INTO** (results from outside this region cited here):
  - `lem:transitivity-of-almost-commutatitivty`@999 (Shard A/B, §2) — the leading
    commutator triangle bound, used twice in the proof of
    `lem:transitivity-almost` (L1416, L1418).
  - `fact:sim-diag`@1022 (§2) — simultaneous diagonalization of commuting
    Hermitians, used in the proof of `lem:transitivity` (L1381).
  - Standard external math (NOT cited as named theorems here): the 2x2 spectral
    theorem, unitary invariance of the operator norm, and "operator norm of a
    Hermitian = max |eigenvalue|". None of these is an externally cited result
    like Weyl/Bravyi-Vyalyi; they are elementary and proved/used inline.

## Open questions / escalations
1. **L1407 typo** (`Delta(B)=Delta(B)=...`): cosmetic doubled equality. Log to
   `paper/FINDINGS.md`. Does not affect any bound.
2. **L1420 `=` vs `<=`** in the right-margin annotation `||A'|| = ||A|| + eps/xi`:
   should be `<=` (triangle inequality). The displayed inequality is correct;
   only the annotation is wrong. Log to FINDINGS. Does not affect the stated
   `(2eps/xi)(||A||+||C||+eps/xi)` bound, which uses `<=`.
3. **`thm:pinch` is labelled `thm:` but is a `\begin{lemma}`** (and the registry
   calls it kind "lemma"). Purely a label-prefix mismatch; harmless, but worth
   noting so downstream `\Cref{thm:pinch}` renders as "Lemma" not "Theorem".
4. **Snapping convention (`lambda_max` vs midpoint):** the paper snaps to
   `lambda_max(X) I`, costing exactly `Delta(X)`. A midpoint snap
   `((lambda_max+lambda_min)/2) I` would cost `Delta(X)/2` and could tighten the
   global constant `216`. We keep `lambda_max` for fidelity to the paper but flag
   that the headline constant is convention-dependent at this primitive. Not an
   error in the paper.
