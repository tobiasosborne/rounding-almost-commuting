# Shard D — Local-to-Global Framework for Operators on 2 Qubits (L1424-L1596)

## Scope
Section 4 of the paper (`main.tex` L1424-1596). Establishes the bridge between
*global* two-qubit commutator bounds and *local* single-qubit algebraic
constraints. Four results: (1) `algebra-fact-pauli-decomposition` — the local
Pauli decomposition `h_{s,r} = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)` of a
two-qubit operator with the explicit coefficient extraction
`A^(alpha) = (1/2) Tr_r[(I (x) sigma^(alpha)) h]`; (2) `def:gapped-pauli-decomp`
— the `(s,eta)`-gapped property (some local component has spectral gap `>= eta`);
(3) `lem:opnorm-orthog-components` — an operator-norm lower bound for sums over
Hilbert-Schmidt-orthogonal binary observables, which (4) feeds
`thm:comm-propagates-down` — almost-commutation of two-qubit terms propagates
*down* to all pairs of local Pauli components with the SAME `eps`; plus
`thm:snapping-2-local-hamiltonian-term` — a not-`(s,eta)`-gapped term is within
`4 eta` of a 1-local term (snap all four `A_s^(alpha)`).

No proofs are deferred out of this region. `lem:opnorm-orthog-components` is a
`restatable` (its proof is given inline here, L1500-1533). These results are the
core machinery consumed by Shard E: `thm:transforming-hamiltonian` (L1601) and
`lemma:double-extra-cheese` (L1803) invoke `thm:comm-propagates-down`,
`thm:snapping-2-local-hamiltonian-term`, `algebra-fact-pauli-decomposition`, and
`def:gapped-pauli-decomp` repeatedly. The technical-overview prose (Shard A,
L498-552, L729) cites `algebra-fact-pauli-decomposition` and
`thm:comm-propagates-down` informally.

---

## Results

### algebra-fact-pauli-decomposition — Lemma "Local Pauli decomposition" (statement L1437-L1443, proof L1444-L1467 inline)
- **Statement (faithful):** Let `h_{s,r} in L(H_s (x) H_r)` be a linear
  two-qubit operator on qubits `s`, `r`. Then it decomposes as
  `h_{s,r} = sum_{alpha=0}^{3} A_s^(alpha) (x) sigma_r^(alpha)`, where
  `{sigma_r^(alpha)}_{alpha=0}^3` are the Pauli matrices on qubit `r` and
  `{A_s^(alpha)}_{alpha=0}^3` is an ensemble of `2x2` complex matrices.
  Furthermore the components `{A_s^(alpha)}` are Hermitian if and only if
  `h_{s,r}` is Hermitian. The coefficient extraction formula (eqn `A-S-Alpha`,
  L1457-1459) is
  `A_s^(alpha) = (1/2) Tr_r[(I (x) sigma_r^(alpha)) h_{s,r}] = (1/2) Tr_r[h_{s,r} (I (x) sigma_r^(alpha))]`.
- **Proof:** L1444-1467, inline. (a) Tensor products of Paulis form a basis of
  `L(C^2 (x) C^2)`, so `h_{s,r} = sum_{alpha,beta} c_{alpha,beta} sigma_s^(beta) (x) sigma_r^(alpha)`;
  set `A_s^(alpha) = sum_beta c_{alpha,beta} sigma_s^(beta)`. (b) `(<=)` if each
  `A_s^(alpha)` Hermitian, tensor with Hermitian Pauli + sum stays Hermitian.
  (c) `(=>)` compute `Tr_r[(I (x) sigma_r^(alpha)) h_{s,r}]`; by Pauli trace
  orthogonality `Tr[sigma^(alpha) sigma^(beta)] = 2 delta_{alpha,beta}`
  (`fact:pauli-properties`) only the `beta=alpha` term survives, giving
  `2 A_s^(alpha)`; same from the right; so `A_s^(alpha) = (1/2)Tr_r[...]`; then
  `(A_s^(alpha))^dagger = A_s^(alpha)` via the dagger / "socks and shoes"
  computation (L1461-1466).
- **Algorithmic realization:** Already fully constructive. Input: a `4x4`
  Hermitian (or general) `h_{s,r}`. Output: four `2x2` matrices `A_s^(alpha)`,
  `alpha=0..3`. Primitive: for each `alpha`, form `I (x) sigma^(alpha)` (`4x4`),
  multiply, take the partial trace `Tr_r` over qubit `r` (sum the two `2x2`
  diagonal blocks under the convention `s` = first factor), scale by `1/2`. No
  eigendecomposition needed for the decomposition itself. Reconstruction
  `sum_alpha A_s^(alpha) (x) sigma^(alpha)` must return `h_{s,r}` exactly.
- **Bound / correctness spec:** EXACT identity (not an inequality):
  `h_{s,r} = sum_{alpha=0}^3 A_s^(alpha) (x) sigma_r^(alpha)` with
  `A_s^(alpha) = (1/2) Tr_r[(I (x) sigma_r^(alpha)) h_{s,r}]`. Test asserts:
  round-trip reconstruct equals input to machine precision; and
  `A_s^(alpha) = (A_s^(alpha))^dagger` for all `alpha` iff `h_{s,r}` Hermitian.
- **Cross-check / oracle:** Decompose then reconstruct = identity (idempotent
  round-trip). For `h_{s,r}` Hermitian, all four `A_s^(alpha)` Hermitian. For
  `h_{s,r} = M (x) I` (product, identity on `r`): `A^(0) = M`, `A^(1,2,3) = 0`.
  Matches the technical-overview expansion at L500.
- **Numerical precision notes:** Pure linear algebra (matrix mults, partial
  trace); no thresholds, no near-degeneracy. Errors are at the level of
  floating-point matrix arithmetic only; the `1/2` factor and the
  `Tr[sigma sigma]=2` normalization must be kept consistent (a missing or extra
  factor of 2 is the classic bug here).
- **Depends on:** `fact:pauli-properties @1084` (trace orthogonality + basis
  expansion; cited at L1445, L1452).
- **Used by:** `thm:comm-propagates-down @1534` (L1536); `thm:snapping-2-local-hamiltonian-term @1570` (L1579); `lemma:double-extra-cheese @1803` (L1822); technical overview L498, L544-547.
- **Risks / subtleties / suspected typos:** None of substance. The lemma is
  stated for general linear `h_{s,r}` and the Hermitian iff is an extra clause —
  keep the general version; the rest of the paper only uses the Hermitian case.

---

### def:gapped-pauli-decomp — Definition "Gapped Pauli decomposition" (L1470-L1477)
- **Statement (faithful):** A two-qubit operator `h_{s,r} in Herm(H_s (x) H_r)`
  is `eta`-gapped on the `s`-subsystem (written `(s,eta)`-gapped) if some local
  component `A_s^(alpha)` in `h_{s,r} = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)`
  is `eta`-gapped, i.e. there exists `alpha*` with
  `Delta(A_s^(alpha*)) >= eta`. The `(r,eta)`-gapped property is defined
  symmetrically (using the decomposition about qubit `r`). The operator is
  `eta`-gapped on both subsystems if it is both `(r,eta)`- and `(s,eta)`-gapped.
- **Proof:** N/A (definition).
- **Algorithmic realization:** Predicate. Input: `h_{s,r}` (`4x4` Hermitian),
  threshold `eta`. Procedure: decompose about `s`
  (`algebra-fact-pauli-decomposition`), compute each `Delta(A_s^(alpha)) =
  |lambda_max - lambda_min|` via a `2x2` Hermitian eigendecomposition, return
  `max_alpha Delta(A_s^(alpha)) >= eta`. For "both subsystems" run the predicate
  about `s` AND about `r`. Output: boolean (and, in practice, the witness `alpha*`
  / pivot component achieving the max gap).
- **Bound / correctness spec:** The invariant: `(s,eta)`-gapped iff
  `max_{alpha in {0,1,2,3}} Delta(A_s^(alpha)) >= eta`. NOT-gapped iff
  `Delta(A_s^(alpha)) < eta` for ALL `alpha` (the form used by
  `thm:snapping-2-local-hamiltonian-term`, L1583).
- **Cross-check / oracle:** A term whose `s`-decomposition has one component
  equal to a nondegenerate `diag(a,b)`, `|a-b| >= eta`, is `(s,eta)`-gapped. A
  term where every `A_s^(alpha)` is a multiple of identity (so all gaps 0) is
  not `(s,eta)`-gapped for any `eta > 0` — and is already 1-local on `s`.
- **Numerical precision notes:** This is the load-bearing thresholded comparison
  `Delta >< eta` flagged in CLAUDE.md (domain callout). At `Delta approx eta`
  the branch (gap vs snap) is finite-precision-sensitive; misclassification near
  the boundary is the most likely source of a wrong arm firing. The downstream
  bound is robust to the branch (both arms are individually bounded), but the
  classifier itself should use a certified gap if precision is in doubt. Note
  "any of the components" = an OR over four gaps, so the gapped test is a `max`;
  the snapping precondition is the negation (an AND of four strict `<`).
- **Depends on:** `algebra-fact-pauli-decomposition @1437` (defines the
  components `A_s^(alpha)`); `Delta(.)` / spectral gap notation (from Section 3,
  `def:snapping-operator @1319` context).
- **Used by:** `thm:snapping-2-local-hamiltonian-term @1570` (L1572, L1583);
  `lemma:double-extra-cheese @1803`; `thm:transforming-hamiltonian @1601` (L1640,
  L1663-1664) — the `eta_2` / `eta_1` gapped classification.
- **Risks / subtleties / suspected typos:** L1471 reads "if any of the local
  components ... is `eta`-gapped" then "there exists a matrix `A_s^(alpha*)`
  which is `eta`-gapped such that `Delta(A_s^(alpha*)) >= eta`" — the phrase "is
  `eta`-gapped" is defined inline as `Delta >= eta`; self-referential wording but
  unambiguous. No typo of consequence.

---

### lem:opnorm-orthog-components — Lemma "Operator norm lower bound from orthogonal components" (statement L1483-L1498, proof L1500-L1533 inline)
- **Statement (faithful):** Let `{M_i}_i subset C^{d1 x d1}`, and let
  `{N_i}_i subset C^{d2 x d2}` be Hermitian binary observables satisfying
  `N_i^2 = I_{d2}` and `Tr[N_i N_j] = d2 delta_{i,j}`. Then any operator of the
  form `T = sum_i M_i (x) N_i` satisfies `||T|| >= ||M_i||` for every `i`.
- **Proof:** L1500-1533, inline. (a) `T^dagger T = sum_{i,j} M_i^dagger M_j (x) N_i N_j`
  (uses `N_i` Hermitian). (b) Partial trace over subsystem 2 and HS-orthogonality
  `Tr[N_i N_j] = d2 delta_{i,j}` give `Tr_2[T^dagger T] = d2 sum_i M_i^dagger M_i`.
  (c) By `fact:op-norm-ptrace`,
  `||T||^2 = ||T^dagger T|| >= (1/d2) ||Tr_2[T^dagger T]|| = ||sum_i M_i^dagger M_i||`.
  (d) Each `M_j^dagger M_j` is PSD, so `sum_j M_j^dagger M_j >= M_i^dagger M_i`,
  hence `||sum_j M_j^dagger M_j|| >= ||M_i^dagger M_i|| = ||M_i||^2`. (e) Combine:
  `||T||^2 >= ||M_i||^2`, so `||T|| >= ||M_i||`.
- **Algorithmic realization:** Not an algorithm to run on inputs — it is a
  *bound* used to certify `thm:comm-propagates-down`. Numerically it can be
  audited: pick random `M_i`, `N_i = sigma^(a) (x) sigma^(b)` (which are
  Hermitian, square to `I`, HS-orthogonal with `d2 = 4`), form
  `T = sum M_i (x) N_i`, check `||T|| >= max_i ||M_i||` via top singular values.
- **Bound / correctness spec:** Inequality test asserts, for all `i`:
  `||sum_i M_i (x) N_i|| >= ||M_i||`. Tight when only one `M_i` is nonzero (then
  `||T|| = ||M_i||` since `N_i` is an isometry-like factor with `||N_i||=1`).
- **Cross-check / oracle:** Single-component case `T = M_1 (x) N_1` with
  `N_1^2 = I`: `||T|| = ||M_1|| ||N_1|| = ||M_1||` — equality, the extremal case.
  General case strict `>=`. Sanity: with `M_i` scalars this reduces to
  `|| sum c_i N_i || >= |c_i|`, true since the `N_i` are orthonormal observables.
- **Numerical precision notes:** Operator-norm computation = largest singular
  value; stable. No thresholds. The proof's PSD-ordering step
  (`sum_j M_j^dagger M_j >= M_i^dagger M_i`) is exact algebra.
- **Depends on:** `fact:op-norm-ptrace @1055`
  (`||rho_{12}|| >= (1/d2)||Tr_2 rho_{12}||`; cited at L1514).
- **Used by:** `thm:comm-propagates-down @1534` (L1561-1563).
- **Risks / subtleties / suspected typos:** SUBTLETY — `fact:op-norm-ptrace`
  (L1055-1060) is stated for *density operators* `rho_{1,2} in D(H_{1,2})`
  (trace-1, PSD), and its proof uses the variational identity
  `||rho|| = max_{tau in D} Tr(rho tau)` which holds for PSD operators. Here it
  is applied to `T^dagger T`, which is PSD but generally NOT trace-1. The
  application is valid because (i) `T^dagger T` is PSD so `||T^dagger T||` is its
  top eigenvalue and the `max over D` characterization still gives it, and
  (ii) operator norm and the inequality are homogeneous under positive scaling.
  But the cited Fact's statement domain (`D(H)`, density operators) does not
  literally cover `T^dagger T`. FINDINGS candidate: the Fact should be stated
  for arbitrary PSD (or Hermitian) operators, or the proof of
  `lem:opnorm-orthog-components` should normalize `T^dagger T / Tr[T^dagger T]`.
  The conclusion is correct.

---

### thm:comm-propagates-down — Theorem "Commutation propagates down to local components" (statement L1534-L1542, proof L1543-L1566 inline)
- **Statement (faithful):** Let `h_{s,r}` and `h_{s,q}` be two 2-qubit linear
  operators on a shared qubit `s`, with local Pauli decompositions about `s`,
  `h_{s,r} = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)` and
  `h_{s,q} = sum_beta B_s^(beta) (x) sigma_q^(beta)`
  (`algebra-fact-pauli-decomposition`). Then if
  `||[h_{s,r}, h_{s,q}]|| <= eps` for some `eps >= 0`, it follows that
  `||[A_s^(alpha), B_s^(beta)]|| <= eps` for ALL `alpha, beta` (the SAME `eps`,
  no factor blow-up).
- **Proof:** L1543-1566, inline. (a) Pad with identity on the third qubit:
  `h_{s,r} = sum_alpha A_s^(alpha) (x) sigma_r^(alpha) (x) I_q`,
  `h_{s,q} = sum_beta B_s^(beta) (x) I_r (x) sigma_q^(beta)`. (b) Products:
  `h_{s,r} h_{s,q} = sum_{alpha,beta} A_s^(alpha) B_s^(beta) (x) sigma_r^(alpha) (x) sigma_q^(beta)`
  and the reversed product with `B_s^(beta) A_s^(alpha)`. (c) Subtract:
  `[h_{s,r}, h_{s,q}] = sum_{alpha,beta} [A_s^(alpha), B_s^(beta)] (x) (sigma_r^(alpha) (x) sigma_q^(beta))`.
  (d) By `fact:pauli-properties`, `{sigma_r^(alpha) (x) sigma_q^(beta)}` are
  pairwise HS-orthogonal binary observables on `H_r (x) H_q`
  (each squares to `I`, `Tr[..]= d2 delta`). (e) Apply
  `lem:opnorm-orthog-components` with `M_{(alpha,beta)} = [A_s^(alpha), B_s^(beta)]`,
  `N_{(alpha,beta)} = sigma_r^(alpha) (x) sigma_q^(beta)`:
  `||[A_s^(alpha), B_s^(beta)]|| <= ||[h_{s,r}, h_{s,q}]|| <= eps`.
- **Algorithmic realization:** Already constructive / verifiable. Input: two
  `4x4` (or `8x8` padded) Hermitians `h_{s,r}, h_{s,q}` with
  `||[h_{s,r}, h_{s,q}]|| <= eps`. Decompose both about `s`
  (`algebra-fact-pauli-decomposition`), get `{A_s^(alpha)}`, `{B_s^(beta)}`,
  form the 16 commutators `[A_s^(alpha), B_s^(beta)]` (each `2x2`), check each
  has operator norm `<= eps`. Primitive: partial trace (decomposition),
  `2x2` matrix commutator + operator norm (top singular value).
- **Bound / correctness spec:** For all `alpha, beta in {0,1,2,3}`:
  `||[A_s^(alpha), B_s^(beta)]|| <= ||[h_{s,r}, h_{s,q}]||`. Tested at the
  hypothesis boundary `||[h_{s,r}, h_{s,q}]|| = eps`: every one of the 16 local
  commutators must satisfy `<= eps`. The constant is exactly 1 (no blow-up).
- **Cross-check / oracle:** `eps = 0` reduction: if `[h_{s,r}, h_{s,q}] = 0`
  exactly, then all `[A_s^(alpha), B_s^(beta)] = 0` (every local pair commutes).
  This is the engine behind the technical-overview claim
  `||[A_1^(alpha), B_1^(beta)]|| <= eps` (L508). Construct `h` with a single
  nonzero component pair to see the bound is tight (equality possible).
- **Numerical precision notes:** No thresholds; only matrix arithmetic and an
  operator-norm comparison against `eps`. Robust. The decomposition's factor-of-2
  normalization must match the one used to *form* the commutator (consistency
  with `algebra-fact-pauli-decomposition`).
- **Depends on:** `algebra-fact-pauli-decomposition @1437` (L1536, the
  decompositions); `fact:pauli-properties @1084` (L1561, orthogonality of
  `sigma (x) sigma`); `lem:opnorm-orthog-components @1483` (L1561, the norm
  lower bound applied per `(alpha,beta)`).
- **Used by:** `thm:transforming-hamiltonian @1601` proof / `lemma:double-extra-cheese @1803` (L1747, L1761, L1841); technical overview L506, L549, L729.
- **Risks / subtleties / suspected typos:** TYPO (flagged in assignment, CONFIRMED):
  the statement (L1541) and the proof's final line (L1563) write capital
  `H_{s,r}`, `H_{s,q}` in `||[H_{s,r}, H_{s,q}]|| <= eps` where everywhere else
  (statement preamble L1536, products L1549-1553, definition) it is lowercase
  `h_{s,r}`, `h_{s,q}`. These are the same objects — a case-slip, not a different
  variable. FINDINGS candidate. Also note `h_{s,q}` is decomposed in terms of
  `sigma_q^(beta)` (qubit `q`), consistent throughout; the shared qubit is `s`.

---

### thm:snapping-2-local-hamiltonian-term — Theorem "Snapping 2-local terms into 1-local terms" (statement L1570-L1577, proof L1578-L1596 inline)
- **Statement (faithful):** Let `h_{s,r} in Herm(H_s (x) H_r)` be a two-qubit
  operator on qubits `s, r` which is NOT `(s,eta)`-gapped (per
  `def:gapped-pauli-decomp`). Then there exists a 1-local Hamiltonian term
  `hat{h}_r` (acting nontrivially only on qubit `r`) such that
  `||h_{s,r} - hat{h}_r|| <= 4 eta`.
- **Proof:** L1578-1596, inline. (a) Decompose
  `h_{s,r} = sum_alpha A_s^(alpha) (x) sigma_r^(alpha)`
  (`algebra-fact-pauli-decomposition`); spectrally
  `A_s^(alpha) = lambda_max^(alpha) Pi_s^(alpha) + lambda_min^(alpha)(I - Pi_s^(alpha))`.
  (b) NOT `(s,eta)`-gapped means `Delta(A_s^(alpha)) < eta` for ALL `alpha`.
  (c) Snap each: `hat{A}_s^(alpha) = S(A_s^(alpha)) = lambda_max(A_s^(alpha)) I_s`
  (`def:snapping-operator`); define
  `hat{h}_r := sum_alpha S(A_s^(alpha)) (x) sigma_r^(alpha) = sum_alpha lambda_max(A_s^(alpha)) sigma_r^(alpha)`
  — the `I_s` factors absorb, leaving an operator acting only on `r` (1-local).
  (d) Error: triangle inequality over the four `alpha`, then
  `||(A_s^(alpha) - hat{A}_s^(alpha)) (x) sigma_r^(alpha)|| = ||A_s^(alpha) - hat{A}_s^(alpha)|| * ||sigma_r^(alpha)||`
  with `||sigma_r^(alpha)|| = 1`; by `lemma:snapping-hermitian-qubit-hermitian-operator`
  the per-component error is exactly `Delta(A_s^(alpha))`; sum:
  `||h_{s,r} - hat{h}_r|| <= sum_alpha Delta(A_s^(alpha)) < 4 eta`, hence `<= 4 eta`.
- **Algorithmic realization:** Already constructive. Input: `h_{s,r}` (`4x4`
  Hermitian), threshold `eta`, with precondition NOT `(s,eta)`-gapped (all four
  `Delta(A_s^(alpha)) < eta`). Procedure: decompose about `s`
  (`algebra-fact-pauli-decomposition`); for each `alpha` compute
  `lambda_max(A_s^(alpha))` via `2x2` Hermitian eigendecomposition; emit
  `hat{h}_r = sum_alpha lambda_max(A_s^(alpha)) sigma_r^(alpha)` (a `2x2`
  operator on `r`, lifted with `I_s`). Primitives: partial trace, `2x2`
  eigendecomposition (`lambda_max`), spectral gap `Delta`. Output: 1-local
  `hat{h}_r`.
- **Bound / correctness spec:** `||h_{s,r} - hat{h}_r|| <= 4 eta`. Tighter
  certified spec (from the proof): `||h_{s,r} - hat{h}_r|| = ||sum_alpha (A_s^(alpha) - lambda_max(A_s^(alpha))I) (x) sigma_r^(alpha)|| <= sum_alpha Delta(A_s^(alpha))`,
  with each `Delta(A_s^(alpha)) < eta`. The test asserts both the headline
  `<= 4 eta` AND that `hat{h}_r` is genuinely 1-local (its `s`-decomposition has
  all components equal to multiples of `I`, i.e. `hat{h}_r` commutes with every
  operator on `s`).
- **Cross-check / oracle:** Per-component snapping equality
  `||A_s^(alpha) - S(A_s^(alpha))|| = Delta(A_s^(alpha))`
  (`lemma:snapping-hermitian-qubit-hermitian-operator`, exact). If all
  `A_s^(alpha)` are already multiples of `I` (gaps 0), `hat{h}_r = h_{s,r}`,
  error 0 — the `eta -> 0` / already-1-local oracle. The `4 eta` is the sum of
  four gaps each `< eta`; the bound is loose by construction (sum of four strict
  `< eta` is `< 4 eta`).
- **Numerical precision notes:** The precondition is the NOT-`(s,eta)`-gapped
  branch of the `Delta >< eta` decision (see `def:gapped-pauli-decomp` notes).
  If the classifier wrongly takes the snap branch for a component with
  `Delta approx eta`, the per-component error is still `Delta approx eta` so the
  total stays near `4 eta` — the bound is robust to a boundary misclassification.
  `lambda_max` ties (degenerate `A_s^(alpha)`) are harmless: snapping to
  `lambda_max I` is well-defined regardless of eigenvector ambiguity.
- **Depends on:** `algebra-fact-pauli-decomposition @1437` (L1579);
  `def:gapped-pauli-decomp @1470` (L1572, the not-gapped hypothesis);
  `def:snapping-operator @1319` (L1584, the map `S`);
  `lemma:snapping-hermitian-qubit-hermitian-operator @1326` (L1584, L1594, the
  exact per-component error `= Delta`).
- **Used by:** `thm:transforming-hamiltonian @1601` (L1641, the snapping step
  placing a term in `T_1`); `lemma:double-extra-cheese @1803` (indirectly).
- **Risks / subtleties / suspected typos:** (1) L1581-1582 write `A_s^{alpha}`
  (no parentheses) vs `A_s^{(alpha)}` elsewhere — purely cosmetic. (2) L1587 has
  an unbalanced-parenthesis typo: `( lambda_max(A_s^alpha) I_s ) (x) sigma_r^(alpha) )`
  — an extra `)`; the intended expression is
  `sum_alpha (lambda_max(A_s^alpha) I_s) (x) sigma_r^(alpha) = sum_alpha lambda_max(A_s^alpha) sigma_r^(alpha)`.
  FINDINGS candidate (cosmetic LaTeX, no math error). (3) The theorem produces a
  term on qubit `r` (subscript `hat{h}_r`) by snapping the components on `s` — the
  surviving qubit is the one NOT snapped. Make sure the implementation's "which
  qubit survives" matches: not `(s,eta)`-gapped on `s` => snap `s` => result lives
  on `r`. This mirrors `thm:transforming-hamiltonian` L1641 ("not `(j,eta_2)`-gapped
  => snap, term becomes 1-local on `i`").

---

## Dependencies OUT / Dependencies INTO this region
- **OUT** (results here used by later shards):
  - `algebra-fact-pauli-decomposition @1437` -> `thm:comm-propagates-down @1534` (L1536); `thm:snapping-2-local-hamiltonian-term @1570` (L1579); `lemma:double-extra-cheese @1803` (L1822); technical overview (Shard A) L498, L544.
  - `def:gapped-pauli-decomp @1470` -> `thm:snapping-2-local-hamiltonian-term @1570` (L1572); `thm:transforming-hamiltonian @1601` (L1640, L1663-1664); `lemma:double-extra-cheese @1803`.
  - `lem:opnorm-orthog-components @1483` -> `thm:comm-propagates-down @1534` (L1561).
  - `thm:comm-propagates-down @1534` -> `thm:transforming-hamiltonian @1601` / `lemma:double-extra-cheese @1803` (L1747, L1761, L1841); technical overview L506, L549, L729.
  - `thm:snapping-2-local-hamiltonian-term @1570` -> `thm:transforming-hamiltonian @1601` (L1641).
- **INTO** (results from outside this region cited here):
  - `fact:pauli-properties @1084` (Shard B/Prelim) -> `algebra-fact-pauli-decomposition` (L1445, L1452), `thm:comm-propagates-down` (L1561).
  - `fact:op-norm-ptrace @1055` (Shard B/Prelim) -> `lem:opnorm-orthog-components` (L1514).
  - `def:snapping-operator @1319` (Shard C) -> `thm:snapping-2-local-hamiltonian-term` (L1584).
  - `lemma:snapping-hermitian-qubit-hermitian-operator @1326` (Shard C) -> `thm:snapping-2-local-hamiltonian-term` (L1584, L1594) — supplies the exact per-component error `= Delta`.

## Open questions / escalations
1. `fact:op-norm-ptrace` (L1055) is stated for density operators
   `rho_{1,2} in D(H)` but is applied to the PSD-but-not-trace-1 operator
   `T^dagger T` inside `lem:opnorm-orthog-components` (L1514). Conclusion is
   correct (homogeneity + PSD), but the cited Fact's domain does not literally
   cover the use. Decide whether the implementation/spec restates the Fact for
   general Hermitian/PSD operators or normalizes `T^dagger T`. Escalate to the
   Shard B owner (Preliminaries) for the canonical fix.
2. The `4 eta` bound in `thm:snapping-2-local-hamiltonian-term` is a sum of four
   strict `< eta` gaps. Confirm downstream (`thm:transforming-hamiltonian`) uses
   the headline `<= 4 eta` and not the tighter `sum_alpha Delta(A_s^(alpha))`; if
   the headline `4 eta` is what propagates into the final `216 eps^{1/6}`
   constant, the test should certify `<= 4 eta` (the looser, load-bearing form).
