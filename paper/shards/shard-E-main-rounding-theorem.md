# Shard E — Rounding Almost Commuting 2-Local Qubit Hamiltonians (Main Theorem) (L1598-L1875)

## Scope
Section 5 of the paper, "Rounding Almost Commuting 2-Local Qubit Hamiltonians".
This region contains the headline result `thm:transforming-hamiltonian` (L1601-L1801)
— the deterministic O(m)-time classical algorithm that rounds a pairwise
eps-almost-commuting 2-local qubit Hamiltonian to a nearby *exactly* commuting
2-local qubit Hamiltonian with per-term error `<= 216 eps^(1/6)` — and the
technical helper `lemma:double-extra-cheese` (L1803-L1875), the multi-qubit
pinching lemma that simultaneously certifies (i) exact commutativity of the
pinched Hamiltonian and (ii) the `4(kappa_i/eta_i + kappa_j/eta_j)` rounding
error per term. The main theorem orchestrates every primitive proved in
earlier shards: snapping (`thm:snapping-2-local-hamiltonian-term`),
local-commutator propagation (`thm:comm-propagates-down`), almost-transitivity
(`lem:transitivity-almost`), pinching (`thm:pinch`), and the leading
triangle-inequality fact (`lem:transitivity-of-almost-commutatitivty`). The
proof of `lemma:double-extra-cheese` is given in full at the end of the section
(L1818-L1875). Section 6 (Applications) consumes the main theorem directly:
`thm:aclh-to-clh-reduction` @1881 and `corollary:NP-Containment` @1896 plug in
the operator-norm bound `216 m eps^(1/6)`.

---

## Results

### thm:transforming-hamiltonian — Theorem "Algorithmic rounding for almost commuting 2-local qubit Hamiltonians" (statement L1601-L1626, proof L1628-L1801 inline)

- **Statement (faithful):**
  Input: `H = sum_{I in I} h_I`, a 2-local Hamiltonian on `n` qubits, `m = |I|`
  terms, each `h_I` Hermitian acting non-identity on at most two qubits
  (`|I| <= 2`), of unit norm `||h_I|| <= 1`, with all terms pairwise
  `eps`-almost commuting for `0 < eps <= 1`:
  `||[h_I, h_J]|| <= eps` for all `I, J`.
  Output: in classical deterministic time `O(m)` (and poly in the bit
  complexity of each term), a description of `Hhat = sum_{I in I} hhat_I` such
  that
  - `Hhat` is 2-local (locality preserved),
  - `Hhat` is a qubit Hamiltonian (local dimension preserved),
  - `[hhat_I, hhat_J] = 0` for all `I, J` (EXACT commutation, eq:exact-commutation),
  - `||hhat_I - h_I|| <= 216 eps^(1/6)` for all `I` (eq:overall-rounding-term-error),
  - `||Hhat - H|| <= 216 m eps^(1/6)` (eq:rounding-error).
  Convention (L1629): WLOG every term is written formally 2-local
  (`H = sum_{(i,j) in E} h_{i,j}`); terms with locality < 2 are padded with
  identity. Index order is irrelevant: `h_{i,j} = h_{j,i}`.

- **Proof:** L1628-L1801, inline. Six-stage constructive algorithm plus a
  per-term constant chase.
  1. **Bookkeeping init (L1633-1637):** sets `T_2 <- all terms`,
     `T_1 = T_0 = empty`; `eps_2 := eps`.
  2. **Snap 2-local terms (L1638-1645):** `eta_2 := eps_2^(1/3)`. For each
     `h_{i,j} in T_2`: if `(i,eta_2)`-gapped AND `(j,eta_2)`-gapped, move to
     `H^snp_2` unchanged; else pick the non-gapped qubit (WLOG `j`) and snap it
     to 1-local `h'_{i,j} = g_i (x) I_j` via `thm:snapping-2-local-hamiltonian-term`
     with `||h'_{i,j} - h_{i,j}|| <= 4 eta_2`; place in `T_1`.
  3. **Snap 1-local terms (L1646-1653):** `eta_1 := sqrt(eps_2 + 16 eta_2)`.
     For each `h'_{i,j} in T_1`: if `(i,eta_1)`-gapped, move to `H^snp_1`;
     else snap to a multiple of identity `h''_{i,j} := cI`, place in `T_0`,
     incurring extra `<= 4 eta_1`.
  4. **Finalize (L1654-1658):** move `T_0` to `H^snp_0`;
     `H^snp = H^snp_2 + H^snp_1 + H^snp_0`.
  5. **Budget table (L1660-1700):** gap (H^snp_2 both-gapped at eta_2; H^snp_1
     gapped at eta_1; H^snp_0 prop. to I); rounding error per term
     (0 for H^snp_2, `<= 4 eta_2` for H^snp_1, `<= 4 eta_2 + 4 eta_1` for
     H^snp_0); commutativity error `eps_2 = eps` among H^snp_2 terms,
     `eps_1 := eps + 16 eta_2` among H^snp_1 terms (derived via
     `lem:transitivity-of-almost-commutatitivty` twice, L1683-1688) and
     between H^snp_2 and H^snp_1 terms (`<= eps + 8 eta_2 <= eps_1`, L1692-1697).
  6. **Pivot selection (L1701-1773):** for each qubit `i`, assign a 1-qubit
     pivot `R_i`. Case 1 (`<= 1` term on `i`): `R_i = I`, `kappa_i = 0`,
     `zeta_i = 1`. Case 2a (some 1-local term on `i`): `R_i = g_i` from that
     term, `kappa_i = eps_1`, `zeta_i = eta_1`. Case 2b (all terms on `i`
     are 2-local): pick a 2-local term `h^snp_{i,k}`, set `R_i = B_i^{beta*}`
     an A-component with gap `>= eta_2`; `kappa_i = 24 eps_2/eta_2`,
     `zeta_i = eta_2`. The `kappa_i` bound in 2b uses `thm:comm-propagates-down`
     (gives `||[A_i^a, R_i]|| <= eps_2` => `||[h, R_i (x) I]|| <= 4 eps_2`) for
     `j != k`, and `lem:transitivity-almost` through a gapped pivot `A_i^{a*}`
     for `j = k` (gives `6 eps_2/eta_2` per component, `* 4 = 24 eps_2/eta_2`).
     Three claimed properties: (1) `||[h^snp_{i,j}, R_i (x) I_j]|| <= kappa_i`;
     (2) `R_i = I` or `Delta(R_i) >= zeta_i`; (3)
     `kappa_i/zeta_i <= max{eps_1/eta_1, 24 eps_2/eta_2^2}`.
  7. **Pinch everything (L1774-1785):** `Hhat = P(H^snp)`, pinching each qubit
     `i` by `R_i`. By `lemma:double-extra-cheese`, `Hhat` is commuting and
     `||hhat_{i,j} - h^snp_{i,j}|| <= 4 max{kappa_i/zeta_i + kappa_j/zeta_j}
     <= 8 max{eps_1/eta_1, 24 eps_2/eta_2^2} <= 192 eps^(1/6)`.
  8. **Constant chase (L1788-1798):** total per-term distance
     `||hhat_{i,j} - h_{i,j}|| <= 192 eps^(1/6) + 4 eta_2 + 4 eta_1
     <= 192 eps^(1/6) + 4 eps^(1/3) + 20 eps^(1/6) <= 216 eps^(1/6)`; global
     bound by triangle inequality `m` times.

- **Algorithmic realization:** Already fully constructive and deterministic,
  O(m) time. Inputs -> outputs:
  - For each term, the per-subsystem gap test is a 2x2 Hermitian
    eigendecomposition of each Pauli component `A_s^a = (1/2) Tr_r[(I (x) sigma^a) h_{s,r}]`
    (partial trace) and a spectral-gap computation `Delta = |lambda1 - lambda2|`,
    compared against `eta_2` (then `eta_1`).
  - **Snap** = replace each non-gapped component `A_s^a` by `lambda_max(A_s^a) I`
    (`def:snapping-operator`); reduces a 2-local term to 1-local (or 1-local to
    0-local).
  - **Pivot R_i**: identity (case 1), the surviving 1-local tensor factor
    (case 2a), or any gapped (`Delta >= eta_2`) Pauli A-component of a 2-local
    term (case 2b) — a finite search over `alpha in {0,1,2,3}`.
  - **Pinch** `P_{R_i}(X) = Pi X Pi + (I-Pi) X (I-Pi)` with `Pi` the eigenspace
    projector of `R_i` (`def:pinching-operator`); applied per qubit to the
    Pauli components.
  Numerical primitives: 2x2/4x4 Hermitian eigendecomposition, spectral gap,
  partial trace (Pauli coefficient extraction), projector construction. NOT
  external — this is the algorithm we implement. (The only external citation in
  this proof is Watrous Thm 6.12 for "pinching is contractive", inside
  double-extra-cheese.)

- **Bound / correctness spec:** A test asserts, after running the algorithm:
  (a) `[hhat_I, hhat_J] == 0` to numerical tolerance for ALL pairs (exact
  commutation — the central guarantee); (b) `||hhat_I - h_I|| <= 216 eps^(1/6)`
  for every term; (c) `||Hhat - H|| <= 216 m eps^(1/6)`; (d) `Hhat` is 2-local
  and qubit. The empirical per-term constant should not exceed 216; the
  dominating arm `8 * 24 eps^(1/3) = 192 eps^(1/3) <= 192 eps^(1/6)` is tight at
  `eps = 1` (ratio 1.000 verified numerically; total ratio 0.984 at eps=1).

- **Cross-check / oracle:** `eps = 0` reduction: every term already commutes,
  so every term is `(i,eta)`-gapped or already a multiple of identity in the
  relevant sense; the algorithm should leave commuting terms essentially
  unchanged and output exactly commuting terms with zero rounding (the `4 eta_2`
  / `4 eta_1` snapping errors only fire on genuinely degenerate components).
  The strongest end-to-end oracle is the worked triangle example at L748 with
  explicit `hhat_{ij}` given at L905-909 (Section 1 roadmap): run the full
  pipeline and match the published rounded terms. The post-rounding
  `[hhat_I, hhat_J] = 0` check is decisive and binary.

- **Numerical precision notes:** The gapped/degenerate decision is a thresholded
  comparison `Delta(A_s^a) >= eta_2` (then `>= eta_1`). Right at `Delta ~ eta`,
  finite precision can flip the branch (gap vs snap). The error bound is robust
  to the branch taken because both arms are individually bounded (snap incurs
  `<= 4 eta`; pinch through a gapped pivot incurs `<= kappa/zeta`), but the
  *which-branch* decision affects locality bookkeeping (T_2/T_1/T_0) and pivot
  selection. lambda_max ties in snapping (`def:snapping-operator` picks the
  largest eigenvalue) are well-defined for Hermitian 2x2. Near-zero gap of the
  chosen pivot `R_i` would make pinching ill-conditioned, but case 2b
  explicitly requires `Delta(R_i) >= eta_2 > 0`, and case 2a requires
  `Delta(R_i) >= eta_1 > 0`, so the divisor in `thm:pinch` is bounded away from
  zero by construction.

- **Depends on:**
  `thm:snapping-2-local-hamiltonian-term @1570` (snap 2->1 local, `<= 4 eta`),
  `lem:transitivity-of-almost-commutatitivty @999` (triangle bound, used L1683-1688
  and L1692-1697),
  `thm:comm-propagates-down @1534` (component commutator bound, used L1747-1749
  and L1761-1764),
  `lem:transitivity-almost @1406` (gapped-pivot almost-transitivity, used
  L1768-1771, the `6 eps_2/eta_2` step),
  `lemma:double-extra-cheese @1803` (final pinch: commutativity + `4(kappa/eta)`
  rounding, used L1776),
  `def:gapped-pauli-decomp @1470` (the `(i,eta)`-gapped predicate),
  `def:snapping-operator @1319`, `def:pinching-operator @1207`.
  (Verified each edge against the cited line in the proof text.)

- **Used by:**
  `thm:aclh-to-clh-reduction @1881` (applies the `216 m eps^(1/6)` operator-norm
  bound with `fact:weyl-corollary`, L1885),
  `corollary:NP-Containment @1896`,
  the Gibbs-sampling reduction `thm:gibbs-reduction @1935`,
  and the Hamiltonian-simulation sketch `sketch:ham-sim @1975` (all in Section 6).

- **Risks / subtleties / suspected typos:**
  - **L1690-1691: `H_1` vs `H^snp_1`.** Three uses of bare `H_1` ("Any term in
    `H^snp_2` `eps_1`-commutes with any term in `H_1`"; "terms in `H_1` are
    1-local"; "`h^snp_{i,k} in H_1`") should be `H^snp_1`. Flagged in CLAUDE.md;
    confirmed in the .tex. Notation slip, not a math error.
  - **L1735 `kappa_i = 24 eps_2/eta_2` (case 2b) vs L1719/L1777 `24 eps_2/eta_2^2`.**
    NOT a typo and easy to misread: `kappa_i = 24 eps_2/eta_2`, `zeta_i = eta_2`,
    so the *ratio* `kappa_i/zeta_i = 24 eps_2/eta_2^2`. Property 3 (L1719) and
    the final pinch bound (L1777) are ratios; the case-2b assignment (L1735) is
    `kappa_i` alone. Verified consistent.
  - **L1651: `||h''_i - h'_i|| <= 4 eta_1` uses single-index subscripts** (`_i`)
    where the surrounding text uses `_{i,j}`. Cosmetic.
  - **Side condition `eta_2 <= 6` (L1755):** used to claim `4 eps_2 <= 24 eps_2/eta_2`.
    Since `eta_2 = eps^(1/3)` and `eps <= 1`, `eta_2 <= 1 <= 6` ALWAYS. Robust.
  - **Side condition `eps_2 <= eta_2` (L1772):** required so `lem:transitivity-almost`
    applies with `xi >= eps > 0`. Since `eps_2 = eps`, `eta_2 = eps^(1/3)`, and
    `eps <= eps^(1/3)` iff `eps <= 1`, this ALWAYS holds. Robust.
  - **Constant chase verified numerically** over `eps in {1, 0.5, ..., 1e-12}`:
    `eta_1 <= 5 eps^(1/6)` (max ratio 0.825 at eps=1); `8 max{eps_1/eta_1,
    24 eps_2/eta_2^2} <= 192 eps^(1/6)` (the 2-local arm `192 eps^(1/3)`
    dominates, tight at eps=1); total `<= 216 eps^(1/6)` (max ratio 0.984 at
    eps=1). The `192` arises as `8 * 24 = 192` and survives because
    `eps^(1/3) <= eps^(1/6)`; the `216 = 192 + 4 + 20` where `4 eta_2 <= 4 eps^(1/6)`
    (since `eta_2 = eps^(1/3) <= eps^(1/6)`) and `4 eta_1 <= 20 eps^(1/6)`.
  - **L1706 "athat" typo** ("By the assumption athat") — cosmetic.

---

### lemma:double-extra-cheese — Lemma "The multi-qubit pinching lemma" (statement L1803-L1817, proof L1818-L1875 inline)

- **Statement (faithful):**
  Let `H = sum_{(i,j) in E} h_{ij}` be a 2-local Hamiltonian. For each
  `i in [n]`, let `P_i` be either the identity superoperator or the pinching
  superoperator for some 1-local operator `R_i` on qubit `i`. Suppose: for each
  `i` where `P_i` is not identity, `Delta(R_i) >= eta_i`, and for all `j`,
  `||[R_i (x) I_j, h_{i,j}]|| <= kappa_i` (parameters `eta_i, kappa_i`). Then
  the 2-local Hamiltonian
  `H' = sum_{(i,j) in E} (P_i (x) P_j (x) id_{[n]\{i,j}})(h_{i,j})`
  satisfies:
  1. For all `i` with `P_i != identity`, all terms `h'_{i,j}` touching qubit `i`
     commute with each other and with `R_i`.
  2. For all `(i,j) in E`: `||h'_{i,j} - h_{i,j}|| <= 4(kappa_i/eta_i + kappa_j/eta_j)`
     (eq:cheese-rounding-error).

- **Proof:** L1818-L1875, inline. Two parts.
  - **Commutativity (L1821-1835):** Only terms overlapping on exactly one qubit
    matter (convention: one term per pair `(i,j)`). For three distinct indices
    `{i,j,k}` with terms `h_{i,j} = sum_a sigma_i^a (x) A_j^a` and
    `h_{j,k} = sum_b B_j^b (x) sigma_k^b` (decomp by
    `algebra-fact-pauli-decomposition`):
    `[h'_{i,j}, h'_{j,k}] = sum_{a,b} P_i(sigma_i^a) (x) [P_j(A_j^a), P_j(B_j^b)] (x) P_k(sigma_k^b) = 0`,
    because by `thm:pinch` each `P_j(A_j^a)` and `P_j(B_j^b)` commutes with
    `R_j`, and `R_j` is gapped (`Delta(R_j) >= eta_j > 0`), so by
    `lem:transitivity` the two pinched components commute with each other. The
    same calculation shows `h'_{i,j}` commutes with `R_i`.
  - **Rounding error (L1837-1873):** First, hypothesis
    `||[h_{i,j}, R_i (x) I_j]|| <= kappa_i` and `thm:comm-propagates-down` give
    `||[A_i^a, R_i]|| <= kappa_i` for each component (eq:R-commutator, L1843).
    Then if `P_i != identity`:
    `||P_i(h_{i,j}) - h_{i,j}|| = ||sum_a (P_i(A_i^a) - A_i^a) (x) sigma_j^a||
    <= sum_a ||P_i(A_i^a) - A_i^a|| <= (1/Delta(R_i)) sum_a ||[A_i^a, R_i]||
    <= 4 kappa_i/Delta(R_i) <= 4 kappa_i/eta_i`,
    using `thm:pinch` (exact equality `||A - P(A)|| = ||[A,R]||/Delta(R)`) and
    eq:R-commutator. If `P_j` also not identity, the symmetric bound
    `||(P_i (x) P_j)(h_{i,j}) - P_i(h_{i,j})|| <= 4 kappa_j/eta_j` follows
    (using `||P_i(sigma_i^a)|| <= ||sigma_i^a|| = 1` since pinching is positive,
    unital, hence contractive — Watrous Thm 6.12, external). Triangle inequality
    gives the `4(kappa_i/eta_i + kappa_j/eta_j)` total.

- **Algorithmic realization:** This lemma is the correctness certificate for the
  global pinch step of the main theorem; the construction is the per-qubit pinch
  itself. Inputs: `H^snp`, per-qubit pivots `{R_i}` with gaps `{zeta_i = eta_i}`
  and commutator bounds `{kappa_i}`. Output: `H' = Hhat`. Primitives: for each
  term and each shared qubit, partial-trace to get Pauli components
  `A_j^a = (1/2) Tr_*[...]`, pinch each by the projector of `R_j`
  (`Pi X Pi + (I-Pi) X (I-Pi)`), recombine. Already constructive. The only
  external dependency invoked is Watrous Thm 6.12 (pinching is contractive in
  operator norm) — a standard fact about positive unital maps; mark external but
  trivially re-derivable for 2x2 pinching.

- **Bound / correctness spec:** A test asserts: (1) for every pair of pinched
  terms sharing a qubit `j` whose `P_j` is nontrivial, `[h'_{i,j}, h'_{j,k}] = 0`
  to tolerance, AND each `h'_{i,j}` commutes with `R_i`; (2)
  `||h'_{i,j} - h_{i,j}|| <= 4(kappa_i/eta_i + kappa_j/eta_j)` for every edge.
  When `kappa_i = 0` (identity pivot, or already-commuting component) the
  rounding error contribution from qubit `i` is exactly 0.

- **Cross-check / oracle:** `thm:pinch` is an EXACT equality, so the rounding
  bound's per-qubit term `||P_i(A_i^a) - A_i^a|| = ||[A_i^a, R_i]||/Delta(R_i)`
  can be checked equality-exactly per component before the `4 kappa_i/eta_i`
  worst-casing. Idempotency: pinching by `R_i` twice equals pinching once
  (`P_{R_i}^2 = P_{R_i}`), a round-trip oracle. The commutativity claim is a
  binary post-condition: `[h'_{i,j}, h'_{j,k}] == 0`.

- **Depends on:**
  `algebra-fact-pauli-decomposition @1437` (the `h = sum sigma (x) A` decomp,
  L1822-1825),
  `thm:pinch @1221` (pinched components commute with `R_j`; exact rounding
  equality, L1835 and L1853),
  `lem:transitivity @1373` (gapped pivot => pinched components commute, L1835),
  `thm:comm-propagates-down @1534` (hypothesis commutator => component
  commutator `||[A_i^a, R_i]|| <= kappa_i`, L1841),
  Watrous 2018 Thm 6.12 (pinching contractive, external, L1867).
  (Verified each edge against the cited line.)

- **Used by:** `thm:transforming-hamiltonian @1601` (final pinch step, L1776).

- **Risks / subtleties / suspected typos:**
  - **L1873: wrong cross-reference.** "This proves `\Cref{eq:rounding-error}`"
    points to the MAIN theorem's *global* bound `216 m eps^(1/6)` (eq at L1623).
    The equation actually proved here is the lemma's per-term bound
    `eq:cheese-rounding-error` (L1815). Mislabeled `\Cref`.
  - **L1865: `Delta(R_j) >= eta` (bare `eta`)** should be `eta_j`. Minor.
  - **L1804 `eta_i` vs main-theorem `zeta_i`.** The lemma's per-qubit gap
    parameter is named `eta_i`; the main theorem invokes it with `zeta_i`
    (`zeta_i = eta_1` in case 2a, `eta_2` in case 2b, `1` in case 1). So
    "eta_i" in the lemma binds to "zeta_i" at the call site (L1776-1777). Not an
    error but a symbol rebinding to track when implementing.
  - **L1833 "by Commutator Properties"** is informal shorthand for the tensor
    expansion of a commutator across the three factors; the middle factor
    vanishes, the others are irrelevant. Fine, but the cited justification
    "by Commutator Properties" is not a labelled result.
  - **L1810 footnote convention** ("absorb all terms acting on a pair `i,j` into
    a single term") is load-bearing: the commutativity argument relies on at
    most one term per pair, so that overlaps are always single-qubit. Must be
    enforced in the implementation's normalization step.

---

## Dependencies OUT / Dependencies INTO this region

- **OUT** (results here used by later shards / Section 6):
  - `thm:transforming-hamiltonian @1601` -> `thm:aclh-to-clh-reduction @1881`
    (operator-norm bound `216 m eps^(1/6)` + `fact:weyl-corollary`, at L1885).
  - `thm:transforming-hamiltonian @1601` -> `corollary:NP-Containment @1896`
    (NP containment when `gamma - 432 eps^(1/6) >= 1/poly`).
  - `thm:transforming-hamiltonian @1601` -> `thm:gibbs-reduction @1935`
    (Gibbs-sampling reduction via `prop:continuity`).
  - `thm:transforming-hamiltonian @1601` -> `sketch:ham-sim @1975` and
    `lem:com-ham-fast @1959` (simulation of the commuting output).
  - `lemma:double-extra-cheese @1803` is used only inside this shard (by
    `thm:transforming-hamiltonian`).

- **INTO** (results from earlier shards / external cited here):
  - `lem:transitivity-of-almost-commutatitivty @999` (Shard B/Preliminaries).
  - `thm:snapping-2-local-hamiltonian-term @1570`, `thm:comm-propagates-down @1534`,
    `algebra-fact-pauli-decomposition @1437`, `def:gapped-pauli-decomp @1470`,
    `lem:opnorm-orthog-components @1483` (Shard D / Local-to-Global).
  - `thm:pinch @1221`, `def:pinching-operator @1207`, `def:snapping-operator @1319`,
    `lemma:snapping-hermitian-qubit-hermitian-operator @1326`,
    `lem:transitivity @1373`, `lem:transitivity-almost @1406`
    (Shard C / Commutativity in qubit world).
  - EXTERNAL: Watrous 2018 Thm 6.12 (positive unital maps are operator-norm
    contractive), cited at L1867 inside `lemma:double-extra-cheese`. Relied upon,
    not reproven.

## Open questions / escalations
1. The `\Cref{eq:rounding-error}` at L1873 is a confirmed wrong cross-reference
   (should be `eq:cheese-rounding-error`, L1815). Append to FINDINGS; does not
   affect the math, but a verbatim-equation source comment should cite the
   correct equation label.
2. The bare-`H_1` notation slip at L1690-1691 (should be `H^snp_1`) is already
   flagged in CLAUDE.md; confirmed against the .tex. Worth a FINDINGS entry with
   the exact lines so the implementation bookkeeping uses `H^snp_1` consistently.
3. Whether to certify the two side-conditions (`eta_2 <= 6`, `eps_2 <= eta_2`)
   as run-time asserts: both follow from `0 < eps <= 1` and the parameter
   settings `eta_2 = eps^(1/3)`, so they are always satisfied, but asserting
   them loudly guards against a future caller passing `eps > 1`.
4. Registry line for `lemma:double-extra-cheese` reads "rounding error
   `4(kappa_i/eta_i + kappa_j/eta_j)`" — matches the .tex (eq:cheese-rounding-error,
   L1815). No registry conflict found for this region's labels/line numbers.
