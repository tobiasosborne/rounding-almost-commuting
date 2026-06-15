# Shard B — Preliminaries (L966-L1192)

## Scope
Section 2 ("Preliminaries", `main.tex:966-1192`). Establishes the notation
(operator norm throughout, spectral decomposition of `2x2` Hermitians, spectral
gap `Delta(A)=|lambda_1-lambda_2|`, commutator, eps-almost-commutation) and the
elementary facts the rounding argument leans on: the commutator perturbation
inequality (`lem:transitivity-of-almost-commutatitivty`), simultaneous
diagonalization of commuting Hermitians (`fact:sim-diag`), Weyl's inequality and
its min-eigenvalue corollary (`lem:spectral-stab`, `fact:weyl-corollary`), the
partial-trace operator-norm bound (`fact:op-norm-ptrace`, proved inline), and the
Pauli trace-orthogonality / basis-expansion facts (`fact:pauli-properties`). It
then defines the problems (`defn:k-LH`, CLH, ACLH), the promise complexity
classes (NP, QMA, Completeness), and records two baseline theorems: the KKR
QMA-completeness of `2`-LH for `gamma=O(m^{-c})` (cited, with an inline
gap-amplification argument) and Bravyi-Vyalyi CLH in NP (`thm:clh-in-np`, cited).
No deferred proofs originate here. Almost everything in this region is a leaf the
later shards (C, D, E, F) consume; in particular `lem:transitivity-of-almost-...`,
`fact:sim-diag`, `fact:weyl-corollary`, `fact:op-norm-ptrace`,
`fact:pauli-properties`, and the three problem definitions are load-bearing
downstream.

---

## Results

### lem:transitivity-of-almost-commutatitivty — Fact "commutator perturbation inequality" (statement L999-L1004, proof L1006-L1019 inline)
- **Statement (faithful):** For arbitrary `A,B,C in C^{dxd}` (no Hermiticity
  required),
  `|| [A,C] || <= 2 * ||A-B|| * ||C|| + || [B,C] ||`.
- **Proof:** L1006-L1019, inline. (1) Commutator bilinearity:
  `[A,C] = [A-B,C] + [B,C]`. (2) Triangle inequality on the operator norm.
  (3) Write `[A-B,C] = (A-B)C - C(A-B)`, triangle-split into two terms.
  (4) Sub-multiplicativity `||(A-B)C|| <= ||A-B|| ||C||` on each, giving the
  factor `2`. No external citation.
- **Algorithmic realization:** Pure inequality, nothing to construct. As a test
  oracle it reduces to three matrix multiplies and three operator-norm
  evaluations (largest singular value). Inputs: matrices `A,B,C`. Output:
  assertion that LHS <= RHS. Already constructive; not external.
- **Bound / correctness spec:** Assert
  `||A C - C A|| <= 2*||A-B||*||C|| + ||B C - C B||` for random and adversarial
  `A,B,C` (Hermitian and general). The factor `2` is the tight constant from the
  two-term split; test should confirm it is not improvable to `1` (use `B=0`,
  `A,C` anti-commuting Paulis: `||[A,C]|| = 2`, RHS `= 2||A|| ||C|| = 2`).
- **Cross-check / oracle:** `B=A` gives `||[A,C]|| <= ||[A,C]||` (equality, the
  trivial fixpoint). `B=0` gives `||[A,C]|| <= 2||A|| ||C||`, the standard
  commutator bound. eps=0 reduction: if `[B,C]=0` and `A=B`, LHS is exactly `0`.
- **Numerical precision notes:** None special; operator norm of a `2x2`/`4x4` is
  the top singular value, well-conditioned. The constant `2` is exact, not
  precision-sensitive.
- **Depends on:** triangle inequality + sub-multiplicativity of the operator norm
  (stated L974, no label).
- **Used by:** `lem:transitivity-almost` @1416, @1418 (twice in its proof);
  `thm:transforming-hamiltonian` proof @1684, @1686, @1694 (1-local term commutator
  bookkeeping). Declared `restatable` (`TransitivityLeadingFact`) so it can be
  restated later, though I found no later `\TransitivityLeadingFact` invocation in
  the body.
- **Risks / subtleties / suspected typos:** TYPO in L1002 and L1017: the closing
  norm is written `\| [B,C]||` (mismatched delimiters: opening `\|`, closing
  `||`) — renders as `|| [B,C]||` but the LaTeX is malformed/asymmetric. Cosmetic,
  the intended quantity is `||[B,C]||`. Worth logging.

### fact:sim-diag — Fact "simultaneous diagonalization of commuting 2x2 Hermitians" (statement L1022-L1028, no proof — standard)
- **Statement (faithful):** Let `A,B in Herm(C^2)` exactly commute. Then there is
  a single pair of common eigenspace projectors `Pi, (I-Pi)` and reals
  `a_1,a_2,b_1,b_2` with `A = a_1 Pi + a_2 (I-Pi)` and `B = b_1 Pi + b_2 (I-Pi)`.
- **Proof:** None given; standard linear algebra (commuting normal operators share
  an eigenbasis). Stated for `C^2` (the qubit case used everywhere).
- **Algorithmic realization:** Diagonalize one of the two operators (the gapped
  one) to get `Pi`; if `Delta>0` the eigenbasis is unique and `B` is diagonal in
  it. Numerical primitive: `2x2` Hermitian eigendecomposition. Inputs: commuting
  `A,B`. Output: shared `Pi`, eigenvalue pairs. External as a *mathematical* fact
  (no novel content) but trivially implementable; not a cited black box.
- **Bound / correctness spec:** Invariant: with the `Pi` from `A`'s
  eigendecomposition (when `Delta(A)>0`), `||B - (b_1 Pi + b_2 (I-Pi))|| = 0` and
  `Pi B Pi = b_1 Pi`, `(I-Pi) B (I-Pi) = b_2 (I-Pi)`, off-diagonal blocks zero.
- **Cross-check / oracle:** Equivalent to: the pinch of `B` by `A` equals `B`
  itself when `[A,B]=0` (connects to `thm:pinch` exact equality, where
  `||B - P_A(B)|| = ||[B,A]||/Delta(A) = 0`). Decisive oracle.
- **Numerical precision notes:** The "unique common basis" requires a NONZERO gap
  on the operator used to fix `Pi`; if both `A` and `B` are near-degenerate the
  common basis is ambiguous. This is exactly the qubit-only caveat that the
  footnote at L1381 (in `lem:transitivity` proof) leans on: `Delta(B)>0` is
  required, else two non-commuting matrices give a counterexample.
- **Depends on:** none (standard).
- **Used by:** `lem:transitivity` proof @1381 (diagonalize `A,B,C` in the unique
  basis `{Pi, Pi^perp}` fixed by the gapped pivot `B`).
- **Risks / subtleties / suspected typos:** "respectfully" L1027 should be
  "respectively" (recurs at L1038, L1056). Statement is restricted to `C^2`;
  do not over-generalize the *uniqueness* claim to higher dimensions.

### lem:spectral-stab — Lemma "Weyl's inequality" (statement L1033-L1039, cited L1031 to Tao)
- **Statement (faithful):** For `A,B in Herm(C^d)` and all `i in [d]`,
  `|lambda_i(A+B) - lambda_i(A)| <= ||B||`, with `lambda_i` the i-th eigenvalue.
- **Proof:** None; cited as Weyl's inequality, `\cite{tao2010eigenvalues}`
  (L1031). EXTERNAL.
- **Algorithmic realization:** EXTERNAL cited result. We rely on it; we do NOT
  reprove it. (In a test it is the ground-truth statement against which our
  eigenvalue-perturbation observations are checked, but it is the spec, not code.)
- **Bound / correctness spec:** For random Hermitian `A` and perturbation `B`:
  `max_i |lambda_i(A+B) - lambda_i(A)| <= ||B||` (eigenvalues sorted the same way
  on both sides).
- **Cross-check / oracle:** `B=0` gives equality `lambda_i(A)=lambda_i(A)`.
  Numerically verify on random `2x2` and `4x4` Hermitian pairs that sorted-eigenvalue
  drift never exceeds the operator norm of the perturbation.
- **Numerical precision notes:** Eigenvalue sorting must be consistent across `A`
  and `A+B`; for nearly-degenerate spectra the index matching is the only subtle
  point. External, so we do not certify the inequality itself, only consume it.
- **Depends on:** Weyl, external (`tao2010eigenvalues`).
- **Used by:** `fact:weyl-corollary` @1042 (direct corollary), and through it
  `thm:aclh-to-clh-reduction` @1885.
- **Risks / subtleties / suspected typos:** "respectfully" L1038. Marked EXTERNAL.

### fact:weyl-corollary — Fact "min-eigenvalue stability" (statement L1042-L1044, proof = corollary of Weyl)
- **Statement (faithful):** For `A,B in Herm(C^d)` and `eps >= 0`,
  `||A-B|| <= eps  implies  |lambda_min(A) - lambda_min(B)| <= eps`.
- **Proof:** Direct consequence of `lem:spectral-stab` (stated L1041). Apply Weyl
  with perturbation `B-A`: `|lambda_min(A + (B-A)) - lambda_min(A)| <= ||B-A||
  <= eps`. Inline (one line), built on the EXTERNAL Weyl lemma.
- **Algorithmic realization:** Pure inequality / spec. Numerical primitive:
  smallest eigenvalue of two `dxd` Hermitians (here used at the GLOBAL Hamiltonian
  level `H`, `H'`, so `d=2^n`; only invoked as the analytic bound, not computed in
  the rounding algorithm). Not implemented; consumed as a bound. Mark the Weyl
  dependence EXTERNAL.
- **Bound / correctness spec:** Assert `|lambda_min(A) - lambda_min(B)| <= ||A-B||`
  for random Hermitian pairs.
- **Cross-check / oracle:** `A=B` gives `0 <= 0`. eps=0 forces `A=B` hence equal
  spectra. Used to turn the per-Hamiltonian operator-norm error
  `||H'-H|| <= 216 m eps^{1/6}` into the energy-shift bound
  `|lambda_min(H')-lambda_min(H)| <= 216 m eps^{1/6}` (L1885-L1886).
- **Numerical precision notes:** Inherits Weyl's index-matching subtlety;
  `lambda_min` is the lowest sorted eigenvalue, unambiguous.
- **Depends on:** `lem:spectral-stab` @1041 (Weyl, EXTERNAL).
- **Used by:** `thm:aclh-to-clh-reduction` proof @1885 (the only consumer; turns
  the rounding-theorem norm bound into a ground-energy promise-gap shift).
- **Risks / subtleties / suspected typos:** none beyond inherited Weyl notes.

### fact:op-norm-ptrace — Fact "partial-trace lower-bounds operator norm" (statement L1055-L1060, proof L1062-L1074 inline)
- **Statement (faithful):** For a bipartite Hilbert space
  `H_{1,2} = H_1 (x) H_2` with `dim H_1 = d_1`, `dim H_2 = d_2`,
  `||rho_{1,2}|| >= (1/d_2) || Tr_2(rho_{1,2}) ||` for all
  `rho_{1,2} in D(H_{1,2})`.
- **Proof:** L1062-L1074, inline. (1) Variational characterization
  `||rho_{1,2}|| = max_{tau in D} Tr(rho_{1,2} tau)`. (2) Restrict the max to
  product states `tau = sigma_1 (x) (I_2/d_2)`, which only lowers the value.
  (3) Partial-trace adjoint identity
  `Tr(rho_{12} (sigma_1 (x) I_2)) = Tr(Tr_2(rho_{12}) sigma_1)` (named L1072).
  (4) Pull out `1/d_2`; the inner max over `sigma_1` is `||Tr_2(rho_{12})||`.
- **Algorithmic realization:** Inequality / spec; test reduces to a partial trace
  `Tr_2` (sum over the second subsystem's diagonal blocks) and two operator-norm
  evaluations. Numerical primitive: partial trace + top singular value. Inputs:
  density operator `rho_{12}`. Output: assertion. Constructive; not external.
- **Bound / correctness spec:** Assert `||rho_{12}|| * d_2 >= ||Tr_2 rho_{12}||`
  for random density matrices on `C^{d_1} (x) C^{d_2}`.
- **Cross-check / oracle:** Product state `rho = rho_1 (x) (I_2/d_2)` gives
  `Tr_2 rho = rho_1` and `||rho|| = ||rho_1||/d_2`, i.e. equality — the bound is
  TIGHT, the cleanest oracle. For `d_2=1` it is `||rho_1|| >= ||rho_1||`.
- **Numerical precision notes:** The proof's variational max is over density
  matrices; the statement is exact. In its downstream use (L1514, in
  `thm:comm-propagates-down` proof) it is applied to a NON-state operator (a
  commutator / Pauli component), relying on the same operator-norm vs partial-trace
  inequality which actually holds for general Hermitians — see Risks.
- **Depends on:** variational operator-norm characterization; partial-trace
  adjoint identity (both standard).
- **Used by:** `thm:comm-propagates-down` proof @1514 ("By Fact~op-norm-ptrace").
- **Risks / subtleties / suspected typos:** The fact is STATED for
  `rho_{12} in D(H_{1,2})` (density matrices), but the L1514 application uses it on
  a general (non-normalized, possibly non-PSD) operator. The inequality
  `||M|| >= (1/d_2)||Tr_2 M||` does hold for all matrices via the same variational
  argument over the unit-norm ball, so the conclusion survives, but the stated
  hypothesis `rho in D` is narrower than what is consumed. Worth flagging — the
  test should certify the GENERAL-operator version, since that is what is used.

### Pauli matrices (definition) — block (L1078-L1082, no label)
- **Statement (faithful):** The four `2x2` Paulis
  `sigma^{(0)}=I, sigma^{(1)}=X, sigma^{(2)}=Y, sigma^{(3)}=Z` (explicit entries
  L1080-L1081); all Hermitian ("observables").
- **Proof:** definitional.
- **Algorithmic realization:** Hard-coded `2x2` constants. The Pauli coefficient
  extraction used throughout shard D is `A^{(alpha)} = (1/2) Tr[sigma^{(alpha)} A]`
  (single-qubit) and the local two-qubit version
  `A_s^{(alpha)} = (1/2) Tr_r[(I (x) sigma_r^{(alpha)}) h_{s,r}]` (see L1450-L1454).
- **Bound / correctness spec:** Hermiticity, `sigma^a sigma^a = I`,
  `Tr[sigma^a] = 2 delta_{a,0}`.
- **Cross-check / oracle:** `(sigma^{(alpha)})^2 = I` for all alpha; trace
  orthogonality below.
- **Numerical precision notes:** Exact integer/`i` entries; no precision issue.
- **Depends on:** none.
- **Used by:** `fact:pauli-properties`, `algebra-fact-pauli-decomposition` @1437.

### fact:pauli-properties — Fact "Pauli trace-orthogonality + basis expansion" (statement L1084-L1094, standard)
- **Statement (faithful):**
  `Tr[sigma^{(0)}] = 2`; `Tr[sigma^{(alpha)}] = 0` for `alpha=1,2,3`;
  `Tr[sigma^{(alpha)} sigma^{(beta)}] = 2 delta_{alpha,beta}` for all
  `alpha,beta in {0,1,2,3}`. The Paulis form an orthogonal basis of `C^{2x2}`
  under the Hilbert-Schmidt inner product, and any `A in C^{2x2}` expands as
  `A = sum_{alpha=0}^3 Tr[sigma^{(alpha)} A] sigma^{(alpha)}` (as printed L1092).
- **Proof:** None; standard. Stated as a fact.
- **Algorithmic realization:** The expansion is the data layout for the whole
  local-to-global framework. Numerical primitive: trace of a product
  `Tr[sigma^a A]` (4 scalars), then reassemble. Constructive; not external.
- **Bound / correctness spec:** Round-trip / idempotency: decompose `A` into Pauli
  coefficients then reconstruct, recover `A` exactly. Coefficients
  `c_alpha = (1/2) Tr[sigma^a A]` (see Risks: the printed formula drops the 1/2).
- **Cross-check / oracle:** `A = sigma^{(beta)}` must give coefficient vector
  `e_beta` (the `1/2` correction makes this work: `(1/2)Tr[sigma^a sigma^b] =
  delta_{ab}`). This single test catches the missing-`1/2` typo.
- **Numerical precision notes:** Exact for the Paulis; for general `A` it is four
  trace evaluations, well-conditioned.
- **Depends on:** Pauli definitions L1078-L1082.
- **Used by:** `algebra-fact-pauli-decomposition` proof @1445, @1452;
  `thm:comm-propagates-down` proof @1561 (tensor Paulis form orthogonal
  observables); underpins the `A_s^{(alpha)}` extraction in shard D.
- **Risks / subtleties / suspected typos:** TYPO (load-bearing) at L1092. With the
  stated normalization `Tr[sigma^a sigma^b] = 2 delta_{ab}`, the correct expansion
  is `A = (1/2) sum_alpha Tr[sigma^{(alpha)} A] sigma^{(alpha)}`. The printed
  formula omits the factor `1/2` and is therefore off by `2x` (it reconstructs
  `2A`, not `A`). The proof of `algebra-fact-pauli-decomposition` (L1452-L1454)
  correctly uses `Tr_r[(I (x) sigma^a) h] = 2 A_s^{(alpha)}`, i.e. it implicitly
  carries the `1/2` when solving for the coefficient — confirming the L1092 print
  is the slip, not the downstream algebra. MUST implement
  `A^{(alpha)} = (1/2) Tr[sigma^a A]`.

### Binary Promise Problem (definition L1100-L1102, no label)
- **Statement (faithful):** `A = (A_YES, A_NO)` with
  `A_YES, A_NO subseteq {0,1}^*` and `A_YES cap A_NO = emptyset`.
- **Proof:** definitional.
- **Algorithmic realization:** Data-modeling contract; instances carry a
  YES/NO/neither tag. Not numerical.
- **Bound / correctness spec:** Invariant: YES and NO sets disjoint; "neither"
  (out-of-promise) inputs carry no obligation.
- **Depends on:** none. **Used by:** `defn:k-LH`, NP, QMA, Completeness defns.

### defn:k-LH — Definition "gamma-2-LH (2-local Hamiltonian problem)" (L1106-L1116)
- **Statement (faithful):** Promise problem with input `x=(H,a,b)` where
  (i) `H = sum_{(i,j) in E} h_{i,j}` on `n` qubits, `E subseteq [n]x[n]`,
  `|E| = m = poly(n)`, each `h_{i,j}` Hermitian with `||h_{i,j}|| <= 1`, entries
  in `poly(n)` bits, non-identity on at most the 2 qubits `i,j`;
  (ii) reals `a<b` in `poly(n)` bits; `Gamma = b-a` is the ABSOLUTE promise gap,
  `gamma = Gamma/m` the RELATIVE promise gap;
  (iii) YES: exists `|psi>` with `<psi|H|psi> <= a`;
  (iv) NO: for all `|psi>`, `<psi|H|psi> >= b`;
  (v) every instance is YES or NO.
- **Proof:** definitional.
- **Algorithmic realization:** Input schema for the rounding pipeline: a list of
  Hermitian `2x2`/`4x4` term matrices indexed by edges `E`, each with
  `||h_{i,j}|| <= 1`, plus thresholds `a,b`. The `||h||<=1` normalization and the
  `gamma = Gamma/m` relative gap are the contract the main theorem's error
  `216 m eps^{1/6}` must beat.
- **Bound / correctness spec:** Validate inputs: every term Hermitian,
  `||h_{i,j}|| <= 1`, supported on <= 2 qubits, `a<b`, `gamma = (b-a)/m`. Assert
  before running any rounding (Law 4: fail loud on `||h||>1` or non-Hermitian).
- **Cross-check / oracle:** Triangle examples (`main.tex:483`, `main.tex:748`)
  are concrete `defn:k-LH`/ACLH instances; the relative gap there is the reference.
- **Numerical precision notes:** `a,b,gamma` are exact rationals in `poly(n)`
  bits; the `||h||<=1` check is a top-singular-value comparison (treat near-1
  boundary tolerantly).
- **Depends on:** Binary Promise Problem L1100; operator norm L970-L974.
- **Used by:** CLH defn @1121, ACLH defn @1130 (both specialize it), KKR thm
  @1180-@1181 (the `gamma=O(m^{-c})` QMA-completeness), and indirectly the whole
  pipeline. The `m`, `gamma` notation propagates to
  `thm:transforming-hamiltonian` (`216 m eps^{1/6}`) and the reductions.
- **Risks / subtleties / suspected typos:** "2-local" is stated as
  "non-identity on at most 2 qubits", i.e. terms may be 1-local or 0-local too —
  important for the `T_2/T_1/T_0` bookkeeping in shard E. `E subseteq [n]x[n]`
  technically allows `i=j` (self-loop, a 1-local term); harmless. The label is
  `defn:k-LH` though the problem is fixed at `k=2` (legacy naming).

### Commuting 2-Local Hamiltonian Problem / gamma-2-CLH (definition L1120-L1125, no formal label)
- **Statement (faithful):** `gamma-2-CLH` is `defn:k-LH` with the extra input
  restriction `[h_{i,j}, h_{k,l}] = 0` for all `(i,j),(k,l) in E`.
- **Proof:** definitional.
- **Algorithmic realization:** The exactly-commuting target class; the rounding
  algorithm OUTPUTS an instance of this (`thm:transforming-hamiltonian` produces
  `hat H` with all pairwise commutators exactly zero). Numerical primitive for the
  invariant: pairwise commutator norms `||[hat h_I, hat h_J]||` must be `0` (to
  machine/exact tolerance).
- **Bound / correctness spec:** Post-rounding oracle: `max_{I,J} ||[hat h_I, hat h_J]|| = 0`.
- **Cross-check / oracle:** eps=0 reduction: an ACLH instance with `eps=0` is
  already a CLH instance; the algorithm must leave commuting terms essentially
  unchanged.
- **Numerical precision notes:** "exactly zero" in finite precision means within
  rounding of the eigendecompositions; the algorithm's commutation is structural
  (shared eigenbasis / snap to `lambda_max I`), so commutators are exactly zero
  up to floating-point.
- **Depends on:** `defn:k-LH` @1121.
- **Used by:** `thm:clh-in-np` @1186 (CLH in NP); `thm:aclh-to-clh-reduction`
  @1885, @1892 (output class); `corollary:NP-Containment` @1901.
- **Risks / subtleties / suspected typos:** Note the admissibility footnote at
  L1188 ("requires `gamma >= 1/poly(n)`") attaches to CLH; keep that constraint.

### Almost Commuting 2-Local Hamiltonian Problem / (gamma,eps)-2-ACLH (definition L1129-L1134, no formal label)
- **Statement (faithful):** `(gamma,eps)-2-ACLH` is `defn:k-LH` with the extra
  restriction that every pair eps-almost-commutes:
  `|| [h_{i,j}, h_{k,l}] || <= eps` for all `(i,j),(k,l) in E`.
- **Proof:** definitional.
- **Algorithmic realization:** The INPUT class to the rounding theorem. The
  pairwise-commutator promise `||[h_I,h_J]|| <= eps` is the hypothesis every
  downstream bound is in terms of. Numerical primitive: compute all pairwise
  commutator operator norms, certify `<= eps`.
- **Bound / correctness spec:** Pre-condition assertion: `max_{I,J} ||[h_I,h_J]|| <= eps`.
- **Cross-check / oracle:** Triangle example at `main.tex:748` is an explicit ACLH
  instance with given `eps`; the rounded `hat h_{ij}` are listed at L905-L909 as
  ground truth. eps=0 collapses ACLH to CLH.
- **Numerical precision notes:** The `eps` threshold drives the algorithm's
  `eta_2 = eps^{1/3}`, `eta_1 <= 5 eps^{1/6}` choices (shard E); tiny `eps`
  shrinks gaps and pushes the gapped/degenerate decision toward degenerate.
- **Depends on:** `defn:k-LH` @1130; eps-almost-commute defn L993-L997.
- **Used by:** `thm:transforming-hamiltonian` @1601 (input), `thm:aclh-to-clh-reduction`
  @1881/@1885, `corollary:NP-Containment` @1896, the Gibbs reduction @1935.
- **Risks / subtleties / suspected typos:** The condition includes the diagonal
  `(i,j)=(k,l)` (`||[h,h]||=0`), harmless. `||·||` is the OPERATOR norm
  (re-emphasized L997), not cb-norm.

### NP (definition L1140-L1146, no label)
- **Statement (faithful):** Promise-problem NP: deterministic verifier `V`,
  polynomials `p,q`; COMPLETENESS: `x in A_YES` => exists witness `w`, `|w|=q(n)`,
  `V(x,w)=1` in `p(n)` time; SOUNDNESS: `x in A_NO` => for all `w`, `V(x,w)=0` in
  `p(n)` time. Footnote: this is the promise version of NP.
- **Proof:** definitional.
- **Algorithmic realization:** The target containment class for ACLH/CLH; not
  numerical. The witness for CLH is the common-eigenspace data (Bravyi-Vyalyi).
- **Bound / correctness spec:** Completeness/soundness as stated.
- **Depends on:** Binary Promise Problem L1100. **Used by:** `thm:clh-in-np`
  @1186, `corollary:NP-Containment` @1896.

### QMA (definition L1150-L1162, no label)
- **Statement (faithful):** Promise-problem QMA: polynomials `p,q,r`, uniform
  quantum verifiers `{V_n}` (run in `p(n)` time); COMPLETENESS: YES => exists
  `q(n)`-qubit `|psi>` with `Pr[V_n(|x>(x)|0>^{r(n)}(x)|psi>) accepts] >= 2/3`;
  SOUNDNESS: NO => for all `|psi>`, that probability `<= 1/3`.
- **Proof:** definitional.
- **Algorithmic realization:** Quantum analogue of NP; the class for which `2`-LH
  is complete. Not implemented here; context for the hardness baseline.
- **Bound / correctness spec:** `2/3` / `1/3` completeness-soundness gap.
- **Depends on:** Binary Promise Problem L1100. **Used by:** KKR thm @1180.

### Completeness (definition L1166-L1176, no label)
- **Statement (faithful):** `A` is `C`-complete if (1) `A in C` and (2) for every
  `B in C` there is a poly-time reduction `f` with `x in B_YES => f(x) in A_YES`
  and `x in B_NO => f(x) in A_NO`.
- **Proof:** definitional.
- **Algorithmic realization:** Standard reduction notion; not numerical.
- **Bound / correctness spec:** YES/NO preservation under `f`.
- **Depends on:** Binary Promise Problem L1100; NP/QMA defns.
- **Used by:** KKR thm @1180 ("QMA-complete").

### (KKR theorem, unlabeled) — Theorem "2-LH is QMA-complete for gamma=O(m^{-c})" (statement L1180-L1182, proof L1183-L1184 inline gap-amplification on a cited base)
- **Statement (faithful):** The `gamma-2-LH` problem is QMA-complete when
  `gamma = O(m^{-c})` for any `c > 0`.
- **Proof:** L1183-L1184, inline. KKR `\cite{kkr}` establishes QMA-completeness
  for SOME fixed `c`; a gap-amplification argument (credited to Lijie Chen /
  folklore) boosts it to all `c>0`. Concrete chase: start from `gamma = m^{-3}`
  (absolute gap `m gamma`); the `k`-fold amplified Hamiltonian
  `H_k = sum_{i=1}^k (H)_i (x) I_{bar i}` on `kn` qubits has `m' = km` terms and
  absolute gap `km gamma`, so `gamma'(m') = m^{-3} = (m'/k)^{-3}`. Choosing
  `k = m^{99}` gives `m' = m^{100}`, `k = m'^{99/100}`, `m'/k = m'^{0.01}`, hence
  `gamma'(m') = (m')^{-0.03}`, i.e. QMA-hard for `gamma = m^{-0.03}`. The base
  QMA-completeness for fixed `c` is EXTERNAL (`kkr`).
- **Algorithmic realization:** EXTERNAL baseline (KKR). The gap-amplification is a
  reduction (tensor copies), not a numerical routine we implement. Mark EXTERNAL.
- **Bound / correctness spec:** Asymptotic; nothing to certify numerically. The
  point of contrast: our ACLH NP-containment requires `gamma >> eps^{1/6}`, while
  general `2`-LH is QMA-hard even at vanishing `gamma = O(m^{-c})`.
- **Cross-check / oracle:** The arithmetic `m^{-3} -> (m')^{-0.03}` with
  `k=m^{99}` checks out: `(m'/k)^{-3} = (m'^{0.01})^{-3} = m'^{-0.03}`. (See Risks
  on the displayed equation.)
- **Numerical precision notes:** None (complexity statement).
- **Depends on:** `defn:k-LH` @1180-@1181 (notation `m`, `gamma`); KKR (EXTERNAL).
- **Used by:** Context/motivation for `corollary:NP-Containment`; not invoked in a
  later proof in this region.
- **Risks / subtleties / suspected typos:** (a) Theorem has NO `\label` — the
  registry suggests handle `thm:kkr`; the body cannot `\Cref` it. (b) The chain
  `gamma'(m') = m^{-3} = (m'/k)^{-3}` at L1183 is loosely written: with
  `gamma'(m') = (m')^{-0.03}` from the final step, the intermediate
  "`= m^{-3}`" should be read as "the per-copy relative gap is unchanged at
  `m^{-3}`", and `(m'/k)^{-3} = (m^{0.01\cdot100\cdot... })` — verify the exponent
  bookkeeping: `m'/k = m^{100}/m^{99} = m^{1} = m'^{0.01}`, `(m'^{0.01})^{-3} =
  m'^{-0.03}` — consistent. Footnote typo "folkore" -> "folklore" (L1183).

### thm:clh-in-np — Theorem "gamma-2-CLH in NP" (statement L1186-L1189, proof L1190-L1192 cited)
- **Statement (faithful):** The `gamma-2-CLH` promise problem is contained in NP
  for any admissible `gamma` (footnote: admissible means `gamma >= 1/poly(n)`).
- **Proof:** L1190-L1192, cited. Bravyi-Vyalyi
  (`\cite{bravyi2004commutativeversionklocalhamiltonian}`): Lemma 5 reduces
  `gamma-2-CLH` (any `gamma`) to NP-membership of the "common eigenspace problem"
  (CES) for 2-local projectors; Theorem 3 of the same shows CES in NP. EXTERNAL.
- **Algorithmic realization:** EXTERNAL cited result (Bravyi-Vyalyi). We rely on
  it as the endpoint: once the rounding produces an exactly commuting `2`-local
  qubit Hamiltonian, membership in NP follows from this theorem. We do NOT
  implement the BV verifier. Mark EXTERNAL.
- **Bound / correctness spec:** Containment statement; the operational spec we DO
  produce is the exactly-commuting CLH instance feeding this black box (the
  `||[hat h_I, hat h_J]|| = 0` invariant).
- **Cross-check / oracle:** None numerical; the cross-check is that our pipeline's
  output genuinely satisfies the CLH commutation precondition this theorem assumes.
- **Numerical precision notes:** None (complexity statement). The "admissible
  `gamma >= 1/poly(n)`" caveat propagates to `corollary:NP-Containment`'s
  requirement `gamma - 432 eps^{1/6} >= 1/poly(n)`.
- **Depends on:** `gamma-2-CLH` defn @1188; Bravyi-Vyalyi (EXTERNAL).
- **Used by:** `corollary:NP-Containment` @1901 ("direct consequence of
  thm:aclh-to-clh-reduction and thm:clh-in-np").
- **Risks / subtleties / suspected typos:** "commmon" (triple-m) L1191 typo.
  Marked EXTERNAL — this is one of the named cited ingredients per CLAUDE.md §63-67.

---

## Dependencies OUT / Dependencies INTO this region

- **OUT** (results here used by later shards):
  - `lem:transitivity-of-almost-commutatitivty` @999 -> `lem:transitivity-almost`
    proof @1416, @1418 (shard C); `thm:transforming-hamiltonian` proof @1684,
    @1686, @1694 (shard E).
  - `fact:sim-diag` @1022 -> `lem:transitivity` proof @1381 (shard C).
  - `lem:spectral-stab` @1033 (Weyl, EXTERNAL) -> `fact:weyl-corollary` @1042
    (same shard) -> `thm:aclh-to-clh-reduction` proof @1885 (shard F).
  - `fact:weyl-corollary` @1042 -> `thm:aclh-to-clh-reduction` proof @1885 (shard F).
  - `fact:op-norm-ptrace` @1055 -> `thm:comm-propagates-down` proof @1514 (shard D).
  - `fact:pauli-properties` @1084 -> `algebra-fact-pauli-decomposition` proof
    @1445/@1452 and `thm:comm-propagates-down` proof @1561 (shard D).
  - `defn:k-LH` @1106 / CLH @1120 / ACLH @1129 -> `thm:transforming-hamiltonian`
    @1601 (shard E), `thm:aclh-to-clh-reduction` @1881, `corollary:NP-Containment`
    @1896, Gibbs reduction @1935 (shard F).
  - `thm:clh-in-np` @1186 (EXTERNAL) -> `corollary:NP-Containment` @1901 (shard F).

- **INTO** (results from outside cited here):
  - Weyl's inequality `\cite{tao2010eigenvalues}` (EXTERNAL) — basis of
    `lem:spectral-stab` @1031.
  - KKR `\cite{kkr}` (EXTERNAL) — base QMA-completeness, @1180/@1183.
  - Bravyi-Vyalyi `\cite{bravyi2004commutativeversionklocalhamiltonian}`
    (EXTERNAL) — CLH in NP, @1186/@1191.
  - Operator-norm / triangle / sub-multiplicativity facts (L974) used by
    `lem:transitivity-of-almost-commutatitivty`.

## Open questions / escalations
1. L1092 (`fact:pauli-properties`): the printed Pauli expansion
   `A = sum_alpha Tr[sigma^a A] sigma^a` is MISSING the `1/2` normalization. With
   `Tr[sigma^a sigma^b] = 2 delta_{ab}` (stated one line above), the correct
   coefficient is `c_alpha = (1/2) Tr[sigma^a A]`. The downstream proof at
   L1452-L1454 carries the `1/2` correctly (it gets `2 A_s^{(alpha)}` and solves
   for `A_s^{(alpha)}`). The implementation MUST use `A^{(alpha)} = (1/2) Tr[...]`.
   Confirm logged in `paper/FINDINGS.md`.
2. `fact:op-norm-ptrace` @1055 is STATED for density matrices `rho in D(H_{1,2})`
   but APPLIED at L1514 to a general (non-state) operator. The inequality holds in
   the general case via the same variational argument; recommend implementing and
   testing the general-operator version and noting the hypothesis is narrower than
   the use. Escalate to confirm the intended generality.
3. KKR theorem @1180 has no `\label`; the registry assigns `thm:kkr`. Decide
   whether to treat it as implementable scope (it is an EXTERNAL baseline; I
   recommend EXTERNAL, no implementation) and whether the gap-amplification
   exponent chase (L1183) needs a clean re-derivation in our notes (it checks out
   as written: `m'/k = m`, `(m'/k)^{-3} = m'^{-0.03}`).
4. Minor consistent typos to log: "respectfully" (L1027, L1038, L1056),
   "folkore" -> "folklore" (L1183 footnote), "commmon" (L1191), and the mismatched
   norm delimiters `\| ... ||` at L1002/L1017. None change any constant or bound.
