# Shard A — Introduction and Technical Overview (L161-L965)

## Scope
Section 1 of the paper (Introduction + subsections: Our contributions, Applications,
Related work, Technical Overview, Discussion/Future Work). This region is almost
entirely motivational and expository prose. It establishes the problem (round an
eps-almost commuting 2-local qubit Hamiltonian to a nearby exactly commuting one),
states the two main results informally (`InformalTheoremOne` @267 formalised by
`thm:transforming-hamiltonian` @1601; `InformalContainment` @281 formalised by
`corollary:NP-Containment` @1896), and lays out the algorithm roadmap (the "gap or
snap" paradigm @528, the 3-step locality-preserving rounding @707, the abstract
triangle @483, a concrete worked triangle @748 with explicit rounded terms @905-909).
No proofs live here — every formal statement is deferred to later sections (§3 §4 §5 §6).
Later shards (the algorithm cores) consume this region only as roadmap/oracle: the
concrete triangle example @748 with its explicit `hat h_ij` is an end-to-end ground
truth, and the gap-or-snap decision is the spec for the partitioning step.

NOTE on simplification: the overview deliberately presents a SIMPLIFIED algorithm
(one snapping round, eta = eps^(1/3), error O(eps^(1/3))). The headline theorem
`thm:transforming-hamiltonian` needs a SECOND snapping round and gives the true
rate O(eps^(1/6)) with explicit constant 216. Do not quote the overview's eps^(1/3)
as the theorem (see CLAUDE.md domain callout). The two figures are TikZ (commutation
graph @562, triangle @780); summarised below, not transcribed.

---

## Results

### InformalTheoremOne — Informaltheorem "Informal main rounding theorem" (statement L267-L274, proof: none — formal version is thm:transforming-hamiltonian @1601)
- **Statement (faithful):** Let H = sum_{i=1}^m h_i be an eps-almost commuting
  2-local Hamiltonian on n qubits. Then there exists a deterministic classical
  algorithm that, given a description of H, runs in linear time and outputs a nearby
  commuting 2-local Hamiltonian hat H = sum_{i=1}^m hat h_i such that
  ||h_i - hat h_i|| <= O(eps^(1/6)) for all i in [m], and ||hat H - H|| <= O(m eps^(1/6)).
  (Informal: uses O(.); the formal version pins the constant to 216.)
- **Proof:** none here. This is a `\restatable` informaltheorem; the proof is the
  proof of `thm:transforming-hamiltonian` @1601-1801 (§5). Inline marker says
  "Formally, Cref{thm:transforming-hamiltonian}".
- **Algorithmic realization:** This is the headline algorithm. The finite procedure
  (from the overview @707-733 and the formal proof @1631): (1) Pauli-decompose each
  2-local term on both qubits (Pauli coeff A^a = (1/2) Tr_r[(I (x) sigma^a) h]);
  (2) partition into gapped/degenerate by the spectral gap Delta = |lambda1 - lambda2|
  of the 2x2 Hermitian components vs threshold eta; (3) snap degenerate components
  to lambda_max * I (removes a qubit); (4) for each qubit pick a gapped pivot R_i,
  pinch all terms by Pi X Pi + (I-Pi) X (I-Pi). Numerical primitive: 2x2 Hermitian
  eigendecomposition (closed form or library), spectral gap, partial trace for Pauli
  coeffs. ALREADY CONSTRUCTIVE — the paper's main theorem is a finite terminating
  algorithm; our job is faithful implementation + bound certification, not constructivize.
- **Bound / correctness spec:** Test asserts the FORMAL bounds (use the constant, not O):
  ||hat h_i - h_i|| <= 216 eps^(1/6) for all i; ||hat H - H|| <= 216 m eps^(1/6);
  [hat h_i, hat h_j] = 0 exactly (to numerical tolerance) for all i,j.
- **Cross-check / oracle:** The concrete triangle @748 (explicit hat h_ij @905-909);
  the abstract triangle @483; eps=0 reduction (already-commuting input -> essentially
  unchanged output, exact commutation, zero rounding).
- **Numerical precision notes:** The gapped/degenerate branch is a thresholded
  comparison Delta >< eta near Delta ~ eta; finite-precision sensitive, but the
  per-term bound is robust to the branch because both arms are individually bounded
  (gap arm <= eps/eta, snap arm <= eta).
- **Depends on:** (informal; the formal statement) thm:transforming-hamiltonian @1601.
- **Used by:** InformalContainment @281 (its consequence); corollary:NP-Containment @1896.
- **Risks / subtleties / suspected typos:** Informal statement uses generic O(eps^(1/6))
  and hides the constant 216 and the two-round structure. The overview's own simplified
  analysis (@707-732) gives eps^(1/3); the eps^(1/6) here is correct (matches the formal
  theorem) only because the informal statement already anticipates the general case.

### InformalContainment — Informaltheorem "Informal NP containment" (statement L281-L283, proof: none — formal version is corollary:NP-Containment @1896)
- **Statement (faithful):** The eps-almost commuting 2-local qubit Hamiltonian
  problem with m terms and energy promise gap delta is contained in NP when
  delta >> m eps^(1/6). (Footnote: delta is the ABSOLUTE energy promise gap; the
  formal corollary uses the RELATIVE gap gamma = delta / m.)
- **Proof:** none here. `\restatable`; formal proof at `corollary:NP-Containment`
  @1896-1902, which is a direct consequence of thm:aclh-to-clh-reduction @1881 and
  thm:clh-in-np @1186 (Bravyi-Vyalyi).
- **Algorithmic realization:** Not an algorithm of ours to implement standalone; it is
  a complexity-class containment. The constructive content is: round H to exactly
  commuting hat H (via thm:transforming-hamiltonian), then invoke Bravyi-Vyalyi
  NP-witness machinery on hat H (EXTERNAL: thm:clh-in-np / Bravyi-Vyalyi, NOT
  implemented here). The rounding shifts energies by <= 216 m eps^(1/6), consumed by
  the gap.
- **Bound / correctness spec:** Containment holds when relative gap gamma satisfies
  gamma - 432 eps^(1/6) >= 1/poly(n) (formal, @1898). Note the formal constant 432 =
  2 * 216 (rounding can move both YES and NO energy thresholds by 216 m eps^(1/6),
  i.e. relative 216 eps^(1/6) each side).
- **Cross-check / oracle:** eps=0: gap condition becomes gamma >= 1/poly(n), recovering
  Bravyi-Vyalyi CLH in NP. The relative-vs-absolute gap conversion (gamma = delta/m)
  is the cross-check between informal and formal statements.
- **Numerical precision notes:** Not a numerical routine; the only quantitative item is
  the threshold gamma > 432 eps^(1/6).
- **Depends on:** InformalTheoremOne @267 (rounding result); (formal) corollary:NP-Containment
  @1896, thm:aclh-to-clh-reduction @1881, thm:clh-in-np @1186.
- **Used by:** the qPCP no-go remark @286-289 and the Discussion @955 (constant-gamma
  QMA-hard families must have commutator norms omega(1/m^6), assuming NP != QMA).
- **Risks / subtleties / suspected typos:** The informal statement uses ABSOLUTE gap
  delta with condition delta >> m eps^(1/6); the formal uses RELATIVE gap gamma with
  gamma - 432 eps^(1/6) >= 1/poly(n). The factor of 2 (216 -> 432) and the m-scaling
  conversion are easy to slip. The "omega(1/m^6)" in the qPCP remark comes from
  inverting gamma ~ eps^(1/6) at constant gamma: eps ~ gamma^6, and per-term commutator
  budget over m terms gives the m^-6 scaling — re-derive when implementing the corollary.

### roadmap:abstract-triangle — Example "Abstract triangle setup" (statement L483-L536)
- **Statement (faithful):** The running example is a 3-qubit triangle
  H = h_{1,2} + h_{1,3} + h_{2,3} with pairwise eps-almost commutation
  ||[h_{1,2},h_{1,3}]|| <= eps, ||[h_{1,3},h_{2,3}]|| <= eps, ||[h_{1,2},h_{2,3}]|| <= eps,
  eps in (0,1). Goal: exactly commuting hat H = hat h_{1,2} + hat h_{1,3} + hat h_{2,3}
  ([hat h_{ij}, hat h_{kl}] = 0), same locality, ||h_{ij} - hat h_{ij}|| <= delta(eps),
  delta(eps) -> 0 as eps -> 0. Triangle is the minimal non-trivial case (prior no-go
  results already apply to triplets, per Davidson). This block also introduces:
  - Pauli decomposition (eq L500-501): h_{1,2} = sum_{a=0}^3 A_1^a (x) sigma_2^a;
    h_{1,3} = sum_{b=0}^3 B_1^b (x) sigma_3^b, with A_1^a, B_1^b Hermitian 2x2.
  - Propagation (eq L507-510): ||[h_{1,2},h_{1,3}]|| <= eps implies
    ||[A_1^a, B_1^b]|| <= eps for all a,b (reducing 2-qubit rounding to single-qubit).
  - Pinching (L513-525): for 2x2 Hermitian A = lambda_min Pi + lambda_max (I-Pi),
    pinch B -> hat B = Pi B Pi + (I-Pi) B (I-Pi); then [hat B, A] = 0 and
    ||hat B - B|| <= ||[A,B]|| / Delta(A) <= eps / Delta(A). Problem: Delta(A) can be tiny.
- **Proof:** N/A (worked example / roadmap). The cited equalities are proved later:
  propagation @1534 (thm:comm-propagates-down), pinching @1221 (thm:pinch).
- **Algorithmic realization:** This is the reduction "2-qubit -> single-qubit" that the
  algorithm performs: (i) Pauli-decompose via partial trace A^a = (1/2) Tr_r[(I (x) sigma^a) h];
  (ii) pinch each 2x2 component by a pivot's eigenprojector. Inputs: two 2-qubit terms
  on a shared qubit. Output: 16 single-qubit commutator bounds ||[A^a, B^b]|| <= eps.
- **Bound / correctness spec:** ||[A_1^a, B_1^b]|| <= eps for all a,b (propagation);
  ||hat B - B|| = ||[A,B]||/Delta(A) (pinching, EXACT — note overview writes <= but
  thm:pinch @1232 proves equality).
- **Cross-check / oracle:** eps=0: all single-qubit commutators vanish; pinching by a
  gapped pivot leaves an already-commuting B unchanged (||hat B - B|| = 0).
- **Numerical precision notes:** Pinching bound eps/Delta(A) blows up when Delta(A) -> 0.
  This is the motivation for "gap or snap" — the central precision hazard of the whole
  paper. A pivot with numerically-zero gap must be a loud error, not divide-by-near-zero.
- **Depends on:** thm:comm-propagates-down @1534, thm:pinch @1221,
  algebra-fact-pauli-decomposition @1437.
- **Used by:** roadmap:gap-or-snap @528, roadmap:rounding-algorithm @707.
- **Risks / subtleties / suspected typos:** Eq L491 writes
  "hat H = hat h_{1,2} + hat h_{13} + hat h_{1,3}" — duplicate hat h_{1,3} (one should be
  hat h_{2,3}). TYPO in the .tex. Also pinching distance is written as an inequality
  (<=) here but is an EXACT equality in thm:pinch @1232.

### roadmap:gap-or-snap — Roadmap "Gap or snap paradigm" (statement L528-L537)
- **Statement (faithful):** For 2x2 Hermitian A,B with ||[A,B]|| <= eps, introduce a
  threshold eta in (0,1) and branch:
  - GAPPED case Delta(A) >= eta: pinch B by A. Bound ||hat B - B|| <= eps / eta.
    ([hat B, A] = 0.)
  - NEARLY-DEGENERATE case Delta(A) < eta: a small gap forces A close to a multiple of
    identity, so SNAP A -> hat A = lambda_max(A) I. Then hat A commutes with EVERYTHING
    (not just B), and ||hat A - A|| <= Delta(A) < eta.
  Choosing eta = sqrt(eps) gives a nearby commuting matrix within distance sqrt(eps) in
  either branch (pinch: eps/eta = sqrt(eps); snap: eta = sqrt(eps)). The 2x2 qubit
  structure is essential: in the qudit case operators can have no gap AND not be
  snappable to identity.
- **Proof:** N/A (roadmap). The two arms are proved later: pinch bound @1221
  (thm:pinch), snap bound @1326 (lemma:snapping..., EXACT ||A - S(A)|| = Delta(A)).
- **Algorithmic realization:** The decision primitive at the heart of the algorithm.
  INPUT: 2x2 Hermitian component A, threshold eta. COMPUTE Delta(A) = |lambda1 - lambda2|
  via eigendecomposition. IF Delta(A) >= eta: choose A as pivot, pinch (Pi X Pi + (I-Pi)X(I-Pi)).
  ELSE: snap A -> lambda_max(A) I. ALREADY CONSTRUCTIVE (one eigendecomposition + a
  comparison). Note: in the overview's simplified setting eta = eps^(1/3); the full
  algorithm uses TWO thresholds eta_2 = eps^(1/3), eta_1 = sqrt(eps + 16 eta_2) <= 5 eps^(1/6).
- **Bound / correctness spec:** Per branch: pinch ||hat B - B|| <= eps/eta; snap
  ||hat A - A|| = Delta(A) < eta (EXACT equality on the snap arm). With eta = sqrt(eps),
  both <= sqrt(eps).
- **Cross-check / oracle:** eps=0 in gapped arm: ||hat B - B|| = 0. Snap arm with A
  already a multiple of identity: Delta(A) = 0 so ||hat A - A|| = 0. Branch boundary
  Delta(A) = eta: both arms give the same eta bound (continuity of the worst case).
- **Numerical precision notes:** The branch decision Delta(A) >< eta is the load-bearing
  finite-precision point (CLAUDE.md callout). Near Delta ~ eta a wrong branch changes
  which arm fires, but the OUTPUT bound is robust because each arm is bounded by ~eta
  regardless. Certified gap recommended if precision is in doubt.
- **Depends on:** thm:pinch @1221, lemma:snapping-hermitian-qubit-hermitian-operator @1326.
- **Used by:** roadmap:rounding-algorithm @707 (the Partition/Snap/Gap steps);
  thm:snapping-2-local-hamiltonian-term @1570; thm:transforming-hamiltonian @1601.
- **Risks / subtleties / suspected typos:** Snap takes lambda_MAX (not lambda_min) by
  the definition @1322 — the choice of lambda_max vs lambda_min affects ties when
  lambda_max = lambda_min (degenerate A); there ||A - lambda_max I|| = 0 either way.
  Overview eta = sqrt(eps) is illustrative only; the real algorithm uses eps^(1/3) and
  the snap bound is an EQUALITY (= Delta(A)) not <=.

### roadmap:rounding-algorithm — Roadmap "Locality-preserving rounding (3-step, simplified)" (statement L539-L746)
- **Statement (faithful):** With eta = eps^(1/3), round H = h_{1,2} + h_{1,3} + h_{2,3}
  (and generally any 2-local H) in three steps:
  1. PARTITIONING: split H = H_gap + H_deg. H_gap = terms for which BOTH possible Pauli
     expansions (about each of its two qubits) contain a 2x2 component of spectral gap
     >= eta. H_deg = terms failing the gap condition (act "almost trivially" on >= 1 qubit).
  2. SNAP: for each h_{i,j} in H_deg, snap the non-gapped components (e.g. each A_1^a in
     h_{1,2} = sum A_1^a (x) sigma_2^a) to a multiple of identity, producing a 1-local
     (or 0-local) term h'_{i,j}. SIMPLIFYING ASSUMPTION (overview only): all post-snap
     terms are multiples of identity. Incurs error O(eta). [General case needs a 2nd
     snapping round with larger gap — gives the eps^(1/6), not eps^(1/3).]
  3. GAP: for each qubit i nontrivially touched by >= 2 terms of H', pick ANY gapped
     operator in the about-qubit-i decomposition as pivot R_i (identity pivot if < 2
     terms). Pinch each term simultaneously by both its qubits' pivots:
     h'_{i,j} -> hat h_{i,j} = (P_i (x) P_j)(h'_{i,j}), where
     P_i(X) = Pi_i X Pi_i + (I - Pi_i) X (I - Pi_i), Pi_i = eigenprojector of R_i.
     Output hat H = sum hat h_{i,j}.
  Error analysis (@727-732): after pinching all hat h_{i,j} commute by construction. The
  error is small for two reasons:
  - PROPAGATION: pinching h'_{i,j} by a pivot from a DIFFERENT term h'_{i,k} — pivot
    almost commutes (error eps) with components of h'_{i,j} via thm:comm-propagates-down.
  - TRANSITIVITY: pinching by a pivot from the SAME term h'_{i,j} — almost commutes via
    transitivity through h'_{i,k}, using gappedness of h'_{i,k}, error eps/eta.
  So the pivot commutes with the term up to kappa = eps/eta, and pinching induces error
  O(kappa/eta) = O(eps/eta^2). Choosing eta = eps^(1/3) balances gap and snap errors:
  overall O(eps^(1/3)) (simplified). General case (2nd snap round) -> O(eps^(1/6)).
- **Proof:** N/A (roadmap). Formal version: thm:transforming-hamiltonian @1601 (proof
  @1628-1801); the per-pinch error is lemma:double-extra-cheese @1803.
- **Algorithmic realization:** The full algorithm. Primitives: Pauli coeff via partial
  trace (A^a = (1/2) Tr_r[(I (x) sigma^a) h]); 2x2 eigendecomposition for Delta and
  eigenprojectors; gap-vs-eta comparison; snap = lambda_max I; pinch = Pi X Pi + (I-Pi)X(I-Pi).
  INPUT: 2-local H (list of terms with index sets). OUTPUT: exactly commuting hat H,
  same locality. ALREADY CONSTRUCTIVE; linear time O(m). NOTE the overview's eta = eps^(1/3)
  and one snapping round is the SIMPLIFIED version; the formal proof uses two rounds
  (eta_2 = eps^(1/3), eta_1 = sqrt(eps + 16 eta_2)) and constant 216.
- **Bound / correctness spec:** Simplified: per-term error O(eps^(1/3)); pivot-term
  commutator <= kappa = eps/eta; per-pinch error O(eps/eta^2). Formal (the spec a test
  asserts): ||hat h_I - h_I|| <= 216 eps^(1/6), exact commutation.
- **Cross-check / oracle:** Concrete triangle @748: all terms gapped, partition/snap
  trivial, pinch to X-basis on qubits 1,3 and standard basis on qubit 2, yielding the
  explicit hat h_ij @905-909. The most decisive end-to-end oracle.
- **Numerical precision notes:** (1) gap-vs-eta branch (see roadmap:gap-or-snap).
  (2) The pivot CHOICE among several gapped operators is free (the bound holds for any),
  but the resulting basis differs — implementations must pick deterministically.
  (3) Pinching error O(eps/eta^2) is the worst arm; with eta = eps^(1/3) this is eps^(1/3).
  (4) Pinching by an identity pivot (qubit with < 2 nontrivial terms) is the identity
  superoperator — special-case it.
- **Depends on:** roadmap:gap-or-snap @528, thm:comm-propagates-down @1534,
  thm:pinch @1221, lemma:snapping-hermitian-qubit-hermitian-operator @1326,
  lem:transitivity @1373, lem:transitivity-almost @1406, lemma:double-extra-cheese @1803,
  algebra-fact-pauli-decomposition @1437, thm:snapping-2-local-hamiltonian-term @1570.
- **Used by:** thm:transforming-hamiltonian @1601 (the formal realization);
  example:concrete-triangle @748 (instantiation).
- **Risks / subtleties / suspected typos:**
  - The overview's O(eps^(1/3)) is NOT the theorem; the headline is O(eps^(1/6))
    (CLAUDE.md callout). Two distinct small params: eps (commutator) vs eta (gap).
  - @730: transitivity "yields a slightly worse commutator error of eps/eta" — this is
    kappa; the per-pinch error is then O(kappa/eta) = O(eps/eta^2), consistent with
    lemma:double-extra-cheese's 4(kappa_i/eta_i + kappa_j/eta_j).
  - @732 "The pivot by with we pinch" — typo "by with" (should be "by which").
  - @737 lists "hat h_{1,2} + hat h_{2,3} + hat h_{1,3}" (ordering differs from elsewhere
    but content correct).

### example:concrete-triangle — Example "Concrete 3-qubit triangle (numerical oracle)" (statement L748-L910)
- **Statement (faithful):** Concrete triangle (Fig fig:triangle2 @780):
    h_{1,2} = X (x) |0><0| (x) I + (1/100) Z (x) |1><1| (x) I
    h_{2,3} = I (x) |0><0| (x) X + (1/100) I (x) |1><1| (x) Z
    h_{1,3} = X (x) I (x) X
  h_{1,2} and h_{2,3} commute EXACTLY (both controlled on qubit 2 in the standard basis);
  h_{1,3} acts in the X basis on qubits 1,3 and only approximately commutes with the
  others (obstruction = the 1/100-suppressed Z components of h_{1,2}, h_{2,3}).
  All three terms are gapped in both decompositions, so partition/snap are trivial.
  Pivots chosen: A_2 = |0><0|_2 (standard basis on qubit 2), A_1 = X_1, A_3 = X_3 (X basis
  on qubits 1,3). The decompositions about each qubit:
    qubit 1: h_{1,2} = (1/2)(X + (1/100)Z)_1 (x) I_2 + (1/2)(X - (1/100)Z)_1 (x) Z_2;
             h_{1,3} = X_1 (x) X_3.
    qubit 3: h_{2,3} = (1/2) I_2 (x) (X + (1/100)Z)_3 + (1/2) Z_2 (x) (X - (1/100)Z)_3;
             h_{1,3} = X_1 (x) X_3.
  Pinching forces diagonality in (X basis qubit 1) (x) (standard qubit 2) (x) (X basis qubit 3).
  ROUNDED RESULT (@905-909):
    hat h_{1,2} = X_1 (x) |0><0|_2
    hat h_{1,3} = X_1 (x) X_3
    hat h_{2,3} = |0><0|_2 (x) X_3
  These three commute EXACTLY.
- **Proof:** N/A (worked numerical example, by direct computation). It is the algorithm
  run by hand.
- **Algorithmic realization:** THE GROUND-TRUTH ORACLE for the whole implementation.
  Run the full rounding algorithm on these three explicit 8x8 (or 4x4 per-term) operators;
  the output must equal hat h_{1,2}, hat h_{1,3}, hat h_{2,3} above (up to the pivot/basis
  choice; with these pivots, exactly). Reduces to: partial-trace Pauli extraction,
  X_1 / |0><0|_2 / X_3 eigenprojectors, pinch. ALREADY CONSTRUCTIVE.
- **Bound / correctness spec:** Post-rounding [hat h_{ij}, hat h_{kl}] = 0 EXACTLY for all
  pairs (zero to machine precision). Rounding error: the pinch drops the 1/100 Z-components,
  so ||hat h_{1,2} - h_{1,2}|| and ||hat h_{2,3} - h_{2,3}|| are on the order of 1/100;
  ||hat h_{1,3} - h_{1,3}|| = 0 (h_{1,3} already diagonal in the pivot basis).
- **Cross-check / oracle:** This IS the decisive oracle (CLAUDE.md Rule 6). Also the
  no-sequential-rounding lesson @760-772: h_{1,2}, h_{2,3} commute exactly but there is
  NO operator on qubits 1,3 acting nontrivially on both that commutes exactly with both —
  so any rounding must modify at least one of h_{1,2}, h_{2,3}; rounding must be GLOBAL.
- **Numerical precision notes:** All gaps here are O(1) (X and |0><0| have gap 2 and 1),
  so no thresholding hazard; this example tests the gap arm in clean conditions. The
  small 1/100 components are what is dropped — a test should confirm the algorithm
  removes precisely those and nothing else. Note |0><0| has eigenvalues {1,0}, gap 1;
  X has eigenvalues {+1,-1}, gap 2.
- **Depends on:** roadmap:rounding-algorithm @707, thm:pinch @1221,
  algebra-fact-pauli-decomposition @1437.
- **Used by:** thm:transforming-hamiltonian @1601 (illustration / sanity check);
  the project's end-to-end cross-check (CLAUDE.md Rule 6).
- **Risks / subtleties / suspected typos:** The 1/2 coefficients in the qubit-1 and
  qubit-3 rewrites come from |0><0| = (I + Z)/2, |1><1| = (I - Z)/2 applied to
  X (x) |0><0| + (1/100) Z (x) |1><1|; re-derive when implementing to confirm
  (1/2)(X + (1/100)Z) and (1/2)(X - (1/100)Z) are correct (they are: the I_2 component
  is (1/2)(X + (1/100)Z), the Z_2 component is (1/2)(X - (1/100)Z)). The rounded terms
  @906-908 are stated WITHOUT the small Z-pieces; this is the whole point (pinching in
  the X basis annihilates off-diagonal-in-X content of the Z components). hat h_{1,3} = X_1 (x) X_3
  is unchanged.

### roadmap:role-of-transitivity — Roadmap "Role of transitivity (qubit-only)" (statement L912-L930)
- **Statement (faithful):** Transitivity of commutation for 2x2 matrices is what lets
  the rounding control commutation among different operators in the Pauli decomposition
  of a SINGLE term. In the concrete example, the small Z-components of h_{1,2}, h_{2,3}
  are compatible with the X-basis pivots on qubits 1,3. Thought experiment: if the 1/100
  coefficient in h_{1,2} were replaced by 1, then h_{1,2}, h_{2,3} would still commute
  exactly (still diagonal in the standard basis on qubit 2), BUT [h_{1,2}, h_{1,3}] would
  become large; in fact h_{1,2} would no longer commute with ANY operator on qubits 1,3
  acting nontrivially on both. Hence the SMALLNESS of the noncommuting component is
  essential — it is what permits a global choice of pivots to round all three terms at once.
- **Proof:** N/A (discussion). Formal transitivity: lem:transitivity @1373 (exact),
  lem:transitivity-almost @1406 (robust).
- **Algorithmic realization:** Not a separate routine; it is the JUSTIFICATION that
  same-term components become mutually commuting after pinching by a common gapped pivot
  (used in lemma:double-extra-cheese step 1). Numerically: after pinch P_j, components
  P_j(A_j^a), P_j(B_j^b) both commute with gapped R_j, hence (transitivity) with each other.
- **Bound / correctness spec:** Exact transitivity: [A,B] = [B,C] = 0 and Delta(B) > 0 =>
  [A,C] = 0. Robust: Delta(B) > xi, ||[A,B]|| <= eps, ||[B,C]|| <= eps =>
  ||[A,C]|| <= (2eps/xi)(||A|| + ||C|| + eps/xi) <= 6eps/xi (when ||A||,||C|| <= 1, xi >= eps).
- **Cross-check / oracle:** The 1->1/100 thought experiment is the oracle for WHY
  smallness matters: implementing the rounding on the "coefficient = 1" variant must
  produce a large per-term error (the algorithm cannot round it within delta(eps)),
  confirming the eps-sensitivity of the bound.
- **Numerical precision notes:** Transitivity REQUIRES the pivot's gap to be nonzero
  (Delta(B) > 0); a numerically-degenerate pivot breaks it. This is the qubit-only
  miracle (fails for d >= 3); do not generalize to qudits.
- **Depends on:** lem:transitivity @1373, lem:transitivity-almost @1406,
  example:concrete-triangle @748.
- **Used by:** lemma:double-extra-cheese @1803 (step 1 commutativity);
  roadmap:rounding-algorithm @707 (transitivity error arm).
- **Risks / subtleties / suspected typos:** none specific; reinforces CLAUDE.md callout
  that transitivity needs a nonzero gap and is qubit-specific.

### roadmap:generalizing-m-terms — Roadmap "Generalizing to m terms" (statement L932-L948)
- **Statement (faithful):** The triangle mechanism extends to general 2-local qubit
  Hamiltonians with m terms. Rather than rounding pair-by-pair, the algorithm chooses
  pivots at the level of INDIVIDUAL QUBITS; each term is pinched w.r.t. the pivots on
  the qubits it touches. This one-shot per-qubit choice preserves locality while enforcing
  exact commutation globally: once all terms are diagonal in the local bases set by the
  pivots, every pair of rounded terms commutes. The triangle shows WHY a global procedure
  is needed: even two exactly-commuting terms may need modification to be compatible with
  rounding the rest.
- **Proof:** N/A (roadmap). Formal: thm:transforming-hamiltonian @1601 (handles general m).
- **Algorithmic realization:** The per-QUBIT pivot selection loop (not per-pair). INPUT:
  m terms, n qubits. For each qubit i: collect terms touching i; if >= 2, pick a gapped
  about-qubit-i pivot R_i, else R_i = I. Then pinch every term by both its qubits' pivots.
  Linear in m. ALREADY CONSTRUCTIVE.
- **Bound / correctness spec:** All pairs [hat h_I, hat h_J] = 0; per-term <= 216 eps^(1/6);
  total <= 216 m eps^(1/6).
- **Cross-check / oracle:** Triangle (3 terms) is the m=3 instance. eps=0: already-commuting
  H -> unchanged terms, exact commutation.
- **Numerical precision notes:** Per-qubit pivot selection must be deterministic and must
  handle the "< 2 nontrivial terms => identity pivot" branch; a qubit touched by exactly
  one nontrivial term needs no pinch on that qubit.
- **Depends on:** roadmap:rounding-algorithm @707, example:concrete-triangle @748.
- **Used by:** thm:transforming-hamiltonian @1601.
- **Risks / subtleties / suspected typos:** none.

### roadmap:discussion-future-work — Discussion "Discussion and Future Work" (statement L950-L958, informal)
- **Statement (faithful):** Open directions: (1) extend rounding to higher locality or
  local dimension — suspected hard because transitivity fails for d >= 3 (even d = 3);
  (2) looser approximate-commutation notions (e.g. average commutator norm); (3) qPCP
  implications — constant-gamma QMA-hard 2-local qubit families must (assuming NP != QMA)
  have pairwise commutator norms omega(1/m^6); (4) complexity of general k-local commuting
  Hamiltonian on qudits (possibly qPCP-hard); whether a rounding scheme could show gap
  amplification for commuting Hamiltonians implies qPCP.
- **Proof:** N/A.
- **Algorithmic realization:** None (future work). The d >= 3 obstruction bounds the
  scope of any implementation: qubit-only.
- **Bound / correctness spec:** N/A (only the omega(1/m^6) qPCP bound, restated from @287).
- **Cross-check / oracle:** N/A.
- **Numerical precision notes:** N/A.
- **Depends on:** InformalContainment @281 (qPCP no-go).
- **Used by:** none (terminal discussion).
- **Risks / subtleties / suspected typos:** Reinforces: do NOT generalize the algorithm
  to qudits (transitivity fails). The omega(1/m^6) claim is repeated verbatim from @287.

---

## Dependencies OUT / Dependencies INTO this region

- **OUT** (roadmap blocks here are realized/consumed by later results):
  - InformalTheoremOne @267 -> thm:transforming-hamiltonian @1601 (formalization)
  - InformalContainment @281 -> corollary:NP-Containment @1896 (formalization),
    thm:aclh-to-clh-reduction @1881, qPCP remark @955
  - roadmap:gap-or-snap @528 -> thm:transforming-hamiltonian @1601 (Partition/Snap/Gap),
    thm:snapping-2-local-hamiltonian-term @1570
  - roadmap:rounding-algorithm @707 -> thm:transforming-hamiltonian @1601,
    lemma:double-extra-cheese @1803
  - example:concrete-triangle @748 -> end-to-end project cross-check (CLAUDE.md Rule 6)

- **INTO** (results from later sections cited within this overview as forward references):
  - thm:transforming-hamiltonian @1601 (main, ||hat h_I - h_I|| <= 216 eps^(1/6))
  - corollary:NP-Containment @1896 (gamma - 432 eps^(1/6) >= 1/poly(n))
  - thm:comm-propagates-down @1534 (propagation ||[A^a,B^b]|| <= eps)
  - algebra-fact-pauli-decomposition @1437 (h_{s,r} = sum A_s^a (x) sigma_r^a)
  - thm:pinch @1221 ([P_A(B),A]=0, ||B - P_A(B)|| = ||[B,A]||/Delta(A))
  - lemma:snapping-hermitian-qubit-hermitian-operator @1326 (||B - S(B)|| = Delta(B))
  - lem:transitivity @1373, lem:transitivity-almost @1406 (transitivity, qubit-only)
  - lemma:double-extra-cheese @1803 (multi-qubit pinching, ||h'_{ij}-h_{ij}|| <= 4(kappa_i/eta_i+kappa_j/eta_j))
  - thm:snapping-2-local-hamiltonian-term @1570 (snap 2-local -> 1-local, <= 4eta)
  - thm:clh-in-np @1186 (Bravyi-Vyalyi, EXTERNAL); lem:com-ham-fast @1959; Low-Wiebe sketch @1975

  - EXTERNAL references cited in the prose (relied on, not implemented):
    Lin 1997 (pair rounding exists), Hastings 2009 (quantitative pair bound),
    Davidson 1985 / Hastings-Loring 2010 (triplet no-go, Bott index),
    Arad 2011 (non-constructive projector rounding, qudits), Bravyi-Vyalyi 2004
    (commuting 2-local qubit in NP), Capel 2025 (Gibbs continuity), Low-Wiebe 2018
    (interaction-picture simulation), Solovay-Kitaev (gate compilation).

## Open questions / escalations
1. CONFIRMED TYPO @491: "hat H = hat h_{1,2} + hat h_{13} + hat h_{1,3}" repeats
   hat h_{1,3} (one term should be hat h_{2,3}). Log to FINDINGS.
2. TYPO @732: "The pivot by with we pinch" — should read "by which".
3. The overview's eta = eps^(1/3) / one-round / O(eps^(1/3)) is a SIMPLIFIED exposition;
   the theorem is eps^(1/6) with two snapping rounds and constant 216. Implementers must
   not import the simplified rate. (Already a CLAUDE.md callout; flag again because the
   overview is where the eps^(1/3) appears most prominently.)
4. The pinching distance in the overview @523 is written as <= (inequality); thm:pinch
   @1232 proves it is an EQUALITY (||B - P_A(B)|| = ||[B,A]||/Delta(A)). Use the equality
   as the exact oracle; the overview's <= is a (correct but weaker) restatement.
5. The relative-vs-absolute promise gap conversion (InformalContainment uses absolute
   delta with delta >> m eps^(1/6); corollary uses relative gamma = delta/m with
   gamma - 432 eps^(1/6) >= 1/poly(n)) and the constant doubling 216 -> 432 need an
   explicit re-derivation when implementing corollary:NP-Containment; easy to slip.
