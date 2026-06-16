# Adversarial domain catalog — rounding-almost-commuting

**Internal developer notes — not user documentation.**

Rounding-algorithm / operator-algebra domain instances designed to punish the
rounding pipeline `rac_round_hamiltonian`. General finite-precision torture (the
`1/Δ` pinch conditioning, the `arb_sqrt` zero straddle, the degenerate-pivot
fail-loud) is the companion catalog [`nla.md`](nla.md); this file stays in the
domain lane: the gap-or-snap branch decision, the `ε` hypothesis boundary, the
locality cascade across the two snapping rounds, the `ε = 0` oracle, and the two
triangle ground-truth examples.

Every instance has a tunable knob so the generator sweeps from mild to lethal.
"Expected correct behavior" means the certified path produces output satisfying
the theorem's bound (or fails loud), never silently wrong:

> `thm:transforming-hamiltonian` (`main.tex:1601`), VERBATIM (`main.tex:1614-1623`):
> `[ĥ_I, ĥ_J] = 0` (eq:exact-commutation), `‖ĥ_I − h_I‖ ≤ 216 ε^{1/6}`
> (eq:overall-rounding-term-error), `‖Ĥ − H‖ ≤ 216 m ε^{1/6}` (eq:rounding-error).

Canonical line-number refs: `paper/src/main.tex` (1993 lines). Short-hand:
`tex:NNN` = line NNN. Key handles: `thm:pinch` = tex:1221 (`‖B−P_A(B)‖ =
‖[B,A]‖/Δ(A)`, eq tex:1232); snapping lemma = tex:1326 (`‖X−S(X)‖ = Δ(X)`, eq
tex:1333); gapped-Pauli-decomp = tex:1470; snap-2-local = tex:1571;
`thm:transforming-hamiltonian` = tex:1601; the snapping schedule = tex:1638/1646
(`η_2 = ε^{1/3}`, `η_1 = √(ε + 16η_2)`); `lemma:double-extra-cheese` = tex:1803.
The two triangle examples: abstract tex:483-535, concrete tex:748-910.

---

## Family 1 — The gapped/degenerate `Δ ≷ η` straddle (the branch flip)

### 1A. `Δ ≈ η` where the gap-or-snap branch is finite-precision-sensitive

**Description.** The algorithm's only nontrivial decision is the thresholded
comparison `Δ(A) ≷ η`: the GAPPED arm pinches (`Δ ≥ η`), the DEGENERATE arm snaps
(`Δ < η`) (`main.tex:528-535`, `main.tex:1640`). The CLAUDE.md callout: "Right at
`Δ ≈ η` this is finite-precision-sensitive; a wrong branch changes which arm of
'gap or snap' fires — but note the *bound* is robust to the choice because both
arms are individually bounded." This family proves BOTH halves of that sentence on
the SAME instance:
1. the branch flips deterministically with the SIGN of `delta` (gapped arm just
   ABOVE `η`, snap arm just BELOW), all the way down to a few ULP of `η`;
2. the OUTPUT per-term error `≤ 216 ε^{1/6}` AND post-rounding `[ĥ_I, ĥ_J] = 0`
   hold on BOTH arms — even at the 2-ULP scale where the branch can no longer be
   told apart, the bound and exact commutation still hold (each arm is
   individually correct).

This is the rounding analogue of the sibling's `proj_near_trivial` check, which
asserts correctness on BOTH sides of a deliver-or-refuse boundary.

**Generator** (`rac_adv_gap_at(A, eta, delta)`, `tests/rac_adversarial.h`).
```
A = diag(−(eta+delta)/2, (eta+delta)/2),   so Δ(A) = eta + delta  EXACTLY
```
Evil knob: signed `delta`. `delta > 0` → `Δ` just ABOVE `η` (gapped arm fires);
`delta < 0` → just BELOW (snap arm); `delta = 0` → EXACTLY on the boundary (the
finite-precision-sensitive case). The branch-flip driver embeds a rotated+shifted
variant `rac_adv_small_gap(η_2 + delta)` so the s-side Pauli decomposition has its
`Z` component equal to the pivot, making `max_α Δ(A_s^{(α)}) = η_2 + delta`
exactly — the gapped decision is precisely "`η_2 + delta ≥ η_2`", i.e. the sign of
`delta`.

**Why evil.** Right at `Δ = η` a wrong-sign threshold comparison
(`rac_gapped_pauli.c:81` `return best >= eta`) flips which arm fires. The OBSERVABLE
that distinguishes the arms: at `delta > 0` the s-factor stays gapped, the term
remains 2-local (level 2); at `delta < 0` it snaps, the rounded term becomes
1-local on the partner qubit. So `is_1local_on_r(ĥ_01) == (delta < 0)` is the
branch witness; a wrong-sign comparison inverts it.

**Which ops attacked.** `rac_2x2_s_gapped_d` / `rac_2x2_r_gapped_d`
(`rac_gapped_pauli.c:81`, `def:gapped-pauli-decomp` tex:1475), STEP A of the
rounding (`rac_round_snap.c`), the pivot selection (`rac_round_pivot.c`,
`paper/FINDINGS.md §E2` the κ-vs-ratio reading hazard).

Predicted failure modes:
- wrong branch at `Δ = η`: a different-but-still-valid rounding (NOT a bound
  violation — both arms are bounded). The bound is robust; only the OUTPUT shape
  (2-local vs 1-local) changes.
- a `<` vs `≥` off-by-one in the threshold (the mutation): the branch inverts, the
  1-locality witness flips, RED.

**Expected correct behavior.** On BOTH arms: `‖ĥ_I − h_I‖ ≤ 216 ε^{1/6}` and
`max_pair ‖[ĥ_I, ĥ_J]‖ ≤ tol`. The input is built EXACTLY COMMUTING (measured
max input commutator `~7e-18 ≤ ε`), so the hypothesis is provable to machine zero.

**Why arb matters.** Right at `Δ = η` the `double` comparison can land on either
side at the ULP scale; the certified gap ball can be used to decide
conservatively. The bound is robust to the choice, so the arb path's role here is
to confirm both arms, not to break the tie.

**Implementing tests.**
[`tests/test_gap_decision_branch_flip.c`](../../tests/test_gap_decision_branch_flip.c)
(the headline: branch flips with sign of `delta` down to 2 ULP, BOTH arms satisfy
the bound + exact commutation; mutation `>=` → `<` at `rac_gapped_pauli.c:81` goes
RED); [`tests/test_gapped_pauli.c`](../../tests/test_gapped_pauli.c) (the
`Δ ≷ η` decision primitive); the corpus self-test
[`tests/test_adversarial.c`](../../tests/test_adversarial.c) (asserts
`Δ(A) = eta + delta` and the sign-of-`delta` straddle at MILD/LETHAL);
[`tests/test_adversarial_fixtures.c`](../../tests/test_adversarial_fixtures.c) (the
`Δ == η_2` gap-edge fixture, C-vs-Julia per-entry).

Knob sweep: `delta ∈ {+1e-3, +1e-9, 0, −1e-9, −1e-3}` around `η = η_2 = ε^{1/3}`.

---

## Family 2 — `ε` at the hypothesis boundary (per-term error → `216 ε^{1/6}`)

### 2A. `ε → 1`, where the `216 ε^{1/6}` constant chase is TIGHT

**Description.** The hypothesis is `ε ∈ (0,1]` (`main.tex:993`, `‖h_I‖ ≤ 1`). The
constant chase (`paper/FINDINGS.md §E1`, re-derived from `main.tex:1779-1794`) is
TIGHT at `ε = 1`:
```
term error ≤ 192 ε^{1/6} + 4η_2 + 4η_1 ≤ 192 + 4 + 20 = 216 ε^{1/6}   (tex:1794)
```
with max total ratio `0.984` at `ε = 1` (the 2-local arm `192 ε^{1/3}` is TIGHT
ratio exactly `1.000` at `ε = 1`). So the headline `216 ε^{1/6}` has the LEAST
slack at the upper boundary `ε = 1`; a wrong constant or a dropped `ε/ξ` tail shows
FIRST there.

**Why evil.** At `ε = 1` the schedule `η_2 = ε^{1/3} = 1`, `η_1 = √(ε + 16η_2) =
√17 ≈ 4.12` (`main.tex:1779`) is at its largest; the snapping errors `4η_2` and
`4η_1` are no longer negligible relative to the pinch arm. A test that only sweeps
small `ε` would never see the tight regime and could pass a too-small constant.
This is the algorithm-level companion to the saturated `‖[A,B]‖ = ε` of
[`nla.md`](nla.md) Family 3 (which is about exactness of the commutator at the
input, not the output error rate).

**Which ops attacked.** The full `rac_round_hamiltonian_{d,arb}`; the per-term
certifier `certify_term_error`; the schedule constants `η_2, η_1, ε_2, ε_1`
(`main.tex:1638/1646/1779`, `paper/FINDINGS.md §E1/§E3`). Side conditions to assert
(`paper/FINDINGS.md §E3`): `η_2 ≤ 6` and `ε_2 ≤ η_2`, both met for `ε ≤ 1`; assert
if a caller could pass `ε > 1` (CLAUDE.md Rule 4, `ε ≤ 1`).

Predicted failure modes:
- a constant tuned to pass small-`ε` examples but wrong at `ε = 1` (CLAUDE.md
  Rule 3: "A constant tuned to pass one example but wrong on the triangle ... is a
  future incident"). The `ε = 1` instance forces the unextracted slack into the
  open.
- quoting `ε^{1/3}` (the technical-overview simplified rate, `main.tex:732`)
  instead of the real `ε^{1/6}`: at `ε = 1` both equal 1, so the EXPONENT bug is
  invisible at the boundary — it must be caught by a SWEEP in `ε`, not a single
  point.

**Expected correct behavior.** `max_I ‖ĥ_I − h_I‖ ≤ 216 ε^{1/6}` with empirical
ratio `err/(216 ε^{1/6}) ≤ 1` (CLAUDE.md Rule 6: the paper's constant is not
beaten), AND `‖Ĥ − H‖ ≤ 216 m ε^{1/6}`, at `ε` up to and including 1.

**Why arb matters.** At the tight boundary the certified ball on the per-term error
must still sit `≤ 216 ε^{1/6}`; a `double` ratio of `0.99` could be `1.01` under
its own rounding, so the arb path confirms the bound holds, not just measures it.

**Implementing tests.** [`tests/test_round.c`](../../tests/test_round.c) (the
per-term + total bound sweep including `ε` near 1, empirical max ratio `≤ 1`, +
double-vs-arb@prec=53 on the per-term bound);
[`tests/test_round_large_m_scaling.c`](../../tests/test_round_large_m_scaling.c)
(the same bound on structured large-`m` families);
[`tests/test_adversarial_fixtures.c`](../../tests/test_adversarial_fixtures.c) (the
`ε = 1` hypothesis-boundary fixture, C-vs-Julia per-entry); the saturated pair
`rac_adv_maxcomm(ε)` ([`nla.md`](nla.md) Family 3) supplies the matching tight
INPUT.

Knob sweep: `ε ∈ {1.0, 0.5, 0.1, 1e-2, 1e-4}` (the tight end at 1.0 is mandatory).

---

## Family 3 — Locality degradation `2-local → 1-local → 0-local`

### 3A. Terms snapped across the two snapping rounds (`T_2/T_1/T_0` bookkeeping)

**Description.** The pipeline runs TWO snapping rounds with gap parameters
`η_2 = ε^{1/3}` (round 1) then `η_1 = √(ε + 16η_2) ≤ 5 ε^{1/6}` (round 2),
tracking sets `T_2/T_1/T_0` and `H^snp_2/H^snp_1/H^snp_0` (`main.tex:1631-1690`).
A term's per-term DISTANCE depends on HOW MANY snapping rounds it saw:
```
in H^snp_2 (still 2-local, 0 snaps):       ‖h^snp − h‖ = 0
in H^snp_1 (1-local, 1 snap, tex:1672):    ‖h^snp − h‖ ≤ 4η_2
2 snaps (2→1→0-local, tex:1676):           ‖h^snp − h‖ ≤ 4η_2 + 4η_1
```
The `.tex` is sloppy with `H_1` vs `H^snp_1` (`main.tex:1690`,
`paper/FINDINGS.md §E5`); the bookkeeping is load-bearing.

**Why evil.** A term that goes `2-local → 1-local` in round 1 and then `1-local →
0-local` in round 2 accumulates BOTH snap errors. A pipeline that places it in the
wrong set, or applies the wrong gap parameter (`η_1 ← η_2`, the schedule
mutation), gets the WRONG per-term error and may violate `216 ε^{1/6}` or break
exact commutation. The simplified `ε^{1/3}` overview (`main.tex:707-733`) assumes
EVERY degenerate term snaps to a multiple of identity in ONE round — the REAL
theorem needs the second round for terms that become 1-local, which is exactly the
`ε^{1/6}` (not `ε^{1/3}`) origin (`paper/FINDINGS.md §A1`).

**Which ops attacked.** `rac_snap_2local_{d,arb}` (snap a 2-local term to 1-local,
`thm:snapping-2-local-hamiltonian-term` tex:1570, cost `Σ_α Δ(A_s^{(α)}) ≤ 4η`);
`rac_snap_{d,arb}` (the per-component snapping lemma tex:1326); the round
bookkeeping in `rac_round_snap.c` (`T_2/T_1/T_0`); `lemma:double-extra-cheese`
(tex:1803, the multi-qubit pinch that gives the gapped terms their final error).

Predicted failure modes:
- `η_1 ← η_2` (wrong schedule) or skipping round 2: the doubly-snapped terms get
  the wrong error budget → bound or exact-commutation breaks RED.
- snap to `λ_min` instead of `λ_max` (the snapping-operator convention,
  `paper/FINDINGS.md §C2`): the 1-locality VALUE check and `‖h − ĥ_r‖ ≤ cost` go
  RED (the realized op-norm exceeds the `λ_max`-cost).
- dropping a Pauli-slot component when rebuilding `ĥ_r`: `‖h − ĥ_r‖` jumps above
  the cost (and above `4η`), RED.

**Expected correct behavior.** Each term's `‖ĥ_{i,j} − h_{i,j}‖` matches its round
budget (0, `4η_2`, or `4η_2 + 4η_1`), the snapped term is genuinely 1-local on the
surviving qubit (s-factor a multiple of identity), and the GENUINE op-norm
`‖h − ĥ_r‖` (an INDEPENDENT 4×4 LAPACKE eigensolve oracle) `≤ cost = Σ_α Δ ≤ 4η`.

**Generator** (`rac_adv_almost_1local(h, eta)`, `tests/rac_adversarial.h`). A 4×4
`h = A ⊗ B` whose second factor `B = diag(1 − eta/2, 1 + eta/2)` has gap EXACTLY
`eta` straddling the round-2 threshold `η_1`; the first factor `A = (I+Z)/2 =
diag(1,0)` is firmly gapped (gap 1). Evil knob: `eta` swept around
`η_1 = √(ε + 16 ε^{1/3})`. `eta = 0` REDUCTION: `B = I`, `h = A ⊗ I` is EXACTLY
1-local (the snapped target, the oracle).

**Why arb matters.** The snap-2-local cost ball CERTIFIES the double cost
(containment + tight radius) and the certified `‖h − ĥ_r‖` (arb 4×4 Hermitian
op-norm) `≤ cost ≤ 4η`, so the per-round error is provably bounded, not just
measured.

**Implementing tests.**
[`tests/test_snap_2local.c`](../../tests/test_snap_2local.c) (the snap
2-local → 1-local cost + 1-locality + tightness + double-vs-arb; mutations
`λ_max → λ_min` and drop-a-component both RED);
[`tests/test_snap.c`](../../tests/test_snap.c) (the per-component snapping-lemma
exact equality `‖X − S(X)‖ = Δ(X)`, the oracle that REJECTS a midpoint snap which
would give `Δ/2`); [`tests/test_double_cheese.c`](../../tests/test_double_cheese.c)
(the gapped terms' final error after pinching, property 2 bound
`4(κ_i/η_i + κ_j/η_j)` tex:1814-1815, property 1 exact commutativity);
[`tests/test_round.c`](../../tests/test_round.c) (the end-to-end pipeline exercising
all three sets, mutation "skip the second snapping round" RED); the corpus self-test
[`tests/test_adversarial.c`](../../tests/test_adversarial.c) (asserts the
second-factor gap `= eta` and the `eta = 0` 1-local reduction).

Knob sweep: `eta ∈ {η_1·2, η_1, η_1/2, 0}` for `ε ∈ {1e-2, 1e-4}`.

---

## Family 4 — The `ε = 0` exact-commuting oracle (zero-defect anchor)

### 4A. Already-commuting input must be left essentially unchanged

**Description.** When `ε = 0` the input terms already pairwise commute exactly;
the algorithm must leave them essentially unchanged and output exactly commuting
terms (CLAUDE.md Rule 6: "the exact-commuting oracle: when `ε = 0` the algorithm
must leave already commuting terms essentially unchanged"). This is the
zero-defect ANCHOR the evil sweeps of Families 1–3 perturb away from: every knob
sweep reduces to it continuously as the knob → 0.

**Why evil (by being the simplest).** It is the cheapest oracle and the one most
likely to catch a basic implementation error: a pipeline that gratuitously snaps a
gapped-but-commuting term, or pinches when no pinch is needed, fails here with
`‖ĥ − h‖ ≫ 0` even though nothing was wrong. At `ε = 0` the schedule gives
`η_2 = 0`, `η_1 = 0`, so NO snapping fires and the pinch is by a pivot that already
commutes with the term (the identity on `h`); the output must equal the input to
machine zero.

**Which ops attacked.** The full `rac_round_hamiltonian_{d,arb}`; the no-op
branches of pinch (pivot commutes ⇒ `P_A(B) = B`) and snap (`Δ = 0` ⇒ `S(B) = B`,
which snapping handles since it uses only `λ_max`, no eigenvector — `test_snap.c`
test (3)).

Predicted failure modes:
- a snap that fires on a `Δ = 0` term but writes `λ_min` (or a midpoint) instead
  of leaving it: `‖ĥ − h‖ ≠ 0`, RED.
- a pinch that does not recognize a commuting pivot and rotates the term: `ĥ ≠ h`,
  RED.

**Expected correct behavior.** `max ‖ĥ_I − h_I‖ ~ 0` (machine zero), and the
output exactly commutes (`max_pair ‖[ĥ_I, ĥ_J]‖ ≤ tol`).

**Why arb matters.** The `ε = 0` residual ball must be a tight UPPER BOUND near 0
(`paper/FINDINGS.md §C8`: a norm's enclosure of a zero value sits just above 0), not
a ball containing a spuriously-large value.

**Implementing tests.** [`tests/test_round.c`](../../tests/test_round.c) (EPS=0
ORACLE: exactly-commuting base → `Ĥ ≈ H`, err `~0`);
[`tests/test_round_large_m_scaling.c`](../../tests/test_round_large_m_scaling.c)
(`(d)` EPS=0 oracle on structured large-`m` bases);
[`tests/test_snap.c`](../../tests/test_snap.c) (degenerate `B = 3I, 2I`: `Δ = 0`,
`S(B) = B`, error 0, no abort); [`tests/test_pinch.c`](../../tests/test_pinch.c)
(commuting pivot ⇒ `P_A(B) = B`); the `ε = 0` / `r = 0` / `Δ = 0` reductions of
all five corpus generators in
[`tests/test_adversarial.c`](../../tests/test_adversarial.c).

---

## Family 5 — The two worked triangle examples (Rule-6 crown oracles)

### 5A. The CONCRETE triangle — explicit rounded terms (`main.tex:748-910`)

**Description.** The paper works a 3-qubit triangle end to end with explicit
`1/100` coefficients (`main.tex:826-830`), pivots `A_1 = X_1`, `A_2 = |0⟩⟨0|_2`,
`A_3 = X_3` (`main.tex:861/879/894`), and EXPLICIT rounded terms
(`main.tex:905-909`):
```
ĥ_{12} = X_1 ⊗ |0⟩⟨0|_2,   ĥ_{13} = X_1 ⊗ X_3,   ĥ_{23} = |0⟩⟨0|_2 ⊗ X_3
```
which commute exactly. The qubit-1/qubit-3 rewrites use `|0⟩⟨0| = (I+Z)/2`,
`|1⟩⟨1| = (I−Z)/2`, giving `(1/2)(X ± (1/100)Z)` components (`main.tex:869-871`,
`main.tex:885-888`); pinching in the `X` basis drops the `1/100 Z` pieces
(`paper/FINDINGS.md §A3`). This is the DEFINITIVE end-to-end ground truth — the one
result the paper hands us with explicit output matrices.

**Why evil (as an oracle).** It is the strongest cross-check (CLAUDE.md Rule 6): a
constant tuned to pass random inputs but wrong on the triangle is a future
incident (Rule 3). The MECHANICAL pipeline's Case-2b pivots give a valid but
DIFFERENT rounding than the hand-chosen example, so the test has two parts:
- PART (a) ALGORITHM: run the pipeline on the exact triangle, assert `Ĥ` commutes
  exactly and `‖ĥ − h‖ ≤ 216 ε^{1/6}` (the WEAKER theorem guarantees — the
  mechanical pivots differ, `paper/FINDINGS.md §A3`).
- PART (b) PUBLISHED-PIVOT ORACLE: INJECT `R_1 = X, R_2 = |0⟩⟨0|, R_3 = X` and
  assert the EXACT published terms to `~1e-12` + exact commutation.

**Which ops attacked.** The full pipeline + `lemma:double-extra-cheese` (the
multi-qubit pinch through the shared gapped pivots, `main.tex:1835`). Mutation
(`paper/FINDINGS.md`): pinch on the WRONG subsystem (swap pinch_first/pinch_second),
or `λ_min → λ_max` in the pinch projector → the published-pivot oracle breaks RED.

**Implementing tests.** [`tests/test_round.c`](../../tests/test_round.c)
(cross-check 1, both parts); [`tests/test_double_cheese.c`](../../tests/test_double_cheese.c)
(cross-check 5, the concrete triangle pivots + explicit terms);
[`tests/test_commutator_tri.c`](../../tests/test_commutator_tri.c) (the triangle
input commutator structure); the Julia oracle fixture
[`tests/oracle_triangle.inc.h`](../../tests/oracle_triangle.inc.h) and
[`tests/fixtures_triangle.inc.h`](../../tests/fixtures_triangle.inc.h)
(independent recomputation, C-vs-Julia agreement).

### 5B. The ABSTRACT triangle — both exact equalities at `η = √ε` (`main.tex:483-535`)

**Description.** The abstract triangle (`main.tex:483-535`,
`paper/FINDINGS.md §A3`, the SECOND oracle) realizes the gap-or-snap walk-through on
Pauli matrices:
1. `eq:almost-commuting-A-B` (`main.tex:508`): `‖[A_1^{(a)}, B_1^{(b)}]‖ ≤ ε` for
   all `a,b = 0,1,2,3` (the propagation, `thm:comm-propagates-down`).
2. THE PINCH EQUALITY (`thm:pinch` tex:1232, an EQUALITY not the overview's `≤` at
   tex:521; `paper/FINDINGS.md §A2`): `‖B − P_A(B)‖ = ‖[B,A]‖/Δ(A)`.
3. GAP OR SNAP, `η = √ε` (`main.tex:528-535`): GAPPED `Δ(A) ≥ η` → pinch,
   `‖B̂ − B‖ ≤ ε/η = √ε`; DEGENERATE `Δ(A) < η` → snap `A → λ_max(A) I`,
   `‖Â − A‖ = Δ(A) < η` (snapping lemma tex:1334, EXACT equality).

**Why evil (as an oracle).** The independent Julia oracle re-implements pinch/snap
FROM THE PAPER (`LinearAlgebra.eigen`, NOT a ccall); the C test re-checks the SAME
equalities through librac. Agreement of two INDEPENDENT realizations in two
LANGUAGES on the abstract-triangle Paulis is the cross-check; a divergence is a real
finding, not something to tune away. The oracle's generator ASSERTS its own
equalities to residual `0.0` before emitting, so a poisoned fixture cannot reach the
test.

**Implementing tests.**
[`tests/test_abstract_triangle.c`](../../tests/test_abstract_triangle.c) (13 checks:
the three equalities re-checked through `rac_2x2_pinch_d` / `rac_2x2_snap_d` /
`rac_2x2_gap_d` / `rac_2x2_commutator_norm_d`); the fixture
[`tests/oracle_abstract_triangle.inc.h`](../../tests/oracle_abstract_triangle.inc.h)
(the independent Julia recomputation).

---

## Family 6 — Large-`m` scaling for the global `216 m ε^{1/6}` bound

### 6A. The total bound grows linearly in `m` on structured topologies

**Description.** The global bound `‖Ĥ − H‖ ≤ 216 m ε^{1/6}` (`main.tex:1623`) is
linear in the number of terms `m`. The fast `test_round.c` sweep covers only SMALL
random graphs (3..6 qubits); this family verifies the two bounds AND exact
commutation on STRUCTURED large-`m` families where `m` grows past 128 terms on two
topologies (1D chains, 2D grids), `m` up to `~264`.

**Why evil.** A dimension/term-count-dependent constant hiding in the per-term
error (a constant `∝ m` smuggled into `216`) is invisible on any single small
instance; only a SWEEP in `m` on ≥2 topologies reveals it (the sibling's
"dimension sweep is the universality canary"). The construction must RESPECT the
hypothesis: build exactly-commuting structured bases (each edge diagonal in
`U_s ⊗ U_r`, sharing a qubit's `U_q`), add a small perturbation, MEASURE the actual
max pairwise commutator, and rescale until `≤ ε` (CLAUDE.md Rule 4: guarantee the
hypothesis, do not assume it).

**Which ops attacked.** The full `rac_round_hamiltonian_d` at scale; the per-term
and total certifiers; the O(m²) pairwise commutator scan (most pairs disjoint on a
chain/grid, so live work is O(m) overlapping pairs).

**Expected correct behavior.**
- PER-TERM: `max_I ‖ĥ_I − h_I‖ ≤ 216 ε^{1/6}`, empirical ratio `≤ 1`.
- TOTAL: BOTH the actual global op-norm `‖Ĥ − H‖` (lifted where the graph is small
  enough) AND the triangle-inequality surrogate `Σ_I ‖ĥ_I − h_I‖` are
  `≤ 216 m ε^{1/6}`.
- EXACT COMMUTATION: `max_pair ‖[ĥ_I, ĥ_J]‖ ≤ tol` over ALL overlapping pairs, at
  every `m`.
- EPS=0 ORACLE (Family 4 at scale): an exactly-commuting structured base is left
  essentially unchanged and the output exactly commutes.

Mutation (non-vacuity): drop the rescale loop (perturbation too large) → input
violates `‖[h_I,h_J]‖ ≤ ε` → the construction assert fires RED; or weaken the
theorem schedule → the per-term/total bound or exact commutation breaks RED.

**Implementing tests.**
[`tests/test_round_large_m_scaling.c`](../../tests/test_round_large_m_scaling.c)
(the structured `m`-sweep on chains + grids, marked slow `RAC_SLOW_TESTS`,
TIMEOUT 600).

Knob sweep: `m ∈ {8, 16, 32, 64, 128, 264}` on {1D chain, 2D grid}, `ε ∈ {0.5, 1e-2}`.

---

## Most at-risk pipeline stage

**Most at risk: the gapped-rounding step (STEP C/D pivot selection + multi-qubit
pinch, `lemma:double-extra-cheese` tex:1803).** It is the end of the pipeline,
depends on the `1/Δ(A)` pinch conditioning ([`nla.md`](nla.md) Family 1), selects a
gapped pivot per qubit at the `Δ ≷ η` boundary (Family 1A), and must make ALL terms
touching a qubit commute simultaneously via transitivity through the shared gapped
pivot. A wrong pivot (non-gapped, or the κ-vs-ratio misreading
`paper/FINDINGS.md §E2`) corrupts every term on that qubit.

**Second: the two-round snapping bookkeeping (`T_2/T_1/T_0`, Family 3).** The
per-term error depends on which set a term lands in (0, `4η_2`, or `4η_2 + 4η_1`);
the `.tex` notation slip `H_1` vs `H^snp_1` (`paper/FINDINGS.md §E5`) is a
transcription hazard, and the simplified `ε^{1/3}` overview vs the real `ε^{1/6}`
(`paper/FINDINGS.md §A1`) is the most likely place to quote the wrong headline rate.

**Anchoring oracles:** the `ε = 0` exact-commuting anchor (Family 4) must pass
perfectly before any evil instance is meaningful, and the two triangle examples
(Family 5) are the cross-language ground truth a tuned-but-wrong constant cannot
survive.
