# FINDINGS — paper issues for arXiv:2605.26096 (`paper/src/main.tex`)

Living log of `.tex` typos / notation slips, load-bearing subtleties, suspected
constant errors, and open questions. Skim before touching a new region; append
when you find a new one, and cite `paper/FINDINGS.md §Xn` from the source comment
where it bites. Severity: **typo** (cosmetic, no math impact) / **subtlety**
(load-bearing, easy to get wrong) / **suspected-error** (math/constant looks
wrong) / **open** (question for us / the authors).

Seeded from the maintainer's full read, then merged with the decomposition
workflow (6 shard agents + adversarial critic, run 2026-06-15). Every item below
was checked against the cited line. **None of these change the validity of the
main theorem**; the one load-bearing typo (§B1) is in a *statement* that the
downstream proof silently corrects.

---

## §A — Introduction & Technical Overview (L161–965)

**§A1 (subtlety).** The technical-overview sketch (L707–733) uses `eta=eps^(1/3)`,
a SINGLE snapping round, and reaches `O(eps^(1/3))` *only* under the explicit
simplifying assumption (L717) that every non-gapped term snaps all the way to a
multiple of identity. The real algorithm needs a SECOND snapping round (for terms
that become 1-local) and the headline rate is `eps^(1/6)`, constant 216
(`thm:transforming-hamiltonian`, L1601). Do not quote `eps^(1/3)` as the theorem.

**§A2 (subtlety / inequality-vs-equality).** The overview writes the pinch
distance as `||B̂-B|| <= ||[A,B]||/Delta(A)` (L523), but `thm:pinch` (L1232)
proves the EXACT EQUALITY `||B-P_A(B)|| = ||[B,A]||/Delta(A)`. The snapping bound
(L1333) is likewise an exact equality `= Delta(B)`. Use the equalities as exact
oracles.

**§A3 (oracle).** The concrete triangle (L748–910) is the definitive end-to-end
numerical oracle: inputs L826–830 (with `1/100` coefficients), pivots
`A_1=X_1, A_2=|0><0|_2, A_3=X_3` (L861/879/894), explicit rounded terms
`ĥ_{12}=X_1⊗|0><0|_2`, `ĥ_{13}=X_1⊗X_3`, `ĥ_{23}=|0><0|_2⊗X_3` (L905–909), which
commute exactly. The qubit-1/qubit-3 rewrites use `|0><0|=(I+Z)/2`,
`|1><1|=(I-Z)/2`, giving `(1/2)(X±(1/100)Z)` components (L869–871, L885–888);
pinching in the X basis drops the `1/100 Z` pieces. The abstract triangle
(L483–495) fixes the setup. This is the project's Rule-6 cross-check.
RESOLVED (bead rac-4ak.3): the abstract triangle (L483–535) is now a SECOND
oracle alongside the concrete one. `tools/oracle_abstract_triangle.jl` realizes
the gap-or-snap walk-through (eq:almost-commuting-A-B propagation L507–510, the
exact pinch equality `||B-P_A(B)||=||[B,A]||/Delta(A)` thm:pinch@1232, the snap
equality `||A-S(A)||=Delta(A)` snapping-lemma@1334, both arms of the η=√ε
decision L528–535) independently in Julia (no ccall), asserts both exact
equalities to residual 0.0 before emitting `tests/oracle_abstract_triangle.inc.h`,
which `tests/test_abstract_triangle.c` re-checks through librac (pinch/snap/gap),
13 checks green.

**§A4 (typo).** L491: `\hat{H} = \hat h_{1,2} + \hat h_{13} + \hat h_{1,3}`
repeats `\hat h_{1,3}`; the last term should be `\hat h_{2,3}` (and the subscript
style `\hat h_{13}` vs `\hat h_{1,3}` is inconsistent).

**§A5 (typo).** L732: "the pivot by with we pinch" — "by with" → "by which".

**§A6 (subtlety — gap convention).** `InformalContainment` (L281–283) uses the
ABSOLUTE energy gap `delta` with `delta >> m eps^(1/6)`; the formal
`corollary:NP-Containment` (L1898) uses the RELATIVE gap `gamma=delta/m` with
`gamma - 432 eps^(1/6) >= 1/poly(n)`. The constant doubles `216 -> 432` (both
thresholds move) and the `m`-scaling conversion is a slip hazard — re-derive when
implementing the corollary.

**§A7 (scope).** L536, L951 confirm: "gap or snap" and transitivity are
qubit-only and fail for `d>=3` (even `d=3`). Do not generalize the algorithm to
qudits.

---

## §B — Preliminaries (L966–1192)

**§B1 (LOAD-BEARING typo).** L1092, `fact:pauli-properties`: the printed Pauli
expansion `A = sum_a Tr[sigma^a A] sigma^a` is MISSING the `1/2`. Since
`Tr[sigma^a sigma^b] = 2 delta_{ab}` (stated one line above), the printed formula
reconstructs `2A`, not `A`. Correct: `A = (1/2) sum_a Tr[sigma^a A] sigma^a`. The
downstream proof of `algebra-fact-pauli-decomposition` (L1452–1454) derives
`Tr_r[(I⊗sigma^a) h] = 2 A_s^a` and divides by 2 correctly, so the math is fine,
but **any implementation MUST use the `1/2`**: `A^a = (1/2) Tr[sigma^a A]`.

**§B2 (subtlety — domain narrower than use).** `fact:op-norm-ptrace` (L1055) is
STATED for density operators `rho in D(H_{1,2})` (PSD, trace-1) and proved via
`||rho|| = max_{tau in D} Tr(rho tau)`. It is APPLIED at L1514 (in
`lem:opnorm-orthog-components`) to `T†T`, which is PSD but generally NOT trace-1.
The conclusion `||M|| >= (1/d2)||Tr_2 M||` holds for all Hermitian/PSD `M` by the
same homogeneous variational argument, but the cited hypothesis is strictly
narrower than the use. Implement/test the general-PSD version, not the
density-matrix version.

**§B3 (subtlety).** `defn:k-LH` (L1110): "2-local" = "non-identity on AT MOST 2
qubits", so terms may be 1-local or 0-local, and `E ⊆ [n]×[n]` technically
permits `i=j`. This is load-bearing for the `T_2/T_1/T_0` / `H^snp_{2,1,0}`
bookkeeping in the main theorem — do not assume every term is exactly 2-local.

**§B4 (note).** The KKR theorem (L1180) has NO `\label` (registry handle:
`thm:kkr`); it is an external baseline (no implementation). Its inline
gap-amplification exponent chase (L1183) checks out: `m'/k = m^100/m^99 = m =
m'^{0.01}`, so `(m'/k)^{-3} = m'^{-0.03}`.

**§B5 (typo cluster, cosmetic).** "respectfully" → "respectively" at L1027,
L1038, L1056; "folkore" → "folklore" at L1183; "commmon" (triple-m) → "common" at
L1191; mismatched norm delimiters `\| [B,C]||` at L1002, L1017.

---

## §C — Pinching / Snapping / Transitivity (L1195–1422)

**§C1 (subtlety — gapped precondition).** `def:pinching-operator` (L1207) and
`thm:pinch` (L1221) do not state `Delta(A)>0`, but pinching is only well-defined
(unique eigenprojectors) and only used when `A` is gapped (`Delta >= eta`).
Pinching a numerically degenerate `A` must be a LOUD failure, not a silent
divide-by-near-zero (CLAUDE.md Rule 4).

**§C2 (subtlety — convention sets the constant).** `def:snapping-operator`
(L1319) snaps to `lambda_max(X) I`, costing exactly `Delta(X)` (L1326). A midpoint
snap `((lambda_max+lambda_min)/2) I` would cost `Delta(X)/2` and could tighten the
headline 216. The paper's choice of `lambda_max` is a convention; the headline
constant is convention-dependent at this primitive. Not an error — a fidelity
note: match the paper (`lambda_max`) for reproducing 216.

**§C3 (typo).** L1407, `lem:transitivity-almost` statement: doubled
`Delta(B)=Delta(B)=lambda_max(B)-lambda_min(B) > xi`. Read once.

**§C4 (typo).** L1420, `lem:transitivity-almost` proof annotation:
`||A'|| = ||A|| + eps/xi` should be `<=` (triangle inequality). The displayed
inequality on the same line is correct; only the right-margin annotation is wrong.

**§C5 (typo, harmless).** `thm:pinch` (L1221) carries label prefix `thm:` but is a
`\begin{lemma}` (so `\Cref{thm:pinch}` renders "Lemma"). Registry lists
`kind=lemma`.

**§C6 (subtlety — don't conflate the two transitivity lemmas).** The EXACT
`lem:transitivity` (L1373) is consumed by `lemma:double-extra-cheese` (L1835). The
ROBUST `lem:transitivity-almost` (L1406) is consumed only by
`thm:transforming-hamiltonian` (L1757, L1768). Different consumers — keep them
distinct.

**§C7 (subtlety — `thm:pinch` finite-precision conditioning has TWO channels, not
one).** Implementation note for the double path (not a `.tex` issue; the paper's
equality `||B-P_A(B)|| = ||[B,A]||/Delta(A)`, L1232, is exact in exact arithmetic).
At small gap the double-path residual `| ||B-P_A(B)|| - ||[B,A]||/Delta(A) |` grows
like `~DBL_EPSILON/Delta(A)` (NOT `1/Delta^2`), and it does so through TWO
independent error channels — getting this wrong is an easy and load-bearing trap
(it was wrong in the first cut of `rac_pinch.h`, caught by adversarial review):
 - **LHS channel (rotation).** `P_A(B)` is built from the closed-form projector
   `Pi=(lambda_max I - A)/Delta` (the formula is in `src/rac_qubit2x2.c`, *derived
   from* the spectral decomposition at L980–985 — L980-985 does NOT print the
   closed form). The O(Delta) numerator is formed from O(1) entries, carrying
   O(DBL_EPSILON) absolute error → `~DBL_EPSILON/Delta` in `Pi`. **Active only when
   A is ROTATED** (off-diagonal `A01 != 0`); a diagonal pivot pinches EXACTLY.
 - **RHS channel (shift).** `||[B,A]||/Delta` is NOT immune. When `A = sI +
   (Delta/2) n·sigma` has an O(1) diagonal shift `s`, the commutator `[B,A]=BA-AB`
   cancels the O(1) `s`-terms to an O(Delta) result with O(DBL_EPSILON) cancellation
   error; dividing by Delta amplifies to `~DBL_EPSILON/Delta`. **Active whenever
   there is an O(1) shift, even for a DIAGONAL A.**
The residual collapses to the `DBL_EPSILON` floor (the near-threshold test would be
VACUOUS) ONLY when A is BOTH diagonal AND shift-free. So the **load-bearing
anti-vacuity element is the O(1) shift `s`, not the rotation.** The operating
envelope is `Delta(A) >> sqrt(DBL_EPSILON) ~ 1.5e-8` (keeps the equality to ~half
machine precision); the rounding pipeline satisfies it by construction (pivots
eta-gapped, eta_2=eps^{1/3}, eta_1<=5 eps^{1/6}, L1779, all >> 1.5e-8). The arb
path reports this honestly: its certified ball widens `~2^{-prec}/Delta`. Tested in
`tests/test_pinch.c` (`test_near_threshold_{double,arb,mechanism}`; the mechanism
test isolates each channel). Carry this forward to Layer 2, where near-degenerate
gapped pivots recur (`lem:transitivity`, `def:gapped-pauli-decomp`). (rac-bsi.5)

**§C8 (subtlety — certified `arb_sqrt` returns `nan +/- inf` on a zero-straddling
ball; use `arb_sqrtpos` for a quantity known `>= 0`).** Implementation note for the
arb path (not a `.tex` issue). An operator/commutator norm is computed as
`||C|| = sqrt(lambda_max(C^dag C))`, and `lambda_max` of a 2x2 Hermitian goes
through the closed-form gap `r = sqrt((a-d)^2 + 4|b|^2)` (`main.tex:984`). BOTH
sqrt arguments are MATHEMATICALLY `>= 0` (a length, a norm), but their CERTIFIED
arb enclosures can dip slightly below 0 when the true value is (near) ZERO — and
FLINT's `arb_sqrt` returns `nan +/- inf` whenever its input ball has a negative
lower bound (strict real-sqrt semantics). This bites exactly `lem:transitivity`'s
residual `||[A,C]||`, whose conclusion is `[A,C] = 0`: the residual ball came back
`nan +/- inf` and every downstream certification (containment, tight radius) was
vacuous. FIX: `arb_sqrtpos`, which takes the sqrt of the ball's NONNEGATIVE part
(returns `[0, sqrt(ubound)]` on a zero-straddler) — the certified-correct primitive
for a provably-nonnegative quantity. In `src/rac_transitivity_arb.c` we compute the
commutator op-norm on the HERMITIAN `iC` (`C = [A,B]` is anti-Hermitian, `iC`
Hermitian, `||C|| = ||iC||`) via the closed form with `arb_sqrtpos` for `r`, which
ALSO avoids the `C^dag C` entry-squaring that drove magnitudes to `~1e-30`. With
this, the worst certified residual radius over 1000+ seeds is `~2.3e-15` (vs `inf`
before). NOTE: a norm's enclosure of a zero value sits JUST ABOVE 0, so its ball
need not literally CONTAIN 0; the faithful certified statement of `[A,C]=0` is a
tight UPPER BOUND (`<= 1e-12`), which `tests/test_transitivity.c` asserts.
WARNING: the SAME latent `arb_sqrt`-of-`opnorm(M^dag M)` pattern lives in
`src/rac_commutator_tri_arb.c` and `src/rac_simdiag_arb.c`; it is harmless THERE
only because those inputs have non-zero norms (the tri-bound is on non-commuting
inputs; simdiag uses the commutator only inside an `arb_gt` tolerance test, where a
`nan` falls through as "not provably greater"). Any future routine that RETURNS a
norm which can be genuinely zero must use `arb_sqrtpos`. (rac-iu1.4)

**§C8 ROOT FIX (rac-iu1.13).** Fixed at the Layer-0 source: `herm_sr_arb` in
`src/rac_qubit2x2_arb.c` now uses `arb_sqrtpos` for the gap radicand
`r=sqrt((a-d)^2+4|b|^2)` — the single site feeding `rac_2x2_gap_arb`,
`rac_2x2_opnorm_herm_arb`, `rac_2x2_herm_eig_arb` and thus every arb consumer.
`arb_sqrtpos` is byte-identical to `arb_sqrt` on any ball with a nonnegative lower
bound (verified), so no non-degenerate output moved; it only clamps the
zero-straddle. KEY skepticism point (Rule 2): a degenerate matrix built from EXACT
doubles (`rac_2x2_d_to_acb_mat(c·I)`) has the EXACT zero ball `[0±0]` (lower bound
0), which `arb_sqrt` already handles — it does NOT discriminate the bug. The real
§C8 trigger is an INEXACT ball straddling the degenerate point (`a≈d`, `b≈0`,
radii exceeding the midpoints), as an upstream pinch/commutator residual produces;
the regression test (`test_qubit2x2.c::test_degenerate_arb_finite`) builds such
`acb_mat` entries directly. The three consumer workarounds (`rac_transitivity_arb`,
`rac_transitivity_almost_arb`, `rac_commutator_tri_arb`/`rac_simdiag_arb`) are now
REDUNDANT and could be simplified back to the frozen primitive (optional, untracked
cleanup). (rac-iu1.13)

**§C9 (subtlety — the `ε/ξ` self-term in `lem:transitivity-almost` is proof slack,
not tight for qubits).** `lem:transitivity-almost` (L1410) bounds `||[A,C]|| ≤
(2ε/ξ)(||A||+||C||+ε/ξ)`. The trailing `+ε/ξ` enters the proof only via
`||A'|| ≤ ||A||+ε/ξ` (the pinched `A'=P_B(A)`, triangle ineq; cf. §C4). Empirically,
for 2×2 Hermitian `A,B,C` it is genuine SLACK that no input forces: over 2×10^7
aggressively-adversarial qubit triples (incl. `||A||,||C|| ~ ε/ξ`), `||[A,C]||`
never exceeds even the REDUCED bound `(2ε/ξ)(||A||+||C||)` — max ratio `0.895`. So
the faithful non-vacuity oracle for the self-term is the EXACT-FORMULA equality
(`bound == (2ε/ξ)(||A||+||C||+ε/ξ)`), NOT a "reduced-bound violation" witness (which
cannot exist for `d=2`). The paper's bound is still correct (an upper bound); it is
just not tight at this primitive in the qubit case. Tested in
`tests/test_transitivity_almost.c`. (rac-iu1.6)

---

## §D — Local-to-Global framework (L1424–1596)

**§D1 (typo).** `thm:comm-propagates-down`: statement (L1541) and concluding
inequality (L1563) write capital `H_{s,r}`, `H_{s,q}` where the rest uses
lowercase `h_{s,r}`, `h_{s,q}`. Same objects, case slip.

**§D2 (= §B2).** `lem:opnorm-orthog-components` proof (L1514) invokes
`fact:op-norm-ptrace` on `T†T` (PSD, non-trace-1) though that fact is stated for
density operators. Holds by homogeneity; restate the fact for general PSD when
implementing.

**§D3 (subtlety — assert the load-bearing form).** `thm:snapping-2-local-...`
gives `<= 4 eta` as a sum of four strict `< eta` gaps, so it is actually strict
and loose. Certification should assert the load-bearing `<= 4 eta` (the form the
main theorem propagates), not the tighter `sum_a Delta`.

**§D4 (typo).** L1587: unbalanced parenthesis in the snapped-term display
(extra trailing `)`); L1581–1582 write `A_s^{alpha}` without the `(alpha)`
parenthesization used elsewhere. Cosmetic. `def:gapped-pauli-decomp` (L1471) is
phrased self-referentially ("eta-gapped ... is eta-gapped") but unambiguous.

---

## §E — Main rounding theorem (L1598–1875)

**§E1 (subtlety — constant chase, VERIFIED).** Re-derive rather than trust:
- `eta_2 = eps^(1/3)`, so `24 eps_2/eta_2^2 = 24 eps^(1/3) <= 24 eps^(1/6)`
  (since `eps<=1`); this 2-local arm equals `192 eps^(1/3)` after the `*8`, TIGHT
  at `eps=1` (ratio exactly 1.000).
- `eps_1 = eps + 16 eps^(1/3)`, `eta_1 = sqrt(eps_1) <= 5 eps^(1/6)`, so
  `eps_1/eta_1 = eta_1 <= 5 eps^(1/6)`; the 1-local arm `8 eta_1 <= 40 eps^(1/6)`.
- Pinch error `8 max{...} <= 192 eps^(1/6)` (L1777).
- Term error `192 eps^(1/6) + 4 eta_2 + 4 eta_1 <= 192+4+20 = 216 eps^(1/6)`
  (L1794); max total ratio `0.984` at `eps=1`.
- NP reduction doubles to `gamma' = gamma - 432 eps^(1/6)` (L1882) — both `a` and
  `b` move by `216 m eps^(1/6)`.
These are the inequalities the numerical certification asserts.

**§E2 (subtlety — kappa vs ratio).** Case 2b sets `kappa_i = 24 eps_2/eta_2`
(single `eta_2`, L1735); property 3 (L1719) and the final bound (L1777) use
`24 eps_2/eta_2^2`. Consistent: with `zeta_i = eta_2`, the RATIO
`kappa_i/zeta_i = 24 eps_2/eta_2^2`. Easy to misread.

**§E3 (subtlety — side conditions).** Load-bearing implicit hypotheses, both met
for `eps<=1` (since `eta_2=eps^(1/3)`): `eta_2 <= 6` (L1755, for
`4 eps_2 <= 24 eps_2/eta_2`) and `eps_2 <= eta_2` (L1772, to apply
`lem:transitivity-almost` with the simplified `6 eps/xi` form). Assert if a caller
could pass `eps>1`.

**§E4 (typo — cross-ref + tag reuse).** L1873, `lemma:double-extra-cheese`: "This
proves `eq:rounding-error`" points to the main theorem's GLOBAL bound (L1623); the
lemma actually proves `eq:cheese-rounding-error` (L1815). Also, the proof reuses
the label `eqn:extra-cheese-decomp` via `\tag` (L1838) for a different
decomposition than where it is defined (L1824–1825). And L1865 writes bare `eta`
for `eta_j`.

**§E5 (typo, cosmetic).** L1690–1691: bare `H_1` (×3) should be `H^snp_1`. L1651:
`_i` should be `_{i,j}`. L1706: "By the assumption athat" → "that".

**§E6 (naming).** `lemma:double-extra-cheese` (L1803) is the "multi-qubit pinching
lemma" (the "extra cheese" is whimsy, no math content): pinching each qubit by its
gapped pivot makes all terms commute (via `thm:pinch` + EXACT `lem:transitivity`
through the shared pivot) at cost `4(kappa_i/eta_i + kappa_j/eta_j)`. NB: its
parameter `eta_i` is bound to the main theorem's `zeta_i` at the call site
(L1776–1777) — a symbol rebinding to track.

---

## §F — Applications (L1877–1989)

**§F1 (subtlety — scope, external).** Out of implementation scope (rely on, do not
reprove): `thm:clh-in-np` (Bravyi–Vyalyi), `prop:continuity` (Capel 2025),
Solovay–Kitaev/Dawson–Nielsen (inside `lem:com-ham-fast`), Low–Wiebe
interaction-picture (in the sim sketch), Watrous Thm 6.12 (pinch contractivity,
used in `lemma:double-extra-cheese`). KKR (L1180) is a contrast baseline, not a
dependency.

**§F2 (suspected — range mismatch).** `thm:aclh-to-clh-reduction` (L1882) states
`0 <= eps <= 1`, but `thm:transforming-hamiltonian` (L1606) requires
`0 < eps <= 1`. The `eps=0` case is the trivial identity rounding (`gamma'=gamma`),
so harmless, but the ranges do not align.

**§F3 (subtlety — looseness).** Proof L1892 writes `gamma' <= (b'-a')/m` then sets
`gamma' = gamma - 432 eps^(1/6)`; with `a'=a+216m eps^(1/6)`, `b'=b-216m eps^(1/6)`
the relation is an EQUALITY `(b'-a')/m = gamma - 432 eps^(1/6)`. The `<=` only
weakens the promise (harmless).

**§F4 (subtlety — budget split).** Gibbs reduction (L1935, unlabeled; handle
`thm:gibbs-reduction`) instantiates `prop:continuity` with `delta/2`, so the
condition is `216 m eps^(1/6) <= ln(1+delta/2)/2beta` (L1938) and the
Capel-step error is `<= delta/2`; the split `delta/2 + delta/2 = delta` is tight.
Track the three `delta`'s (outer, inner `delta/2`, log argument) distinctly. The
eq label `eq:paramrters` (L1937) is a typo for "parameters".

**§F5 (subtlety — sketch caveats).** `sketch:ham-sim` (L1975): asserts
`||H'|| = alpha_A <= m` without derivation; the rigorous bound is
`m(1 + 216 eps^(1/6))` (the speedup depends only on `alpha_B <= 216 m eps^(1/6)`,
so harmless). The whole complexity claim assumes a block encoding of `Delta/alpha_B`
exists with gate cost `T_block` (left as a parameter), which sits outside the
explicit-classical-input model the rounding needs — the oracle-vs-explicit
mismatch is acknowledged at L1975. Typos: "computed form" → "from" (L1964),
"operartor norm" (L1972), "we use can use" (L1956).

---

## Open questions

**§O1.** How tight is `216`, and is the `eps^(1/6)` exponent observed empirically,
or is a better exponent achievable on structured inputs? (Discussion open
question, L956.) The constant chase is tight at `eps=1` (§E1) but that is the
boundary; the small-`eps` regime is what matters. A certification experiment, not
a paper error.

**§O2.** `def:snapping-operator` snaps to `lambda_max I` (§C2). Does a midpoint
snap measurably tighten the end-to-end constant on random/adversarial inputs
without breaking any downstream bound? Worth an audition (CLAUDE.md Law 4) once
the implementation exists — but reproduce the paper's `lambda_max` first.
