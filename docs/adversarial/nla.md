# Adversarial NLA / finite-precision catalog — rounding-almost-commuting

**Internal developer notes — not user documentation.**

**Scope.** Numerical-linear-algebra and finite-precision adversaries for the
rounding operation set: spectral-gap conditioning, certified-`sqrt` zero
straddles, degenerate-pivot fail-loud. The rounding-algorithm-specific half (the
gap-or-snap branch, the locality cascade, the `ε` hypothesis boundary, the
triangle oracles) is the companion catalog [`domain.md`](domain.md); do not
duplicate it here. This file is pure finite precision: where the `double` path and
the certified `arb` path diverge, and where a norm/length whose true value is zero
breaks a naive `sqrt`.

**Rounding ops referenced throughout** (from `include/rac/` and the implemented
`src/`):

- `rac_2x2_herm_eig_{d,arb}` — closed-form `2×2` Hermitian eigendecomposition
  (the gap radicand `r = √((a−d)² + 4|b|²)`, `main.tex:984`); asserts `Δ > 0`.
- `rac_2x2_gap_{d,arb}` — spectral gap `Δ(A) = |λ_max − λ_min|`.
- `rac_2x2_opnorm_herm_{d,arb}` — Hermitian `2×2` operator norm `max|λ|`.
- `rac_2x2_commutator_norm_{d,arb}` — `‖[A,B]‖` via the singular-value form
  `√(λ_max(C†C))` on `C = [A,B]` (arb uses `iC` Hermitian).
- `rac_2x2_pinch_{d,arb}` — `P_A(B) = ΠBΠ + (I−Π)B(I−Π)`, the closed-form
  projector `Π = (λ_max I − A)/Δ` (derived from `main.tex:980-985`).
- `rac_2x2_snap_{d,arb}` — `S(X) = λ_max(X) I` (uses only `λ_max`, no eigenvector).
- `rac_opnxn_opnorm_herm_d` — `n×n` Hermitian op-norm (LAPACKE), the independent
  `4×4` oracle for the lifted `‖h − ĥ‖`.

**Notation.** `‖·‖` = operator norm unless specified. "Ball blow-up / widening" =
the arb radius grows under `1/Δ` conditioning until it can no longer certify a
tolerance, an honest abort (contrast a `double` returning silent garbage). "Zero
straddle" = a ball whose midpoint is `~0` but whose radius pushes the lower bound
below 0. The build is `-ffp-contract=off` (C11/no-extensions), the regime where
the conditioning laws below are clean (`paper/FINDINGS.md §C7`).

---

## Family 1 — Near-singular pinch denominator `1/Δ(A)`

### 1a. The `thm:pinch` exact equality under a shrinking gap (`main.tex:1232`)

**Math.** `thm:pinch` (`main.tex:1229-1234`) is the EXACT EQUALITY
```
‖B − P_A(B)‖ = ‖[B,A]‖ / Δ(A)        (main.tex:1232)
```
— an equality, not the technical-overview's `≤` at `main.tex:521`
(`paper/FINDINGS.md §A2`). The `1/Δ(A)` denominator is the hazard the paper itself
flags (`main.tex:524`: "if the eigenvalues of `A` are extremely close ... the
spectral gap `Δ(A)` can be vanishingly small, thereby causing the distance ... to
blow up"). In exact arithmetic the double-path residual
```
R(Δ) = | ‖B − P_A(B)‖ − ‖[B,A]‖/Δ(A) |
```
is identically 0; in IEEE double it is conditioned by `1/Δ(A)`, so
`R(Δ) ~ DBL_EPSILON/Δ` — the BENIGN LINEAR law, NOT the quadratic `~DBL_EPSILON/Δ²`
a naive squared conditioning would give (`paper/FINDINGS.md §C7`).

**Why it is evil.** The residual collapses to the `DBL_EPSILON` floor — making any
near-threshold pinch test VACUOUS — UNLESS the pivot is BOTH rotated AND shifted.
There are two independent error channels, and getting this wrong is load-bearing
(it was wrong in the first cut of `rac_pinch.h`, caught by adversarial review):

- **RHS division channel (the O(1) diagonal SHIFT `s`).** When
  `A = sI + (Δ/2) n·σ` has an O(1) shift, forming `[B,A] = BA − AB` cancels the
  O(1) `s`-terms to an O(Δ) result carrying O(DBL_EPSILON) cancellation error;
  dividing the closed equality by Δ amplifies it to `~DBL_EPSILON/Δ`. ACTIVE even
  for a DIAGONAL pivot. This is the LOAD-BEARING channel.
- **LHS rotation channel (the closed-form projector `Π = (λ_max I − A)/Δ`).** When
  `A` is ROTATED its O(Δ) off-diagonal numerator, formed from O(1)-scaled entries,
  carries O(DBL_EPSILON) error /Δ. But a shift-free rotated pivot (all entries
  O(Δ)) keeps the residual at the `~DBL_EPSILON` floor: rotation ALONE does not
  blow up. So the anti-vacuity element is the O(1) SHIFT, not the rotation
  (`paper/FINDINGS.md §C7`).

**Rounding ops attacked.** `rac_2x2_pinch_{d,arb}` (the projector `Π`),
`rac_2x2_commutator_norm_{d,arb}` (the `[B,A]` cancellation), and through them
every pinch in the pipeline (`lemma:double-extra-cheese`, STEP D of the rounding;
the gapped Case-2b pivots of `thm:transforming-hamiltonian`).

**Generator recipe** (`rac_adv_small_gap(A, g)`, `tests/rac_adversarial.h`).
```
A = s·I + (g/2)·(cos(2t)·Z + sin(2t)·X),   s = 1/2,  t = π/8
  = [[ s + (g/2)cos2t,  (g/2)sin2t ],
     [ (g/2)sin2t,      s − (g/2)cos2t ]],   Δ(A) = g  EXACTLY
```
Both anti-vacuity channels are live (O(1) shift `s = 1/2`, rotation `t = π/8`).
Evil knob: `g`. Sweep `g = 10^k` for `k = 0, −1, …, −7` (≥6 decades): `g ~ O(1)`
is MILD (well-conditioned); `g ↓ √DBL_EPSILON ≈ 1.5e-8` is LETHAL (the equality
holds to only `~DBL_EPSILON/g ≈` half machine precision — the §C7 envelope edge).

**Expected correct behavior.** The double residual `R(g)` grows as the BENIGN
linear `~DBL_EPSILON/g` (asserted as the growth LAW across the sweep, not a single
value, in `test_pinch_conditioning_stress.c`). The arb ball WIDENS as
`~2^{−prec}/g` (the same `1/Δ` conditioning, honestly reported) and REMAINS A
VALID ENCLOSURE: the two sides' balls overlap, each contains the double value. The
rounding pipeline never enters the danger zone — its pivots are `η`-gapped with
`η_2 = ε^{1/3}` and `η_1 ≤ 5 ε^{1/6}`, both `≫ 1.5e-8` (`main.tex:1779`).

**Why arb matters.** A `double` pinch at `g = 1e-9` returns a plausible matrix with
no warning; the arb ball reports its true `~1e-9/2^{−prec}` width, so a caller can
escalate precision or recognize the result is uncertified. The arb path does not
silently lie under a small gap.

**Implementing tests.**
[`tests/test_pinch_conditioning_stress.c`](../../tests/test_pinch_conditioning_stress.c)
(the standalone ≥6-decade growth-law sweep; `test_channel_rhs_division`,
`test_channel_lhs_rotation` isolate the two channels; `test_arb_ball_widening`
certifies the widening law + enclosure validity);
[`tests/test_pinch.c`](../../tests/test_pinch.c)
(`test_near_threshold_{double,arb,mechanism}`, the single near-threshold POINT in
the pinch oracle); the corpus self-test
[`tests/test_adversarial.c`](../../tests/test_adversarial.c) asserts
`Δ(A) = g` exactly and that `A` is both shifted (trace `= 2s = 1 ≠ 0`) and rotated
(off-diagonal `≠ 0`).

### 1b. Degenerate pivot `Δ(A) = 0` — the fail-loud floor (`paper/FINDINGS.md §C1`)

**Math.** Pinching requires a gapped pivot: `def:pinching-operator` (`main.tex:1207`)
and `thm:pinch` (`main.tex:1221`) only make sense for `Δ(A) > 0` (the eigenbasis
of a `2×2` Hermitian is unique only when the two eigenvalues differ;
`paper/FINDINGS.md §C1`). At `Δ(A) = 0` the projector `Π = (λ_max I − A)/Δ` is a
`0/0`.

**Why it is evil.** This is the extreme below-envelope case of Family 1a: a naive
implementation divides by a numerically-zero denominator and returns `inf`/`nan`
or silent garbage. The correct behavior is a LOUD abort (CLAUDE.md Rule 4: "A
pinch by an operator whose gap is numerically zero is a loud error, not a
divide-by-near-zero").

**Rounding ops attacked.** `rac_2x2_pinch_d` (aborts forming `Π`),
`rac_2x2_herm_eig_d` (asserts `Δ(A) > 0`, `paper/FINDINGS.md §C1`), and the corpus
generator `rac_adv_small_gap` itself (refuses `g ≤ 0`).

**Generator recipe.** `rac_adv_small_gap(A, 0)` → refused; or any multiple of
identity `c·I` (`Δ = 0`). Distinguish from the SNAP path, which is defined at
`Δ = 0` (it uses only `λ_max`, no eigenvector; `S(c·I) = c·I`, error 0 — see
`test_snap.c` test (3)).

**Expected correct behavior.** A loud abort pinning the reason (the gap
precondition), NOT a silent `nan`. The arb path's `Δ(A) = 0` enclosure is the EXACT
zero ball `[0 ± 0]`; the routine must not proceed to divide.

**Implementing tests.**
[`tests/test_pinch_conditioning_stress.c`](../../tests/test_pinch_conditioning_stress.c)
(the SUB-ENVELOPE fail-loud, asserted via the fork+SIGALRM watchdog
[`tests/rac_watchdog.h`](../../tests/rac_watchdog.h), pinning the abort reason by
needle); [`tests/test_pinch.c`](../../tests/test_pinch.c) (`test_degenerate_doc`
documents the guard as intended behavior, not exercised as a passing ctest).

---

## Family 2 — Zero-straddling certified `sqrt` (`paper/FINDINGS.md §C8`)

### 2a. `arb_sqrt → nan ± inf` on a norm whose true value is (near) zero

**Math.** Every arb norm routine in this repo ends in a `sqrt` of a
MATHEMATICALLY-NONNEGATIVE quantity — the `2×2` gap radicand
`r = √((a−d)² + 4|b|²)` (`main.tex:984`), and the singular-value norm
`‖M‖ = √(λ_max(M†M))` (`main.tex:970-973`). Both are lengths/norms, so `≥ 0`; but
their CERTIFIED arb enclosure can dip below 0 when the true value is (near) ZERO,
and FLINT's plain `arb_sqrt` returns `nan ± inf` whenever its input ball has a
negative lower bound (strict real-`sqrt` semantics). The repo-wide fix is
`arb_sqrtpos` (sqrt of the ball's nonnegative part: `[0, √ubound]` on a
straddler — finite, tight, still containing the truth).

**Why it is evil.** This bit exactly `lem:transitivity`'s residual `‖[A,C]‖`, whose
conclusion is `[A,C] = 0`: the residual ball came back `nan ± inf` and every
downstream certification (containment, tight radius) was VACUOUS (it never failed
loud — it just propagated `nan`). SKEPTICISM point (`paper/FINDINGS.md §C8 ROOT
FIX`, Rule 2): a degenerate matrix built from EXACT doubles
(`rac_2x2_d_to_acb_mat(c·I)`) has the EXACT zero ball `[0 ± 0]` (lower bound 0),
which plain `arb_sqrt` ALREADY handles — it does NOT discriminate the bug. The REAL
§C8 trigger needs an INEXACT ball STRADDLING the degenerate point: `a ≈ d`, `b ≈ 0`
with radii EXCEEDING the tiny midpoints, so `(a−d)² + 4|b|²` has midpoint `~1e-36`
but radius `~1e-30` and hence a NEGATIVE lower bound — as an upstream
pinch/commutator residual actually produces.

**Rounding ops attacked** (the consumer SITES, each fed the same zero-straddling
enclosure):

- `rac_2x2_opnorm_herm_arb`, `rac_2x2_gap_arb` (via `herm_sr_arb` → the gap
  radicand `r`).
- `rac_transitivity_residual_arb` (via `commutator_norm_arb` → `r`).
- `rac_commutator_tri_arb` (`herm_lambda_max_psd_arb` + outer, two `sqrtpos`).
- `rac_simdiag_arb` (the commutator norm on the COMMUTING pair).

**Generator recipe** (`rac_adv_near_commuting(A, B, r)`, `tests/rac_adversarial.h`,
plus direct straddle-ball construction for the arb sites).
```
A = Z = diag(1, −1),   B = Z + r·X = [[1, r], [r, −1]]
[A,B] = [Z, r·X] = r·[Z,X] = r·(2iY),   so ‖[A,B]‖ = 2r  EXACTLY
```
Evil knob: `r ≥ 0`. `r ~ O(1)` is MILD (a genuinely non-zero, well-separated
commutator norm); `r → 0` is LETHAL (the norm ball collapses onto 0, the §C8
straddle). `r = 0` REDUCTION: `B = Z = A`, `[A,B] = 0` EXACTLY (the exact-commuting
oracle). For the arb sites, build the `acb_mat` entries DIRECTLY with straddling
balls (`build_straddle_herm` in the driver), never through the exact double
bridge, so the lower bound is genuinely negative.

**Expected correct behavior.** Each site returns a FINITE ball (`arb_is_finite`),
AND a VALUE: for a norm of a (near-)ZERO quantity the faithful certified statement
is a tight UPPER BOUND `≤ 1e-12` (`paper/FINDINGS.md §C8`: an operator norm's
enclosure of a zero value sits JUST ABOVE 0, so its ball need not literally CONTAIN
0; `[A,C] = 0` is certified as `‖[A,C]‖ ≤ 1e-12`), and for a norm of an O(1)
quantity the ball tightly encloses the truth. The worst certified residual radius
over 1000+ seeds is `~2.3e-15` (vs `inf` before the fix).

**Why arb matters.** This is an arb-path-only bug: the `double` path computes a
plain `0.0` here and never hits it. The whole point of the certified path is to
return a valid enclosure of a provably-nonnegative norm; `arb_sqrtpos` is the
certified-correct primitive for that.

**Implementing tests.**
[`tests/test_arb_sqrt_zero_straddle.c`](../../tests/test_arb_sqrt_zero_straddle.c)
(the dedicated cross-cutting driver: sites S1–S5 each asserted finite + valued
under straddling balls; the mutation revert `arb_sqrtpos → arb_sqrt` flips them to
`nan ± inf`); [`tests/test_qubit2x2.c`](../../tests/test_qubit2x2.c)
(`test_degenerate_arb_finite`, the focused Layer-0 regression at `herm_sr_arb`);
the corpus self-test [`tests/test_adversarial.c`](../../tests/test_adversarial.c)
(arb cross-check that `commutator_norm_arb` does not return `nan ± inf` as
`r → 0`); [`tests/test_transitivity.c`](../../tests/test_transitivity.c) and
[`tests/test_transitivity_almost.c`](../../tests/test_transitivity_almost.c) (the
`lem:transitivity` residual where §C8 first bit).

---

## Family 3 — Saturated commutator `‖[A,B]‖ = ε` (the hypothesis floor)

### 3a. Maximally-non-commuting `2×2` pair (`main.tex:993`)

**Math.** The algorithm's input hypothesis is `‖[h_I,h_J]‖ ≤ ε` (`main.tex:993`,
operator norm). For `2×2` the commutator of two unit-norm Hermitians is maximized
by the anticommuting Paulis: `[X,Y] = 2iZ`, so `‖[X,Y]‖ = 2` (`main.tex:989-991`).
Scaling `X` by `ε/2`:
```
A = (ε/2)·X = [[0, ε/2], [ε/2, 0]],   B = Y = [[0, −i], [i, 0]]
‖[A,B]‖ = ‖[(ε/2)X, Y]‖ = (ε/2)·‖[X,Y]‖ = ε   EXACTLY
```
with `‖A‖ = ε/2` and `‖B‖ = 1`, both `≤ 1` (the paper's unit-norm regime,
`main.tex:1110`).

**Why it is evil.** It SATURATES the hypothesis: the commutator budget is exactly
spent, the tightest input for any routine that assumes `ε`-almost-commutation. A
routine that secretly needs `‖[A,B]‖ < ε` (strict) rather than `≤ ε`, or that has
hidden slack, shows it here. This is the finite-precision/exactness floor of the
hypothesis; the ALGORITHM-LEVEL `ε`-boundary behavior (per-term error approaching
`216 ε^{1/6}` as `ε → 1`) is the companion [`domain.md`](domain.md) Family 2.

**Rounding ops attacked.** `rac_2x2_commutator_norm_{d,arb}` (must report exactly
`ε`); the input-hypothesis assertions in the rounding drivers (every cross-check
builds an `ε`-almost-commuting `H` and asserts `‖[h_I,h_J]‖ ≤ ε` before rounding,
CLAUDE.md Rule 4).

**Generator recipe** (`rac_adv_maxcomm(A, B, eps)`, `tests/rac_adversarial.h`).
Evil knob: `eps ∈ [0, 2]` (`eps ≤ 2` keeps `‖A‖ = ε/2 ≤ 1`). `eps = 0` REDUCTION:
`A = 0`, `[A,B] = 0` exactly (the exact-commuting oracle).

**Expected correct behavior.** `‖[A,B]‖` is reported as exactly `ε` (to `~1e-14`
double, to a tight certified ball arb); the rounding pipeline accepts the
saturating input and still delivers `216 ε^{1/6}` + exact commutation.

**Why arb matters.** At the exact saturation point the certified ball must contain
`ε` with a tight radius, confirming the hypothesis is met (not merely measured and
clamped).

**Implementing tests.** The corpus self-test
[`tests/test_adversarial.c`](../../tests/test_adversarial.c) asserts
`‖[A,B]‖ = ε` exactly at MILD and LETHAL `ε` (mutation: scale `X` by `ε` instead
of `ε/2` → `‖[A,B]‖ = 2ε ≠ ε` → RED); the saturated pair feeds the boundary
fixtures in
[`tests/test_adversarial_fixtures.c`](../../tests/test_adversarial_fixtures.c).

---

## Finite-precision fragility assessment (most-at-risk numerical primitive)

**Most fragile: `rac_2x2_pinch` via the `1/Δ(A)` denominator.** Attacked by
Family 1 (and, at the algorithm level, by `domain.md` Family 1's `Δ ≷ η`
straddle). The `thm:pinch` equality is exact in exact arithmetic but conditions as
`~DBL_EPSILON/Δ`; the operating envelope `Δ ≫ √DBL_EPSILON ≈ 1.5e-8` is the wall.
The pipeline stays well inside it by construction (`η_2 = ε^{1/3}`,
`η_1 ≤ 5 ε^{1/6}`), so the danger is a CALLER passing a sub-envelope pivot, which
must fail loud (Family 1b), not the pipeline itself.

**Second: the arb `sqrt`-of-a-near-zero-norm pattern.** Attacked by Family 2. The
fix `arb_sqrtpos` is now at the Layer-0 source (`herm_sr_arb`,
`paper/FINDINGS.md §C8 ROOT FIX`); any FUTURE arb routine that RETURNS a norm which
can be genuinely zero must use it. The `double` path never hits this — it is a
certified-path-only hazard, and the test that catches it must build INEXACT
straddling balls, not exact-double degeneracies.

**Anchoring fact:** the `double` path is the `prec = 53` ANCHOR and the arb path at
`prec = 53` must AGREE with it (the primary cross-check), EXCEPT precisely where
the double path is wrong (Family 1 near-threshold, Family 2 zero-straddle), where
the arb path is correct and the double path is the silent-garbage baseline to
beat.
