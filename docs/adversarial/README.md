# Adversarial / correctness stress suite — index

**Internal developer notes — not user documentation.** This is the design catalog
of the adversarial test corpus (the families of "evil" inputs the rounding suite
is built around); the implementing test code lives in [`../../tests/`](../../tests/)
and the deterministic generators in
[`../../tests/rac_adversarial.h`](../../tests/rac_adversarial.h). For user
documentation, start at [`../src/index.md`](../src/index.md). These pages are
**not** wired into the Documenter site (`docs/make.jl`); they are a developer
reference, mirroring the sibling
[`../../../almost-idempotent-channels/docs/adversarial/`](../../../almost-idempotent-channels/docs/adversarial/).

> Directive (inherited from the sibling, CLAUDE.md Rules 4/6): the happy path is
> the least useful test. Every correctness test is built around a punishing,
> adversarial instance engineered to sit on the boundary of one of the algorithm's
> hypotheses. Correct behavior on an evil input = the certified bound provably
> holds AND the rounded terms commute exactly, OR the routine fails loud
> (asserts/refuses) — never a plausible-but-wrong answer.

The paper is the deterministic, terminating algorithm of

> Islam Faisal, Anand Natarajan, Alexander Poremba, *Rounding Almost Commuting
> Hamiltonians*, [arXiv:2605.26096](https://arxiv.org/abs/2605.26096) (2026).

The norm is the **operator norm** throughout (`main.tex:993`); `ε` (the commutator
budget, `‖[h_I,h_J]‖ ≤ ε`) and `η` (the gap threshold, `Δ ≷ η`) are **distinct**
small parameters; the headline rate is `216 ε^{1/6}` (`thm:transforming-hamiltonian`,
`main.tex:1601`, eq L1619/L1623).

## Catalogs

- [`nla.md`](nla.md) — numerical / finite-precision evil (3 families): the
  near-singular pinch denominator `1/Δ(A)` and its `~DBL_EPSILON/Δ` conditioning
  (the `thm:pinch` exact equality, `main.tex:1232`); the zero-straddling
  `arb_sqrt → nan ± inf` on a norm whose true value is (near) zero
  (`paper/FINDINGS.md §C8`); the degenerate-pivot `Δ(A) = 0` fail-loud guard.
- [`domain.md`](domain.md) — rounding-algorithm / operator-algebra evil (6
  families): the gapped/degenerate `Δ ≷ η` straddle where the gap-or-snap branch
  flips (`main.tex:1640`); `ε` at the hypothesis boundary `ε → 1` (per-term error
  approaching `216 ε^{1/6}`); the locality-degradation cascade
  `2-local → 1-local → 0-local` across the two snapping rounds (the `T_2/T_1/T_0`
  bookkeeping, `main.tex:1635`); the `ε = 0` exact-commuting oracle; the two
  worked triangle examples as end-to-end ground truth (`main.tex:483`, `main.tex:748`);
  large-`m` scaling for the global `216 m ε^{1/6}` bound.

The split mirrors the sibling: `nla.md` is pure finite-precision/spectral
pathology (the half that is about IEEE doubles vs certified arb balls), `domain.md`
is the algorithm-specific half (the half that is about the rounding pipeline's
hypotheses). Do not duplicate a family across the two files.

## The deterministic generator corpus

[`../../tests/rac_adversarial.h`](../../tests/rac_adversarial.h) is the curated,
RNG-free generator library: five closed-form `2×2`/`4×4` Hermitian generators,
each producing a matrix that provably exhibits a named adversarial property as a
function of a **knob**, asserted at a MILD and a LETHAL knob value by the corpus's
own self-test [`../../tests/test_adversarial.c`](../../tests/test_adversarial.c)
(so the corpus cannot silently go toothless). The catalog families below are built
on these generators:

| Generator | Property (knob) | Drives family | Paper / FINDINGS |
|---|---|---|---|
| `rac_adv_gap_at(A, eta, delta)` | `Δ(A) = eta + delta` straddling threshold | domain 1 (`Δ ≷ η`) | `main.tex:987` / §E2, §A6 |
| `rac_adv_small_gap(A, g)` | `Δ(A) = g` with O(1) shift + rotation | nla 1 (`1/Δ(A)`) | `main.tex:1232` / §C7 |
| `rac_adv_maxcomm(A, B, eps)` | `‖[A,B]‖ = eps` saturated | domain 2 (`ε` boundary) | `main.tex:993` / §C9 |
| `rac_adv_near_commuting(A, B, r)` | `‖[A,B]‖ = 2r → 0` (zero-straddle) | nla 2 (`arb_sqrt`) | `main.tex:996` / §C8 |
| `rac_adv_almost_1local(h, eta)` | 4×4 second-factor gap `= eta` at `η_1` | domain 3 (locality) | `main.tex:1788` / §E5 |

## Most lethal instances (merged shortlist)

1. **`Δ ≈ η` gapped/degenerate straddle at 2-ULP** (domain 1,
   `test_gap_decision_branch_flip.c`) — the gap-or-snap branch is
   finite-precision-sensitive right at the threshold. The catalog's headline
   instance: the branch flips with the sign of `delta` down to a few ULP of `η`,
   yet BOTH arms individually satisfy `216 ε^{1/6}` and exact commutation. Proves
   both halves of the CLAUDE.md callout "a wrong branch changes which arm fires,
   but the *bound* is robust because both arms are individually bounded."
2. **Near-singular pinch `Δ(A) → √DBL_EPSILON ≈ 1.5e-8`** (nla 1,
   `test_pinch_conditioning_stress.c`) — `thm:pinch` is the exact equality
   `‖B − P_A(B)‖ = ‖[B,A]‖/Δ(A)` (`main.tex:1232`); the `1/Δ` denominator
   conditions the double-path residual to `~DBL_EPSILON/Δ`. Certifies the growth
   is the BENIGN linear `~ε/Δ` law (not `ε/Δ²`), and the arb ball widens honestly.
3. **Zero-straddling norm `‖[A,C]‖ → 0`** (nla 2, `test_arb_sqrt_zero_straddle.c`)
   — every arb norm ends in `sqrt` of a mathematically-nonnegative quantity whose
   certified ball can dip below 0 at the zero; plain `arb_sqrt` returns `nan ± inf`.
   The §C8 NaN regression that bit `lem:transitivity`; the fix is `arb_sqrtpos`.
4. **`ε = 1` hypothesis boundary** (domain 2, `test_round.c`,
   `test_adversarial_fixtures.c`) — the constant chase is TIGHT at `ε = 1`
   (`paper/FINDINGS.md §E1`: max total ratio `0.984`); the headline `216 ε^{1/6}`
   has the least slack here, so a wrong constant shows first at `ε = 1`.
5. **Locality cascade `2 → 1 → 0`-local** (domain 3, `test_double_cheese.c`,
   `test_snap_2local.c`) — a term's per-term error depends on how many snapping
   rounds it saw (0, `4η_2`, or `4η_2 + 4η_1`, `main.tex:1672/1676`); the
   `T_2/T_1/T_0` bookkeeping is load-bearing.
6. **Saturated `‖[A,B]‖ = ε`** (domain 2, `rac_adv_maxcomm`) — the tightest
   input for any routine assuming `ε`-almost-commutation; `[X,Y] = 2iZ` gives the
   `2×2` maximum, scaled to exactly `ε`.

## Cross-cutting findings (drive the bead track)

- **`thm:pinch`'s `1/Δ(A)` denominator is the conditioning chokepoint** — attacked
  by nla 1 and domain 1. The operating envelope is `Δ(A) ≫ √DBL_EPSILON ≈ 1.5e-8`
  (`paper/FINDINGS.md §C7`); the rounding pipeline satisfies it by construction
  (pivots `η`-gapped with `η_2 = ε^{1/3}`, `η_1 ≤ 5 ε^{1/6}`, both `≫ 1.5e-8`).
- **The `Δ ≷ η` branch is finite-precision-sensitive but the bound is not.** Both
  arms of gap-or-snap are individually bounded (the pinch arm by `8 max{κ/η} ≤
  192 ε^{1/6}`, the snap arm by `4η_2 + 4η_1`), so a wrong branch costs at most a
  different-but-valid rounding, never a bound violation. domain 1 asserts this
  directly.
- **The `ε = 0` exact-commuting oracle is the zero-defect anchor** the evil sweeps
  perturb away from — every knob sweep should reduce to it continuously as the
  knob → 0 (gap → 0 ⇒ snap is exact; `ε → 0` ⇒ rounded ≈ input; `r → 0` ⇒
  `‖[A,B]‖ → 0`). domain 5.
- **The two worked triangle examples are the Rule-6 crown oracles**
  (`paper/FINDINGS.md §A3`): the concrete triangle gives explicit rounded terms
  `ĥ_{12}=X⊗|0⟩⟨0|`, `ĥ_{13}=X⊗X`, `ĥ_{23}=|0⟩⟨0|⊗X` (`main.tex:905-909`); the
  abstract triangle gives both exact equalities at the `η = √ε` decision. A
  C-vs-Julia disagreement on either is a real finding, not something to tune away.
