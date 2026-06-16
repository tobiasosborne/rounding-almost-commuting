# Snap a near-degenerate term

**Goal:** given a ``2\times 2`` Hermitian ``X`` whose spectral gap is below the
threshold, replace it by a multiple of the identity so it commutes with
*everything*, and know the exact distance moved. The code below is **executed**
against `librac.so`.

## The identity (the spec)

The snapping operation (`def:snapping-operator`, `main.tex:1319`) is the nonlinear
map

```math
\mathcal{S} : \mathrm{Herm}(\mathbb{C}^2) \to \mathrm{Herm}(\mathbb{C}^2),
\qquad X \mapsto \mathcal{S}(X) = \lambda_{\max}(X)\,I.
```

For any ``X \in \mathrm{Herm}(\mathbb{C}^2)``, **exactly**
(`lemma:snapping-hermitian-qubit-hermitian-operator`, `main.tex:1326`):

```math
\|X - \mathcal{S}(X)\| = \lambda_{\max}(X) - \lambda_{\min}(X) = \Delta(X).
```

This is an **equality**, not a bound. Snapping makes ``\mathcal{S}(X)`` commute
with every operator, not just one pivot — the fact the rounding crucially
exploits (`main.tex:533`).

## The recipe

```@example snap
using RoundingAlmostCommuting, LinearAlgebra

eps = 1e-4
X = Matrix{ComplexF64}(I, 2, 2) + eps * ComplexF64[0 1; 1 0]   # nearly degenerate

Xhat = snap(X)              # λ_max(X) · I
Δ(M) = (ev = eigvals(Hermitian(M)); ev[2] - ev[1])
opnorm(X - Xhat), Δ(X)     # equal — snapping equality
```

The snapped operator is a multiple of the identity, so it commutes with anything:

```@example snap
Y = ComplexF64[0 -im; im 0]   # σ_y, an arbitrary operator
opnorm(Xhat * Y - Y * Xhat)   # 0 — commutes with everything
```

## When to snap rather than pinch

In the gap-or-snap decision (`main.tex:528`): if ``\Delta(X) < \eta``, snap;
otherwise [pinch](pinch.md). A small gap forces ``X`` close to a multiple of
``I``, so the snap moves ``X`` by at most ``\Delta(X) < \eta`` — bounded, even
though the competing pinch distance ``\varepsilon/\Delta`` would blow up. See
[Decide gapped vs degenerate](gap_or_snap.md).

## No gap precondition

Unlike `pinch`, `snap` has **no** gap precondition (``\mathcal{S}`` is defined for
any Hermitian ``X``). A degenerate ``X`` snaps to itself with error 0:

```@example snap
Sd = snap(Matrix{ComplexF64}(I, 2, 2))   # already a multiple of I
opnorm(Matrix{ComplexF64}(I, 2, 2) - Sd) # 0 — Δ = 0
```

## Pitfalls

- **``\mathcal{S}`` is nonlinear** (it depends on ``\lambda_{\max}``); do not
  treat it as a linear projector.
- **Two snapping rounds, two thresholds.** The full theorem snaps with ``\eta_2 =
  \varepsilon^{1/3}`` then ``\eta_1 = \sqrt{\varepsilon + 16\eta_2} \le
  5\varepsilon^{1/6}`` (`main.tex:1779`). A term may see 0, 1, or 2 snapping
  rounds; its per-term error depends on how many. See
  [The two small parameters](../explanation/two_parameters.md).
- **Qubit-only.** Snapping toward the identity is a ``2\times 2`` miracle; in the
  qudit case an operator can have no gap and still not be close to a multiple of
  ``I`` (`main.tex:537`). Do not generalize.
