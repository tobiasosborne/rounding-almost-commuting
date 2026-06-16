# Decide gapped vs degenerate

**Goal:** for a ``2\times 2`` Hermitian pivot ``A``, decide whether to
[pinch](pinch.md) (gapped) or [snap](snap.md) (near-degenerate), and understand
why the headline bound is robust to a wrong branch right at the threshold. The code
below is **executed** against `librac.so`.

## The decision

The algorithm introduces a gap threshold ``\eta`` and makes a single thresholded
comparison per pivot (`main.tex:528`):

```math
\Delta(A) = \lambda_{\max}(A) - \lambda_{\min}(A)
\;\begin{cases}
\ge \eta & \Rightarrow \text{pinch } (\text{gapped})\\
< \eta & \Rightarrow \text{snap } (\text{near-degenerate}).
\end{cases}
```

In the technical overview the threshold is ``\eta = \sqrt{\varepsilon}``
(`main.tex:535`); the full theorem uses two thresholds ``\eta_2 = \varepsilon^{1/3}``
then ``\eta_1 \le 5\varepsilon^{1/6}`` (`main.tex:1779`). See
[The two small parameters](../explanation/two_parameters.md).

## The recipe

Compute ``\Delta(A)`` and compare to ``\eta``:

```@example gos
using RoundingAlmostCommuting, LinearAlgebra

Δ(M) = (ev = eigvals(Hermitian(M)); ev[2] - ev[1])

eps = 1e-4
eta = sqrt(eps)                         # the gap threshold, main.tex:535

A_gapped = ComplexF64[1 0; 0 -1]        # Z, Δ = 2
A_deg    = Matrix{ComplexF64}(I, 2, 2) + eps * ComplexF64[0 1; 1 0]   # Δ ≈ 2 eps

(Δ(A_gapped) ≥ eta, Δ(A_deg) ≥ eta)     # (true, false): pinch, then snap
```

Take the chosen branch. The **pinch** arm moves ``B`` by ``\|[B,A]\|/\Delta(A)``:

```@example gos
B = ComplexF64[0 1; 1 0]                 # X
Bhat = pinch(A_gapped, B)
opnorm(B - Bhat)                          # = ‖[B,A]‖ / Δ(A_gapped) (thm:pinch)
```

The **snap** arm moves the pivot by ``\Delta(A) < \eta``:

```@example gos
SA = snap(A_deg)
opnorm(A_deg - SA), Δ(A_deg)              # equal, and < eta (snapping lemma)
```

## Why the bound survives a wrong branch

Both arms are **individually bounded**, so the per-term error is controlled
whichever branch fires — even when ``\Delta(A)`` sits right at ``\eta`` where the
comparison is finite-precision sensitive. The pinch distance is
``\le \varepsilon/\eta`` when ``\Delta \ge \eta``; the snap distance is
``\Delta < \eta``. With ``\eta = \sqrt{\varepsilon}`` both are
``\le \sqrt{\varepsilon}`` (`main.tex:530-535`), so the *bound* is robust to the
branch even if the decision flips:

```@example gos
# at Δ ≈ η, both arms are bounded by ~η = sqrt(eps):
A_thr = Matrix{ComplexF64}(I, 2, 2) + (eta/2) * ComplexF64[0 1; 1 0]   # Δ ≈ η
pinch_dist = opnorm(B - pinch(A_thr, B))      # ≤ ε/η if it pinched
snap_dist  = Δ(A_thr)                          # ≤ η if it snapped
(snap_dist ≤ eta, snap_dist)
```

If precision is genuinely in doubt at ``\Delta \approx \eta``, certify the gap on
the arb path (FLINT, `acb_mat_eig_global_enclosure`). See
[Certified arithmetic](../explanation/certified_arithmetic.md).

## Pitfalls

- **The two small parameters are distinct.** ``\eta`` is the gap threshold;
  ``\varepsilon`` is the commutator budget. Never silently identify them.
- **Snap is qubit-only.** A small-gap ``2\times 2`` Hermitian is close to a
  multiple of ``I``; this fails for ``d \ge 3`` (`main.tex:537`). Do not
  generalize the decision to qudits.
