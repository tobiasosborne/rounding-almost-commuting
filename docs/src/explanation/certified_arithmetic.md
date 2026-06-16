# Certified arithmetic

This page explains *why* the package's numbers are trustworthy: what a certified
bracket is, how the two number paths cross-check, and which steps are
precision-load-bearing. To read a bracket in practice see
[Certify the rounding bound](../howto/certify_bound.md).

The paper's whole subject is rigorous ``O(\varepsilon^{1/6})`` bounds. A
floating-point computation that merely *looks* close is not a proof of a bound. So
the package certifies the bounds numerically rather than trusting `double`.

## A `CertifiedBracket` is a proof, not a guess

The certified results come back as a [`CertifiedBracket`](../reference/api.md)

```math
\mathrm{lo} \le x \le \mathrm{hi},
```

where ``x`` is the true mathematical value (a per-term rounding error, a
commutator residual, a spectral gap). The endpoints are computed in FLINT/arb
interval arithmetic — each intermediate quantity is an error *ball* (a midpoint
with a rigorous radius), and every operation widens the ball to enclose the true
result. At the end the package rounds the ball **outward** (`lo` toward
``-\infty``, `hi` toward ``+\infty``) before converting to `double`, so the
inequality ``\mathrm{lo} \le x \le \mathrm{hi}`` survives the conversion. The
bracket is therefore a *theorem about ``x``*.

This is why "the output commutes exactly" is checkable without ambiguity: at
``\varepsilon = 0`` the commutator-residual bracket contains ``0`` and both
endpoints sit at machine ``\varepsilon`` — the [eps = 0
oracle](../tutorials/eps0_oracle.md).

## The two number paths

The C core carries every nontrivial routine in **both** paths
(`CLAUDE.md`, "Implementation stack"):

- **double path** — LAPACK / closed-form ``2\times 2`` Hermitian
  eigendecomposition (`LAPACKE_zheev`), the fast `prec=53` anchor that keeps the
  suite quick;
- **arb path** — FLINT `acb`/`arb` certified ball arithmetic, which *certifies*
  the paper's bounds (each lemma's inequality and the end-to-end
  ``216\,m\,\varepsilon^{1/6}``).

The primary cross-check: the arb path at `prec=53` must agree with the double
path. The double path is the speed anchor; the arb path is the certificate.

## Where precision is load-bearing

Arbitrary precision is required in three regimes where the gap-or-snap decision or
the pinch denominator can lose the answer in `double`:

1. **The gapped/degenerate decision ``\Delta(R_i) \gtrless \eta``** right at
   ``\Delta \approx \eta``. A wrong branch flips "gap or snap". Both arms are
   individually bounded, so the *bound* is robust to the choice — but the certified
   gap removes the ambiguity.
2. **Pinching ``\|B - \mathcal{P}_A(B)\| = \|[B,A]\| / \Delta(A)``** when
   ``\Delta(A)`` is near the threshold ``\eta`` (a near-singular denominator).
3. **Certifying the exact equalities** of `thm:pinch` (`main.tex:1221`) and the
   snapping lemma (`main.tex:1326`) to tight balls.

Elsewhere the bounds are explicit polynomials in ``\varepsilon``, so the double
path suffices and arb is the certificate.

## The cross-check ladder (Rule 6)

The strongest tests in this project, in order of strength:

1. **The two worked triangle examples** (`main.tex:483`, `main.tex:748`) as
   end-to-end ground truth — the second gives the explicit rounded terms ``\hat
   h_{i,j}`` (`paper/FINDINGS.md §A3`).
2. **Bound certification:** for random/adversarial almost-commuting inputs at the
   hypothesis boundary, the certified output satisfies the theorem's inequality
   and the empirical constant does not exceed 216.
3. **The ``\varepsilon = 0`` oracle:** already-commuting terms come back
   essentially unchanged, exactly commuting.
4. **The two exact equalities** as oracles, and double-vs-arb agreement.

## See also

- [Certify the rounding bound](../howto/certify_bound.md) — the recipe.
- [The eps = 0 oracle](../tutorials/eps0_oracle.md) — the exact-commutation
  ground truth.
- [Architecture: C + FLINT + Julia](architecture.md) — the stack that runs both
  paths.
