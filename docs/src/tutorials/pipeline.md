# The pinch/snap pipeline

After this tutorial you will understand the gap-or-snap decision the rounding
algorithm makes for every term, and how the per-term errors add up to the
headline ``216\,\varepsilon^{1/6}`` bound. Every code block below is **executed**
against `librac.so` at build time.

## The reduction: 2-local to single-qubit

Write each 2-local term in the local Pauli basis on the second factor
(`eq:pauli-decomp-h12`, `main.tex:500`):

```math
h_{1,2} = \sum_{\alpha=0}^{3} A_1^{(\alpha)} \otimes \sigma_2^{(\alpha)}, \qquad
h_{1,3} = \sum_{\beta=0}^{3} B_1^{(\beta)} \otimes \sigma_3^{(\beta)},
```

with single-qubit Hermitian coefficients ``A_1^{(\alpha)}, B_1^{(\beta)} \in
\mathbb{C}^{2\times 2}``. The verb `pauli_decompose` extracts the four
``A_1^{(\alpha)}`` (`algebra-fact-pauli-decomposition`, `eqn:A-S-Alpha`,
`main.tex:1457`); `pauli_recompose` is its exact inverse:

```@example pipe
using RoundingAlmostCommuting, LinearAlgebra

X = ComplexF64[0 1; 1 0]; Z = ComplexF64[1 0; 0 -1]
P0 = ComplexF64[1 0; 0 0]; P1 = ComplexF64[0 0; 0 1]

h = kron(X, P0) + (1/100) * kron(Z, P1)   # a 4×4 two-qubit term
comps = pauli_decompose(h)                 # [A^(0), A^(1), A^(2), A^(3)]
opnorm(pauli_recompose(comps) - h)         # exact bijection — residual 0
```

The commutator bound **propagates down** to the coefficients
(`thm:comm-propagates-down`, `main.tex:1534`):

```math
\|[h_{1,2}, h_{1,3}]\| \le \varepsilon
\;\Longrightarrow\;
\|[A_1^{(\alpha)}, B_1^{(\beta)}]\| \le \varepsilon \quad \forall \alpha, \beta
```

(`eq:almost-commuting-A-B`, `main.tex:514`). This reduces rounding a 2-qubit
operator to rounding a collection of single-qubit operators.

!!! note "The load-bearing ½"
    The Pauli coefficient is ``A^{(\alpha)} = \tfrac12 \operatorname{Tr}_r[(I
    \otimes \sigma^{(\alpha)})\,h]`` — the ``\tfrac12`` is load-bearing and is
    *missing* from the printed expansion at `main.tex:1092`; see
    `paper/FINDINGS.md §B1`. The bound verb carries it correctly (the round-trip
    above is exact).

## Gap or snap

For two single-qubit Hermitians ``A, B`` with ``\|[A,B]\| \le \varepsilon``,
introduce the threshold ``\eta`` and decide (`main.tex:528`).

**Gapped (``\Delta(A) \ge \eta``): pinch.** ``\mathcal{P}_A(B) = \Pi B \Pi +
(I-\Pi) B (I-\Pi)`` commutes with ``A`` exactly, and ``\|B - \mathcal{P}_A(B)\| =
\|[B,A]\| / \Delta(A)`` (`thm:pinch`, `main.tex:1221`, an **exact equality**):

```@example pipe
A = Z; B = X                       # Δ(Z) = 2, well above any small η
PB = pinch(A, B)                   # P_A(B), def:pinching-operator main.tex:1207
opnorm(PB * A - A * PB)            # [P_A(B), A] = 0 exactly
```

```@example pipe
Δ(M) = (ev = eigvals(Hermitian(M)); ev[2] - ev[1])
opnorm(B - PB), opnorm(B*A - A*B) / Δ(A)    # equal — thm:pinch equality
```

**Nearly degenerate (``\Delta(A) < \eta``): snap.** A small gap forces ``A``
close to a multiple of ``I``, so snap it: ``\mathcal{S}(A) = \lambda_{\max}(A)\,I``,
with ``\|A - \mathcal{S}(A)\| = \Delta(A) < \eta``
(`lemma:snapping…`, `main.tex:1326`, an **exact equality**). Snapping makes ``A``
commute with *everything*, not just ``B``:

```@example pipe
eps = 1e-4; eta = sqrt(eps)        # the technical-overview threshold, main.tex:535
A_deg = Matrix{ComplexF64}(I, 2, 2) + eps * X   # Δ ≈ 2 eps < η
SA = snap(A_deg)
opnorm(A_deg - SA), Δ(A_deg)       # equal — snapping equality
```

The decision is the thresholded comparison ``\Delta \gtrless \eta``:

```@example pipe
Δ(A) ≥ eta, Δ(A_deg) ≥ eta         # (true, false): A pinches, A_deg snaps
```

Both arms are individually bounded, so the per-term error is controlled whichever
branch fires — even at ``\Delta \approx \eta``. With ``\eta = \sqrt{\varepsilon}``
this gives a nearby commuting matrix within ``\sqrt{\varepsilon}`` (`main.tex:535`).

## Why the headline rate is ``\varepsilon^{1/6}``, not ``\varepsilon^{1/3}``

The technical-overview sketch (`main.tex:707`) assumes every degenerate term snaps
all the way to a multiple of ``I`` in one round, giving ``O(\varepsilon^{1/3})``.
The real theorem needs a **second snapping round** for terms that become 1-local,
with two gap thresholds and two commutator budgets (`main.tex:1779`):

```math
\eta_2 = \varepsilon^{1/3}, \quad
\eta_1 = \sqrt{\varepsilon + 16\,\eta_2} \le 5\,\varepsilon^{1/6}, \quad
\varepsilon_2 = \varepsilon, \quad
\varepsilon_1 = \varepsilon + 16\,\eta_2.
```

The two distances add by the triangle inequality to
``192\,\varepsilon^{1/6} + 4\eta_2 + 4\eta_1 \le 216\,\varepsilon^{1/6}``
(`main.tex:1796`). The headline rate is ``\varepsilon^{1/6}``; do not quote
``\varepsilon^{1/3}`` as the theorem. See
[The two small parameters](../explanation/two_parameters.md).

## The whole pipeline: pinch → snap → pivot → global-pinch

`round_hamiltonian` runs the four deterministic steps end to end — snap 2-local,
snap 1-local, per-qubit pivot selection ``R_i`` (`main.tex:1701`), and a global
pinch by the pivots (`lemma:double-extra-cheese`, `main.tex:1803`):

```@example pipe
h12 = kron(X, P0) + (1/100) * kron(Z, P1)
h13 = kron(X, X)
h23 = kron(P0, X) + (1/100) * kron(P1, Z)
H = RacHamiltonian(3, [RacTerm(0,1,h12), RacTerm(0,2,h13), RacTerm(1,2,h23)])

R = round_hamiltonian(H, 0.02)
(bound(R), max_term_error(R), max_pair_commutator(R))
```

The output commutes exactly and stays well under the spec
(`eq:exact-commutation`, `main.tex:1615`; `eq:overall-rounding-term-error`,
`main.tex:1619`):

```@example pipe
max_pair_commutator(R) ≤ 1e-12 && max_term_error(R) ≤ bound(R)
```

## Where to go next

- [The eps = 0 oracle](eps0_oracle.md) — the exact-commutation ground truth.
- [The worked triangle](triangle.md) — the paper's worked examples end to end,
  including the published rounded terms.
- [Certify the rounding bound](../howto/certify_bound.md) — the arb-path
  certificate that the empirical constant does not exceed 216.
