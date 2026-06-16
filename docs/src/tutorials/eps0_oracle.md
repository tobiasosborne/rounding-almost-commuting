# The eps = 0 oracle

After this tutorial you will understand the cleanest ground truth in this project:
when the input terms already commute exactly (``\varepsilon = 0``), the algorithm
must leave them essentially unchanged and return output that commutes exactly.
Every code block is **executed** against `librac.so` at build time.

## Why ``\varepsilon = 0`` is the strongest oracle

The headline bound ``\|\hat h_I - h_I\| \le 216\,\varepsilon^{1/6}`` collapses to
``0`` at ``\varepsilon = 0`` (`eq:overall-rounding-term-error`, `main.tex:1619`).
So at ``\varepsilon = 0`` the algorithm has *no room*: the output must equal the
input up to numerical noise, and the output must commute exactly
(`eq:exact-commutation`, `main.tex:1615`). This is a two-sided check the code
cannot fudge with a tuned constant.

Concretely, when the terms already commute:

- **every gap-or-snap branch is a no-op modulo noise.** A pinch into a pivot's
  eigenbasis changes nothing when the term already commutes with the pivot
  (``[B,A]=0 \Rightarrow \mathcal{P}_A(B) = B``, since ``\|B - \mathcal{P}_A(B)\|
  = \|[B,A]\|/\Delta(A) = 0`` exactly, `thm:pinch`, `main.tex:1221`);
- **snapping fires only on a genuinely degenerate pivot**, where
  ``\|A - \mathcal{S}(A)\| = \Delta(A)`` is itself ``\approx 0``
  (`lemma:snapping…`, `main.tex:1326`).

## An already-commuting input

Three diagonal terms (all in the computational basis) commute pairwise exactly, so
they are ``\varepsilon``-almost commuting for ``\varepsilon = 0``:

```@example eps0
using RoundingAlmostCommuting, LinearAlgebra

Z = ComplexF64[1 0; 0 -1]; I2 = Matrix{ComplexF64}(I, 2, 2)
h01 = kron(Z, I2) / 2
h02 = kron(Z, Z) / 2
h12 = kron(I2, Z) / 2
Hc = RacHamiltonian(3, [RacTerm(0,1,h01), RacTerm(0,2,h02), RacTerm(1,2,h12)])

max_pair_commutator(Hc)   # input already commutes exactly — 0
```

## The headline verb at the ``\varepsilon \to 0`` limit

`round_hamiltonian` requires the strict ``0 < \varepsilon \le 1`` (its parameter
schedule ``\eta_2 = \varepsilon^{1/3}`` needs it; `main.tex:1779`), so we drive the
limit with a tiny ``\varepsilon``. Because the terms already commute, every branch
is a no-op: the output equals the input and commutes exactly.

```@example eps0
R = round_hamiltonian(Hc, 1e-12)
(max_term_error(R), max_pair_commutator(R))   # (0.0, 0.0): nothing moved, exact
```

```@example eps0
max_term_error(R) ≤ 1e-12 && max_pair_commutator(R) ≤ 1e-12
```

Sweeping a family that interpolates *to* the exactly-commuting case shows the
collapse directly: as the input commutator budget ``\mathrm{cin} \to 0`` the
realized rounding error ``\to 0`` (tracking ``\mathrm{cin}`` linearly), and the
output commutes exactly throughout. At the exactly-commuting endpoint
(``\mathrm{cin} = 0``) the error is at machine ``\varepsilon`` and the commutator
is exactly zero — the oracle:

![The ε = 0 oracle: as the input commutator budget cin → 0 the rounding error → 0, reaching machine ε with exact commutation at cin = 0 (test_round.c)](../assets/eps0_oracle.png)

Regenerate it with `julia --project=docs/plots docs/plots/eps0_oracle.jl`.

## The exact ``\varepsilon = 0`` path (applications)

The Section-6 application verbs accept ``\varepsilon = 0`` *exactly*: at
``\varepsilon = 0`` the reduction `aclh_to_clh` (`thm:aclh-to-clh-reduction`,
`main.tex:1881`) is the identity map — ``\hat H = H``, the promise thresholds do
not move, and the spectral shift is zero (`fact:weyl-corollary`, `main.tex:1042`):

```@example eps0
A0 = aclh_to_clh(Hc, 0.0, 0.1, 0.9)
(A0.gammap, A0.shift)     # (gamma unchanged, shift = 0.0)
```

The rounded terms equal the inputs to machine precision:

```@example eps0
Hhat = rounded(rounded(A0))   # rounded(::RacAclh) → RacRounded → RacHamiltonian
maximum(opnorm(matrix(th) - matrix(t)) for (th, t) in zip(terms(Hhat), terms(Hc)))
```

A constant tuned to pass one ``\varepsilon > 0`` example but wrong on the
``\varepsilon = 0`` reduction would fail here (Rule 3: all bugs are deep).

## Relation to the certified path

On the arb path the same two quantities come back as a
[`CertifiedBracket`](../reference/api.md): a rigorous two-sided enclosure
``\mathrm{lo} \le x \le \mathrm{hi}``. The certified commutation residual must
contain ``0`` with both endpoints at machine ``\varepsilon``:

```@example eps0
cb = certify_commutation(R)
(minimum(cb), maximum(cb))    # both ≈ 0 — the certificate of the oracle
```

See [Certified arithmetic](../explanation/certified_arithmetic.md).

## Where to go next

- [The worked triangle](triangle.md) — the paper's ``\varepsilon > 0`` worked
  examples.
- [Certify the rounding bound](../howto/certify_bound.md) — the bound certificate
  for ``\varepsilon > 0`` inputs.
