# Check exact commutation of a rounded H

**Goal:** confirm that the output of `round_hamiltonian` commutes exactly —
``[\hat h_I, \hat h_J] = 0`` for every pair — both in the fast `double` path and as
a rigorous arb-path certificate. The code below is **executed** against
`librac.so`.

## The guarantee

The headline theorem promises exact commutation of the rounded terms
(`eq:exact-commutation`, `main.tex:1615`):

```math
[\hat h_I, \hat h_J] = 0 \qquad \forall\, I, J.
```

Terms sharing no qubit commute trivially; terms sharing one qubit are lifted to
``8\times 8``; terms on the same pair stay ``4\times 4`` (the oracle
`rac_round_max_pair_comm_d`, `rac_round.h:143`).

## The double-path check

`max_pair_commutator(R)` reports ``\max_{I,J} \|[\hat h_I, \hat h_J]\|`` of the
rounded output — the headline guarantees it is exactly 0 (machine noise only):

```@example chk
using RoundingAlmostCommuting, LinearAlgebra

X = ComplexF64[0 1; 1 0]; Z = ComplexF64[1 0; 0 -1]
P0 = ComplexF64[1 0; 0 0]; P1 = ComplexF64[0 0; 0 1]
h12 = kron(X, P0) + (1/100) * kron(Z, P1)
h13 = kron(X, X)
h23 = kron(P0, X) + (1/100) * kron(P1, Z)
H = RacHamiltonian(3, [RacTerm(0,1,h12), RacTerm(0,2,h13), RacTerm(1,2,h23)])

R = round_hamiltonian(H, 0.02)
max_pair_commutator(R)        # ~0 — the stored value-type field
```

You can recompute it independently from the rounded Hamiltonian (distinct from the
stored field — a genuine cross-check):

```@example chk
max_pair_commutator(rounded(R))   # the C oracle, recomputed from Ĥ
```

```@example chk
max_pair_commutator(R) ≤ 1e-12 && max_pair_commutator(rounded(R)) ≤ 1e-12
```

## The arb-path certificate

`certify_commutation(R)` returns a rigorous [`CertifiedBracket`](../reference/api.md)
enclosing the same maximum commutator norm. The certified ``\mathrm{hi}`` is
``\approx 0`` and the bracket contains 0:

```@example chk
cb = certify_commutation(R)
(minimum(cb), maximum(cb))
```

```@example chk
0.0 ∈ cb && maximum(cb) ≤ 1e-12
```

## Why this is a meaningful test

This is the project's exact-commutation oracle (Rule 6). At ``\varepsilon = 0`` it
must hold for already-commuting input that the algorithm leaves unchanged (see
[The eps = 0 oracle](../tutorials/eps0_oracle.md)); for ``\varepsilon > 0`` it must
still hold *exactly* even though the per-term error is nonzero — the rounding buys
exact commutation at the price of the ``216\,\varepsilon^{1/6}`` term movement.

## See also

- [Certify the per-term bound](certify_bound.md) — the companion error
  certificate.
- [Round a 2-local Hamiltonian](round.md) — producing the input to this check.
