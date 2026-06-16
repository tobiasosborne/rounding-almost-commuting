# Round a 2-local Hamiltonian

**Goal:** take an ``\varepsilon``-almost-commuting 2-local qubit Hamiltonian and
produce the nearby exactly commuting one, with the per-term and total error within
the headline bound. The code below is **executed** against `librac.so`.

## Prerequisites (the hypotheses)

The input must satisfy the `thm:transforming-hamiltonian` hypotheses
(`main.tex:1605`), which the value-type constructors enforce fail-loud:

- each term ``h_I`` is Hermitian, acts on at most two qubits, unit norm
  ``\|h_I\| \le 1`` (checked by [`RacTerm`](../reference/api.md));
- terms pairwise ``\varepsilon``-almost commute, ``\|[h_I, h_J]\| \le
  \varepsilon`` with ``0 < \varepsilon \le 1`` (the input promise — the *caller's*
  contract; not verified by the verb).

## The recipe

```@example round
using RoundingAlmostCommuting, LinearAlgebra

X = ComplexF64[0 1; 1 0]; Z = ComplexF64[1 0; 0 -1]
P0 = ComplexF64[1 0; 0 0]; P1 = ComplexF64[0 0; 0 1]

# 1. Build the input H (constructors validate Hermiticity and ‖h‖ ≤ 1).
h12 = kron(X, P0) + (1/100) * kron(Z, P1)
h13 = kron(X, X)
h23 = kron(P0, X) + (1/100) * kron(P1, Z)
H = RacHamiltonian(3, [RacTerm(0,1,h12), RacTerm(0,2,h13), RacTerm(1,2,h23)])

# 2. Round (eps is the pairwise commutator budget).
R = round_hamiltonian(H, 0.02)        # → RacRounded

# 3. Read the output and the certification.
(bound(R), max_term_error(R), max_pair_commutator(R))
```

```@example round
term_errors(R)        # per-term ‖ĥ_I − h_I‖
```

The exactly-commuting ``\hat H`` keeps the supports of the input:

```@example round
[support(t) for t in terms(rounded(R))]
```

## What you get (the guarantees)

The output `RacRounded` satisfies the theorem (`main.tex:1601`):

- **2-local and qubit**: ``\hat H`` preserves locality and local dimension — every
  rounded term keeps its supports ``(s, r)``.
- **Exactly commuting**: ``[\hat h_I, \hat h_J] = 0`` for all ``I, J``
  (`eq:exact-commutation`, `main.tex:1615`); `max_pair_commutator(R)` is zero to
  tolerance.
- **Nearby per term**: ``\|\hat h_I - h_I\| \le 216\,\varepsilon^{1/6}``
  (`eq:overall-rounding-term-error`, `main.tex:1619`); `max_term_error(R) ≤
  bound(R)` is asserted by the `RacRounded` constructor.
- **Nearby overall**: ``\|\hat H - H\| \le 216\,m\,\varepsilon^{1/6}``
  (`eq:rounding-error`, `main.tex:1625`).

```@example round
max_term_error(R) ≤ bound(R) && max_pair_commutator(R) ≤ 1e-12
```

The algorithm runs in deterministic classical time ``O(m)`` (`main.tex:1610`).

## Pitfalls

- **The bound is large for ``\varepsilon`` near 1.** ``216 \cdot \varepsilon^{1/6}``
  is only meaningful when ``\varepsilon`` is small; e.g. ``\varepsilon = 0.02``
  gives a bound of ``\approx 113``, while the *realized* per-term error is far
  smaller. The bound is the spec, not the typical value.
- **`eps` must be strictly positive.** `round_hamiltonian` requires ``0 <
  \varepsilon \le 1``; the ``\varepsilon = 0`` boundary lives in the application
  reductions (see [The eps = 0 oracle](../tutorials/eps0_oracle.md)).
- **To certify** that the realized constant does not exceed 216, use the arb path
  — see [Certify the rounding bound](certify_bound.md).
