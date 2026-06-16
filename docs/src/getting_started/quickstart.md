# Quick start

In five minutes you will confirm the native bridge, build a 2-local Hamiltonian
out of the value-types, round it to exactly commuting, and read the certification.

The examples on this page are **executed** against `librac.so` when the
documentation is built (`@example` blocks), so the numbers below are real output,
not transcription.

## Confirm the native bridge

`rac_version()` round-trips through `librac.so` into FLINT/LAPACK and back. If this
returns a real version string, your install is wired correctly:

```@example qs
using RoundingAlmostCommuting

rac_version()       # the librac version string
```

## Build a 2-local term

A single 2-local term acts on an ordered qubit pair `(s, r)` with `0 ≤ s < r`,
stored as a `4×4` Hermitian in the `|i_s i_r>` basis (qubit `s` is the high bit).
Construction validates the `thm:transforming-hamiltonian` hypotheses
(`main.tex:1605`): Hermiticity and unit norm ``\|h\| \le 1``.

```@example qs
using LinearAlgebra

# A (Z⊗I) term on the pair (0,1), scaled to unit norm.
Z = ComplexF64[1 0; 0 -1]
h = kron(Z, Matrix{ComplexF64}(I, 2, 2)) / 2          # ‖h‖ = 1/2 ≤ 1

t = RacTerm(0, 1, h)
support(t)          # (0, 1)
```

A non-Hermitian or norm-``> 1`` matrix raises an `ArgumentError` naming the
measured defect — the constructor is fail-loud (Rule 4).

## Assemble a Hamiltonian

`RacHamiltonian(n, terms)` is the input ``H`` of the headline theorem: ``n``
qubits, at most one term per unordered pair. Here we take three mutually
**commuting** diagonal terms (so they are ``\varepsilon``-almost commuting for any
``\varepsilon``), the cleanest input.

```@example qs
X = ComplexF64[0 1; 1 0]; I2 = Matrix{ComplexF64}(I, 2, 2)
h01 = kron(Z, I2) / 2
h02 = kron(Z, Z) / 2
h12 = kron(I2, Z) / 2

H = RacHamiltonian(3, [RacTerm(0,1,h01), RacTerm(0,2,h02), RacTerm(1,2,h12)])
(nqubits(H), nterms(H))          # (3, 3)
```

## Round it

`round_hamiltonian(H, eps)` is the headline verb of
`thm:transforming-hamiltonian` (`main.tex:1601`). It returns a `RacRounded`: the
exactly commuting ``\hat H``, the per-term errors, and the ``216\,\varepsilon^{1/6}``
bound that is the correctness spec.

```@example qs
R = round_hamiltonian(H, 1e-3)

bound(R)                # 216 * (1e-3)^(1/6) ≈ 68.3 (eq:overall-rounding-term-error)
```

```@example qs
max_term_error(R)       # max_I ‖ĥ_I − h_I‖ — these terms already commute, so ≈ 0
```

```@example qs
max_pair_commutator(R)  # ~0 exactly — eq:exact-commutation, main.tex:1615
```

The invariant the test asserts: `max_term_error(R) ≤ bound(R)`
(`eq:overall-rounding-term-error`, `main.tex:1619`) and `max_pair_commutator(R)`
is zero to tolerance (`eq:exact-commutation`, `main.tex:1615`):

```@example qs
max_term_error(R) ≤ bound(R) && max_pair_commutator(R) ≤ 1e-12
```

## Where to go next

- [The pinch/snap pipeline](../tutorials/pipeline.md) — the gap-or-snap decision
  per term, end to end.
- [The eps = 0 oracle](../tutorials/eps0_oracle.md) — already-commuting input must
  come back essentially unchanged, exactly commuting.
- [The mathematics](../explanation/math_story.md) — the paper results each verb
  realizes, with `main.tex` anchors.
