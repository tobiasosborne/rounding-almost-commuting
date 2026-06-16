# Certify the per-term bound

**Goal:** prove — not just observe in `double` — that the rounded Hamiltonian
commutes exactly and that the per-term error stays within ``216\,\varepsilon^{1/6}``,
with the empirical constant at or below the paper's. The code below is **executed**
against `librac.so` (the FLINT/arb certified path).

## What "certify" means here

The double path is fast but only *observes* a value. The arb path (FLINT/arb)
returns a [`CertifiedBracket`](../reference/api.md): a rigorous two-sided
enclosure ``\mathrm{lo} \le x \le \mathrm{hi}``, the certified ball rounded
**outward** so the inequality survives the arb → `double` conversion. A bracket is
a proof of exactly the kind of inequality the paper states. See
[Certified arithmetic](../explanation/certified_arithmetic.md).

## Certify a per-term error

`certify_term_error(R, H, idx; eps)` returns two `CertifiedBracket`s: the certified
ball enclosing ``\|\hat h_{idx} - h_{idx}\|`` and the ball enclosing
``216\,\varepsilon^{1/6}`` (`eq:overall-rounding-term-error`, `main.tex:1619`). The
certifier asserts ``\mathrm{err} \le \mathrm{bound}`` rigorously:

```@example cert
using RoundingAlmostCommuting, LinearAlgebra

X = ComplexF64[0 1; 1 0]; Z = ComplexF64[1 0; 0 -1]
P0 = ComplexF64[1 0; 0 0]; P1 = ComplexF64[0 0; 0 1]
h12 = kron(X, P0) + (1/100) * kron(Z, P1)
h13 = kron(X, X)
h23 = kron(P0, X) + (1/100) * kron(P1, Z)
H = RacHamiltonian(3, [RacTerm(0,1,h12), RacTerm(0,2,h13), RacTerm(1,2,h23)])

eps = 0.02
R = round_hamiltonian(H, eps)
err, bnd = certify_term_error(R, H, 1; eps = eps)
(maximum(err), maximum(bnd))      # certified hi(err) ≤ hi(bound) ≈ 216 eps^{1/6}
```

The certified per-term error lies under the spec, and the empirical constant does
not exceed 216:

```@example cert
maximum(err) ≤ maximum(bnd) && maximum(err) / eps^(1/6) ≤ 216
```

The `eps` passed here must be the **same** ``\varepsilon`` passed to
`round_hamiltonian` (it determines the bound). The double-path realized value
`term_errors(R)[1]` lies inside `err`:

```@example cert
term_errors(R)[1] ∈ err
```

Across an ``\varepsilon`` sweep the realized per-term error stays well under the
envelope, and the empirical ratio ``\mathrm{err}/(216\,\varepsilon^{1/6})`` never
exceeds 1 (the same invariant the C test `test_round.c` asserts; the figure also
plots the worked triangle of `main.tex:748` as a named anchor):

![Per-term rounding error vs the 216 ε^{1/6} envelope; the empirical ratio err/(216 ε^{1/6}) stays ≤ 1 across the ε sweep, with the worked triangle annotated (test_round.c)](../assets/term_error_bound.png)

Regenerate it with `julia --project=docs/plots docs/plots/term_error_bound.jl`.

## Certify exact commutation

`certify_commutation(R)` returns one `CertifiedBracket` enclosing
``\max_{I,J} \|[\hat h_I, \hat h_J]\|`` (`eq:exact-commutation`, `main.tex:1615`).
The headline guarantees this is exactly 0; the arb path certifies a ball with
``\mathrm{hi} \approx 0``:

```@example cert
res = certify_commutation(R)
(minimum(res), maximum(res))      # both ≈ 0 — exact commutation certified
```

```@example cert
0.0 ∈ res && maximum(res) ≤ 1e-12
```

## Reading the bracket

A `CertifiedBracket` exposes:

- `minimum(b)`, `maximum(b)` — the certified endpoints ``\mathrm{lo}``,
  ``\mathrm{hi}``;
- `0.0 ∈ b` — membership (the exact-commutation oracle uses this at
  ``\varepsilon = 0``);
- `width(b)` — ``\mathrm{hi} - \mathrm{lo}``, how tight the certificate is;
- `midpoint(b)` — ``(\mathrm{lo} + \mathrm{hi})/2``;
- `value(b)` — the optional point estimate (e.g. the double-path realized value),
  or `nothing` for a purely-certified bracket.

```@example cert
(width(res), midpoint(res))
```

See the [`CertifiedBracket`](../reference/api.md) docstring for the exact contract.

## What the cross-check ladder asserts

The certification is the project's primary cross-check (Rule 6): for
random/adversarial almost-commuting inputs at the hypothesis boundary, the output
provably satisfies the theorem's inequality and the empirical constant does not
exceed 216. The double path and the arb path at `prec=53` must agree — the double
path is the speed anchor, the arb path is the certificate. See
[Certified arithmetic](../explanation/certified_arithmetic.md) and
[The eps = 0 oracle](../tutorials/eps0_oracle.md).
