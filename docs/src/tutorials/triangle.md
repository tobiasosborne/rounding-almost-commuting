# The worked triangle

After this tutorial you will know the paper's two worked triangle examples — the
end-to-end ground truth this project tests against (`main.tex:483` abstract,
`main.tex:748` concrete). Every code block is **executed** against `librac.so` at
build time.

## The abstract triangle (`main.tex:483`)

The simplest non-trivial example is an ``\varepsilon``-almost-commuting 2-local
Hamiltonian on a three-qubit triangle (`main.tex:484`):

```math
H = h_{1,2} + h_{1,3} + h_{2,3},
```

with all three pairwise commutators bounded (`main.tex:490`):

```math
\|[h_{1,2}, h_{1,3}]\| \le \varepsilon, \quad
\|[h_{1,3}, h_{2,3}]\| \le \varepsilon, \quad
\|[h_{1,2}, h_{2,3}]\| \le \varepsilon, \qquad \varepsilon \in (0,1).
```

The goal is an exactly commuting ``\hat H = \hat h_{1,2} + \hat h_{1,3} + \hat
h_{2,3}`` with ``[\hat h_{1,2}, \hat h_{1,3}] = [\hat h_{1,3}, \hat h_{2,3}] =
[\hat h_{1,2}, \hat h_{2,3}] = 0``, preserving locality and nearby:
``\|h_{i,j} - \hat h_{i,j}\| \le \delta(\varepsilon)`` with ``\delta(\varepsilon)
\to 0`` as ``\varepsilon \to 0`` (`main.tex:492`). The walk-through reduces each
term to single-qubit Pauli coefficients, applies the gap-or-snap decision per
coefficient (`main.tex:528`), and pinches everything by the per-qubit pivots
(`main.tex:507-535`).

## The concrete triangle (`main.tex:826`–`910`)

The second worked example fixes explicit terms (`main.tex:826-830`):

```math
h_{1,2} = X \otimes |0\rangle\langle 0|_2 + \tfrac{1}{100}\, Z \otimes |1\rangle\langle 1|_2, \quad
h_{2,3} = |0\rangle\langle 0|_2 \otimes X + \tfrac{1}{100}\, |1\rangle\langle 1|_2 \otimes Z, \quad
h_{1,3} = X \otimes X.
```

```@example tri
using RoundingAlmostCommuting, LinearAlgebra

X = ComplexF64[0 1; 1 0]; Z = ComplexF64[1 0; 0 -1]; I2 = Matrix{ComplexF64}(I, 2, 2)
P0 = ComplexF64[1 0; 0 0]; P1 = ComplexF64[0 0; 0 1]   # |0><0|, |1><1|

h12 = kron(X, P0) + (1/100) * kron(Z, P1)   # qubits (1,2)  main.tex:826
h13 = kron(X, X)                            # qubits (1,3)  main.tex:830
h23 = kron(P0, X) + (1/100) * kron(P1, Z)   # qubits (2,3)  main.tex:828
H = RacHamiltonian(3, [RacTerm(0,1,h12), RacTerm(0,2,h13), RacTerm(1,2,h23)])
(nqubits(H), nterms(H))
```

The paper hand-chooses the pivots (`main.tex:861`, `879`, `894`):

```math
R_1 = X_1, \qquad R_2 = |0\rangle\langle 0|_2, \qquad R_3 = X_3,
```

and obtains the rounded terms (`main.tex:906-908`):

```math
\hat h_{1,2} = X_1 \otimes |0\rangle\langle 0|_2, \quad
\hat h_{1,3} = X_1 \otimes X_3, \quad
\hat h_{2,3} = |0\rangle\langle 0|_2 \otimes X_3,
```

which "now commute exactly" (`main.tex:910`).

## Reproducing the published ``\hat h_{i,j}`` from the bound verbs

Each rounded term is the double pinch ``\hat h_{i,j} = (\mathcal{P}_{R_i} \otimes
\mathcal{P}_{R_j})(h_{i,j})`` (`lemma:double-extra-cheese`, `main.tex:1803`,
`main.tex:1809`). Because pinching one tensor factor commutes with pinching the
other, we can assemble it factor-by-factor straight from the bound `pinch` and
`pauli_decompose` verbs:

```@example tri
# σ-basis (σ^0=I, σ^1=X, σ^2=Y, σ^3=Z), the second-factor Pauli operators.
σ = (I2, X, ComplexF64[0 -im; im 0], Z)

# (P_Rs ⊗ P_Rr)(h) = Σ_a pinch(Rs, A^(a)) ⊗ pinch(Rr, σ^(a)),
# where A^(a) = pauli_decompose(h) are the components about the high (s) factor.
function double_pinch(h, Rs, Rr)
    comps = pauli_decompose(h)
    out = zeros(ComplexF64, 4, 4)
    for a in 1:4
        out .+= kron(pinch(Rs, comps[a]), pinch(Rr, Matrix{ComplexF64}(σ[a])))
    end
    return out
end

hat12 = double_pinch(h12, X, P0)   # expect X ⊗ |0><0|
hat13 = double_pinch(h13, X, X)    # expect X ⊗ X
hat23 = double_pinch(h23, P0, X)   # expect |0><0| ⊗ X
nothing # hide
```

The three rounded terms match the paper's closed forms to machine precision
(`main.tex:906-908`):

```@example tri
(opnorm(hat12 - kron(X, P0)),
 opnorm(hat13 - kron(X, X)),
 opnorm(hat23 - kron(P0, X)))      # all ≈ 0
```

This is the project's concrete end-to-end oracle, reproduced independently in
`tools/oracle_triangle.jl` (which re-derives the same ``\hat h_{i,j}`` with
`LinearAlgebra` eigenprojectors — a second realization in a different code path,
not a `ccall` into librac).

## The headline verb on the same input

The headline `round_hamiltonian` selects its pivots **mechanically** (the Case-2b
argmax of `main.tex:1709`), which differ from the paper's hand-chosen pivots, so it
produces a *different, equally-valid* rounding — still exactly commuting and within
the bound, but not the published ``\hat h_{i,j}`` verbatim (this is `FINDINGS §A3`,
documented in the `round_hamiltonian` docstring):

```@example tri
R = round_hamiltonian(H, 0.02)
(bound(R), max_term_error(R), max_pair_commutator(R))
```

Both oracles hold for it — exact commutation and the per-term bound
(`eq:exact-commutation`, `main.tex:1615`; `eq:overall-rounding-term-error`,
`main.tex:1619`):

```@example tri
max_pair_commutator(R) ≤ 1e-12 && max_term_error(R) ≤ bound(R)
```

## The three oracles, in one place

1. **Exact commutation** of the output (`eq:exact-commutation`, `main.tex:1615`).
2. **Per-term error within ``216\,\varepsilon^{1/6}``**
   (`eq:overall-rounding-term-error`, `main.tex:1619`).
3. **Agreement with the paper's explicit ``\hat h_{i,j}``** under the published
   pivots (`main.tex:906-908`) — the `double_pinch` block above.

## Where to go next

- [The pinch/snap pipeline](pipeline.md) — the gap-or-snap decision in detail.
- [Certify the rounding bound](../howto/certify_bound.md) — the arb-path
  certificate that the empirical constant stays at or below 216.
