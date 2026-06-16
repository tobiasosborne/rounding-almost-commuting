# API reference

Every exported name of `RoundingAlmostCommuting`, grouped by role, rendered from
its docstring. The full Julia surface is bound: the qubit toolbox (`pinch`,
`snap`), the local Pauli bijection, the headline `round_hamiltonian`, the
arb-path certifiers, and the Section-6 application verbs.

## The module

```@docs
RoundingAlmostCommuting
```

## Index

```@index
Modules = [RoundingAlmostCommuting]
```

## The native bridge

```@docs
rac_version
librac_path
set_librac_path!
```

## Input value-types

The inputs of `thm:transforming-hamiltonian` (`main.tex:1601`), mirroring the C
structs the rounding pipeline consumes.

```@docs
RacTerm
RacHamiltonian
```

### `RacTerm` accessors

```@docs
support
matrix
```

### `RacHamiltonian` accessors

```@docs
nqubits
nterms
terms
```

## Output value-type

The rounded exactly-commuting output plus the Law-3 certification data.

```@docs
RacRounded
```

### `RacRounded` accessors

```@docs
rounded
term_errors
bound
max_term_error
max_pair_commutator
```

## The qubit toolbox (the proof verbs)

The two cleanest oracles in the paper — exact equalities — and the local-to-global
Pauli bijection.

```@docs
pinch
snap
pauli_decompose
pauli_recompose
```

## The headline rounding

```@docs
round_hamiltonian
```

## The certified (arb) path

The FLINT/arb rigorous two-sided certificates of the headline bounds.

```@docs
certify_term_error
certify_commutation
```

### The certified scalar

The arb path's rigorous two-sided bracket.

```@docs
CertifiedBracket
width
midpoint
value
```

## The Section-6 applications

The reduction, complexity, sampling, and simulation verbs.

```@docs
aclh_to_clh
in_np
poly_threshold
gibbs_reduction
gibbs_continuity_check
gibbs_trace_norm
comham_factorize
comham_sk_gate_count
hamsim_decompose
hamsim_gate_complexity
```

### Application result-types

```@docs
RacAclh
RacNpc
RacGibbs
RacComham
RacHamsim
```
