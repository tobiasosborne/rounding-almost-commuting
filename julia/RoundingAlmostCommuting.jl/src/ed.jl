# ed.jl — the UNCAPPED exact-diagonalization baseline for a `RacHamiltonian` (epic
# rac-gf8, bead rac-gf8.3). Tensor-lifts each 2-local term of `H = Σ_{(s,r)∈E} h_{s,r}`
# (the input of thm:transforming-hamiltonian, main.tex:1601) to the full 2^n dense
# Hermitian and reads the ground energy / spectrum / partition function / free energy by
# LinearAlgebra (`eigmin`, `eigvals`). Pure Julia (LinearAlgebra only); reuses the
# existing `round_hamiltonian` verb in the tests, not here.
#
# WHY UNCAPPED. The C application cores (rac_aclh / rac_gibbs / rac_comham) tensor-lift
# via `rac_aclh_assemble_full_d` but HARD-CAP at RAC_ACLH_MAX_QUBITS=4 (rac_aclh.h:101,
# 2^4=16) — they only ever needed n≤4 for the worked triangle. The condensed-matter
# study (rac-gf8) needs the TFIM ground energy at n=8,10,12 to compare against the
# free-fermion solver (freefermion.jl). `rac_round_hamiltonian_d` itself has NO n cap
# (it is O(m); src/rac_round.c:55), so the rounded model is available at any n; only the
# dense ED baseline was capped. This file is that uncapped dense ED, in Julia.
#
# LAYOUT (load-bearing; pinned to the C ABI, rac_pauli.h:31-49, rac_round.h:92). The
# GLOBAL computational basis is |b_0 b_1 … b_{n-1}> with qubit 0 the HIGH bit: the basis
# index of the configuration (b_0,…,b_{n-1}) is Σ_q b_q · 2^{n-1-q}. A term on the
# ordered pair (s,r) is a 4×4 in the |i_s i_r> basis with qubit s the HIGH bit of the
# pair: its 4×4 row/col index is 2·i_s + i_r. The lift places h's (2 i_s+i_r, 2 j_s+j_r)
# entry at the global (I,J) whose bits at positions s,r are (i_s,i_r)/(j_s,j_r) and which
# AGREE on every other bit (identity on the complement). This reproduces the C
# `rac_aclh_assemble_full_d` output bit-for-bit for n≤4 (asserted in test_ed.jl), then
# extends to any n. (.cmx_scope.json codebase-inventory: qubit 0 = HIGH factor.)
#
# GROUND TRUTH (.cmx_scope.json OBJECTIVE 1; Pfeuty 1970; Sachdev "Quantum Phase
# Transitions" Ch. 4). For the PERIODIC TFIM the dense-ED ground energy equals the
# antiperiodic (Neveu-Schwarz) free-fermion finite-N sum to machine precision even in
# the ordered phase g<1 (the global ground state lives in the even-parity sector); the
# rounded model is the classical Ising chain whose partition function is a CLASSICAL
# sum over the 2^n diagonal energies (Z_round transfer-matrix-exact, OBJECTIVE 3).

using LinearAlgebra

# ============================================================================
# hamiltonian_matrix — the uncapped dense tensor-lift H_full = Σ lift(h_{s,r})
# ============================================================================

# Lift a single 2-local term to the full 2^n dense matrix (the C-ABI index map above).
function _lift_term(n::Integer, t::RacTerm)
    s, r = t.s, t.r
    h = t.h
    d = 1 << n
    full = zeros(ComplexF64, d, d)
    ws = 1 << (n - 1 - s)                # bit weight of qubit s (HIGH within the pair)
    wr = 1 << (n - 1 - r)               # bit weight of qubit r
    mask = ~(ws | wr)                    # the complement bits that must agree (identity)
    for I in 0:d-1, J in 0:d-1
        (I & mask) == (J & mask) || continue
        is = (I >> (n - 1 - s)) & 1; ir = (I >> (n - 1 - r)) & 1
        js = (J >> (n - 1 - s)) & 1; jr = (J >> (n - 1 - r)) & 1
        full[I+1, J+1] = h[2*is + ir + 1, 2*js + jr + 1]
    end
    return full
end

"""
    hamiltonian_matrix(H::RacHamiltonian) -> Hermitian{ComplexF64,Matrix{ComplexF64}}

The full `2^n × 2^n` dense Hermitian `H_full = Σ_{(s,r)∈E} lift(h_{s,r})` of the
2-local qubit Hamiltonian `H` (the input of thm:transforming-hamiltonian,
main.tex:1601), each term tensor-lifted with identity on the absent qubits. The
GLOBAL basis is `|b_0 … b_{n-1}>` with qubit `0` the HIGH bit (the librac ABI,
rac_pauli.h:31-49); the result reproduces the C `rac_aclh_assemble_full_d`
(`_aclh_assemble_full`) bit-for-bit where the n≤4 cap permits (test_ed.jl), then
extends UNCAPPED — the value-add of this baseline (the C cores hard-cap at
RAC_ACLH_MAX_QUBITS=4, rac_aclh.h:101).

Cost is `O(m · 4^n)` time and `O(4^n)` memory: dense ED is practical to about
`n ≈ 14` (2^14 = 16384). For larger `n` use the structure-exploiting routes (the
free-fermion solver freefermion.jl for the TFIM, or the classical transfer matrix
for the commuting rounded model).
"""
function hamiltonian_matrix(H::RacHamiltonian)
    n = nqubits(H)
    d = 1 << n
    M = zeros(ComplexF64, d, d)
    for t in terms(H)
        M .+= _lift_term(n, t)
    end
    return Hermitian(M)
end

# ============================================================================
# ground_energy / spectrum — λ_min and the full spectrum by LinearAlgebra
# ============================================================================

"""
    ground_energy(H::RacHamiltonian) -> Float64

The ground-state energy `λ_min(H_full)` of the assembled dense Hamiltonian
([`hamiltonian_matrix`](@ref)), by `LinearAlgebra.eigmin`. For a TFIM built by
`tfim_chain(n, J, h)` the input `H` is the WHOLE-H-rescaled model (every
`‖h_I‖ ≤ 1`), so the physical ground energy is `ground_energy(H) / s`, and the
physical energy per site is `ground_energy(H) / s / n` — which equals the
finite-N free-fermion energy `tfim_gs_energy_finite(n, h/J)` (freefermion.jl) to
< 1e-8 (the bead acceptance cross-check; we get ~1e-15). UNCAPPED in `n`.
"""
ground_energy(H::RacHamiltonian)::Float64 = eigmin(hamiltonian_matrix(H))

"""
    spectrum(H::RacHamiltonian) -> Vector{Float64}

The full real eigenvalue spectrum of the dense `H_full` ([`hamiltonian_matrix`](@ref)),
ascending, by `LinearAlgebra.eigvals` on the `Hermitian` lift. `minimum(spectrum(H))
== ground_energy(H)`. Length `2^n`; UNCAPPED (the C cores cap at 2^4).
"""
spectrum(H::RacHamiltonian)::Vector{Float64} = eigvals(hamiltonian_matrix(H))

# ============================================================================
# Partition function / free energy — Z = Tr e^{-βH}, log-sum-exp stable
# ============================================================================

# Stable log Z from a spectrum: shift by λ_min so the largest Boltzmann weight is 1
# (e^{-β(λ-λ_min)} ≤ 1), avoiding overflow at large β·‖H‖ (the same shift the C Gibbs
# core uses, src/rac_gibbs.c:76). logZ = -β λ_min + log Σ_k e^{-β(λ_k - λ_min)}.
_logZ_from_spectrum(ev::AbstractVector{<:Real}, β::Real) =
    (e0 = minimum(ev); -β * e0 + log(sum(exp(-β * (e - e0)) for e in ev)))

"""
    log_partition_function(H::RacHamiltonian, β::Real) -> Float64

The log partition function `log Z(β) = log Tr e^{-βH}` of the dense `H_full`
([`hamiltonian_matrix`](@ref)), computed by a λ_min-shifted log-sum-exp over the
[`spectrum`](@ref) (overflow-stable at large `β·‖H‖`, the shift of src/rac_gibbs.c:76).
The numerically robust primitive the other thermodynamic verbs are built on. `β > 0`.
"""
function log_partition_function(H::RacHamiltonian, β::Real)::Float64
    β > 0 || throw(ArgumentError("log_partition_function: β=$β must be > 0"))
    return _logZ_from_spectrum(spectrum(H), β)
end

"""
    partition_function(H::RacHamiltonian, β::Real) -> Float64

The partition function `Z(β) = Tr e^{-βH} = exp(log_partition_function(H, β))` of the
dense `H_full`. May overflow for very large `β·‖H‖` (the log form
[`log_partition_function`](@ref) is the stable primitive); use the log form for
free energies. `β > 0`.
"""
partition_function(H::RacHamiltonian, β::Real)::Float64 =
    exp(log_partition_function(H, β))

"""
    free_energy(H::RacHamiltonian, β::Real) -> Float64

The total free energy `F(β) = -(1/β) log Z(β)` of the dense `H_full`. As `β → ∞`,
`F → λ_min = ground_energy(H)` (the ground state dominates). `β > 0`.
"""
free_energy(H::RacHamiltonian, β::Real)::Float64 =
    -log_partition_function(H, β) / β

"""
    free_energy_density(H::RacHamiltonian, β::Real) -> Float64

The free energy PER SITE `f(β) = -(1/(β n)) log Z(β)` of the dense `H_full`. As
`β → ∞`, `f → ground_energy(H) / n`. For a `tfim_chain`-rescaled input divide by `s`
to recover the physical density. `β > 0`. (Distinct from
`tfim_free_energy_density(β, g)` in freefermion.jl, which is the THERMODYNAMIC-limit
free-fermion density; this is the finite-n dense-ED density.)
"""
free_energy_density(H::RacHamiltonian, β::Real)::Float64 =
    -log_partition_function(H, β) / (β * nqubits(H))

# ============================================================================
# classical_log_partition_function — Z for an exactly-commuting / classical model
# ============================================================================

"""
    classical_log_partition_function(H::RacHamiltonian, β::Real; atol=1e-9) -> Float64

The log partition function of a CLASSICAL (computational-basis-diagonal) Hamiltonian,
summed directly over the `2^n` diagonal energies — NO eigendecomposition. The output
`Ĥ` of [`round_hamiltonian`](@ref) on a TFIM is exactly the classical Ising chain
`-sJ Σ ZZ` (the global Z-basis pinch discards the field, lemma:double-extra-cheese,
main.tex:1803), hence diagonal; its `Z_round` is this classical sum (transfer-matrix-
exact, .cmx_scope.json OBJECTIVE 3) and equals [`log_partition_function`](@ref) to
< 1e-12 — the cross-check that the rounded model is genuinely classical.

FAIL-LOUD (Rule 4): asserts `H_full` is diagonal to `atol` in the computational basis
(off-diagonal operator norm ≤ `atol`); throws `ArgumentError` naming the residual
otherwise (a non-commuting / off-diagonal `H` is NOT a classical model and must go
through the dense [`log_partition_function`](@ref) instead). `β > 0`.
"""
function classical_log_partition_function(H::RacHamiltonian, β::Real; atol::Real=1e-9)::Float64
    β > 0 || throw(ArgumentError("classical_log_partition_function: β=$β must be > 0"))
    M = Matrix(hamiltonian_matrix(H))
    offdiag = opnorm(M - Diagonal(M))
    offdiag ≤ atol || throw(ArgumentError(
        "classical_log_partition_function: H is not diagonal in the computational " *
        "basis — off-diagonal ‖H − diag(H)‖ = $offdiag > atol = $atol. A non-classical " *
        "(off-diagonal) H must use log_partition_function (dense ED) instead."))
    return _logZ_from_spectrum(real.(diag(M)), β)
end
