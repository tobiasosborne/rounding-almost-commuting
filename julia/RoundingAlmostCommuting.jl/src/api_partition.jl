# api_partition.jl — the HIGH-LEVEL idiomatic verbs over the C partition-function cores
# (rac_partition.h / rac_weyl.h; bead rac-gf8.8 of epic rac-gf8 "rounding vs PT vs
# exact"). These are the C (LAPACK) double-path thermodynamic potentials of a
# RacHamiltonian, the prec=53 anchor of the study's comparison plots.
#
# NAMING — TWO INDEPENDENT PATHS, KEPT DISTINCT (Rule 5/6). The pure-Julia exact
# diagonalization baseline (ed.jl) ALREADY exports `partition_function(H, beta)` and
# `free_energy(H, beta)` over a RacHamiltonian: a DIFFERENT code path (Julia eigvals on
# the Julia tensor-lift). The verbs HERE go through librac (rac_aclh_assemble_full_d +
# LAPACKE_zheev + the C lambda_min-shifted logsumexp). To keep the two paths nameable
# side by side (the test asserts they AGREE to 1e-10), the C verbs carry the `_c`
# suffix: `partition_function_c` / `free_energy_c`. The genuinely NEW verbs
# (`free_energy_commuting`, `partition_function_commuting`, `partition_function_transfer`,
# `lambda_min`) have no ED counterpart and take their plain names.
#
# KEEP-THE-ABORT-OUT-OF-JULIA (Rule 4, mirror of api.jl). The C cores HARD-ASSERT
# (SIGABRT, uncatchable from Julia) on beta <= 0 and on n outside 1..RAC_ACLH_MAX_QUBITS
# (=4) for the dense path; the commuting / transfer paths add commutation + chain-shape
# asserts. We PRE-CHECK beta and the dense n cap in Julia and throw a clean ArgumentError
# FIRST. (The commutation / chain-shape preconditions are the caller's contract, exactly
# as the eps-almost-commuting hypothesis is for round_hamiltonian; documented, not
# verified here — verifying would duplicate the C oracle the verb is meant to anchor.)

# RAC_ACLH_MAX_QUBITS (rac_aclh.h:101): the dense 2^n assembly cap. The dense partition
# verbs (partition_function_c / free_energy_c / partition_function_commuting) inherit it;
# partition_function_transfer is O(n) and NOT capped (rac_partition.h:141).
const _PARTITION_MAX_QUBITS = 4

# Re-assert beta > 0 (statistical mechanics; the C side aborts otherwise,
# rac_partition.h:69) before crossing the ABI.
_assert_beta(beta::Real, verb::AbstractString) =
    beta > 0 || throw(ArgumentError(
        "$verb: need beta > 0 (a partition function is defined for beta > 0), got beta=$beta " *
        "(the C core would abort the session, rac_partition.h:69)"))

# Re-assert the dense 2^n assembly cap (rac_partition.h:71); the O(n) transfer path skips it.
_assert_dense_cap(H::RacHamiltonian, verb::AbstractString) =
    1 ≤ nqubits(H) ≤ _PARTITION_MAX_QUBITS || throw(ArgumentError(
        "$verb: dense path needs 1 <= n <= $_PARTITION_MAX_QUBITS (RAC_ACLH_MAX_QUBITS, " *
        "rac_aclh.h:101), got n=$(nqubits(H)). Use the O(n) transfer path " *
        "(partition_function_transfer) for a commuting chain past n=4."))

"""
    partition_function_c(H::RacHamiltonian, beta::Real) -> Float64

The partition function `Z(beta) = Tr e^{-beta H} = sum_k e^{-beta lambda_k}` of the
2-local qubit Hamiltonian `H` at inverse temperature `beta > 0`, via the C core
`rac_partition_Z_d` (rac_partition.h:98): assemble the dense `2^n x 2^n` Hermitian
(`rac_aclh_assemble_full_d`), `LAPACKE_zheev('N')` for the spectrum, and the
lambda_min-shifted overflow-safe sum `Z = e^{-beta lmin} sum_k e^{-beta(lambda_k-lmin)}`.

The C (LAPACK) counterpart of the pure-Julia [`partition_function`](@ref) (ed.jl); the
two AGREE to ~1e-10 (the independent cross-check, test_partition.jl). `beta > 0`;
`1 <= n <= 4` (the dense `2^n` cap, rac_aclh.h:101 — use [`partition_function`](@ref)
or [`partition_function_transfer`](@ref) past `n=4`). May overflow at very large
`beta * ||H||` (use [`free_energy_c`](@ref), which works in log space).
"""
function partition_function_c(H::RacHamiltonian, beta::Real)::Float64
    _assert_beta(beta, "partition_function_c"); _assert_dense_cap(H, "partition_function_c")
    return _partition_Z(H, Float64(beta))
end

"""
    free_energy_c(H::RacHamiltonian, beta::Real) -> Float64

The Helmholtz free energy `f(beta) = -(1/beta) ln Z(beta)` of `H` at `beta > 0`, via the
C core `rac_free_energy_d` (rac_partition.h:105): the same lambda_min-shifted log-sum-exp
as [`partition_function_c`](@ref) but in LOG space —
`ln Z = -beta lmin + ln(sum_k e^{-beta(lambda_k-lmin)})` — so `f` stays FINITE where the
naive `Z` would overflow (large `beta * ||H||`). As `beta -> inf`, `f -> lambda_min(H)`.

The C (LAPACK) counterpart of the pure-Julia [`free_energy`](@ref) (ed.jl); the two
AGREE to ~1e-10. `beta > 0`; `1 <= n <= 4` (the dense cap).
"""
function free_energy_c(H::RacHamiltonian, beta::Real)::Float64
    _assert_beta(beta, "free_energy_c"); _assert_dense_cap(H, "free_energy_c")
    return _free_energy(H, Float64(beta))
end

"""
    partition_function_commuting(Hhat::RacHamiltonian, beta::Real) -> Float64

The CLASSICAL exact partition function `Z(beta) = Tr e^{-beta Hhat}` of an EXACTLY
COMMUTING 2-local qubit Hamiltonian `Hhat` (`[h_I, h_J] = 0`, eq:exact-commutation
main.tex:1614 — typically a [`round_hamiltonian`](@ref) output), via the C core
`rac_partition_commuting_d` (rac_partition.h:120). One eigendecomposition of a generic
real combination `C = sum_I r_I lift(h_I)` gives the JOINT eigenbasis `V`; each term's
per-config energy `lambda_I(c) = real(V' lift(h_I) V)_cc` is read off, `E(c) = sum_I
lambda_I(c)`, and `Z = sum_c e^{-beta E(c)}` (lambda_min-shifted). This is the classical
2-local spin model the rounding buys (cf. main.tex:1953).

Equals [`partition_function_c`](@ref) for a commuting `Hhat` to ~1e-12 (the C dense path
is its independent cross-check). FAIL-LOUD: the C side ASSERTS max pairwise commutator
`< 1e-10` FIRST (a non-commuting `Hhat` aborts the session) — pass a `round_hamiltonian`
output. `beta > 0`; `1 <= n <= 4` (the dense joint-eigenbasis cap).
"""
function partition_function_commuting(Hhat::RacHamiltonian, beta::Real)::Float64
    _assert_beta(beta, "partition_function_commuting")
    _assert_dense_cap(Hhat, "partition_function_commuting")
    return _partition_commuting(Hhat, Float64(beta))
end

"""
    free_energy_commuting(Hhat::RacHamiltonian, beta::Real) -> Float64

The free energy `f(beta) = -(1/beta) ln Z(beta)` of an EXACTLY COMMUTING `Hhat` computed
through its CLASSICAL exact-Z ([`partition_function_commuting`](@ref), the joint-eigenbasis
C core rac_partition.h:120) rather than a dense matrix exponential: `f = -(1/beta) ln
partition_function_commuting(Hhat, beta)`.

For a commuting `Hhat` this EQUALS the dense [`free_energy_c`](@ref) / pure-Julia
[`free_energy`](@ref) to ~1e-10 (the classical structure of the rounded model gives the
SAME free energy as the general dense path — the cross-check of test_partition.jl). The C
side ASSERTS exact commutation first. `beta > 0`; `1 <= n <= 4`.

NOTE the log is taken in Julia from the (positive) `Z`; for very large `beta * ||Hhat||`
where `Z` overflows, prefer the dense [`free_energy_c`](@ref) (which stays in log space).
"""
function free_energy_commuting(Hhat::RacHamiltonian, beta::Real)::Float64
    Z = partition_function_commuting(Hhat, beta)   # asserts beta>0, n<=4, commutation
    return -log(Z) / Float64(beta)
end

"""
    partition_function_transfer(Hhat::RacHamiltonian, beta::Real) -> Float64

The `O(n)` chain transfer-matrix partition function `Z(beta) = Tr e^{-beta Hhat}` of an
EXACTLY COMMUTING 1D OPEN-CHAIN Hamiltonian `Hhat = sum_i h_{i,i+1}` (edges exactly
`(i, i+1)`), via the C core `rac_partition_transfer_d` (rac_partition.h:152). For a
commuting chain `e^{-beta Hhat} = prod_e e^{-beta h_e}` (lem:com-ham-fast,
main.tex:1967), so `Z` is a 1D matrix-product-operator contraction with the shared qubit
as a bond index — an `O(n)` sweep that NEVER builds the `2^n` matrix, scaling past `n=4`.

Equals [`partition_function_commuting`](@ref) / [`partition_function_c`](@ref) to ~1e-10
on a rounded chain (the independent cross-checks). NOT capped at `n <= 4` (the point is
`O(n)`; `Z` may overflow to `+Inf` at large `n`, an extensive `ln Z`). FAIL-LOUD: the C
side ASSERTS a 1D chain shape AND adjacent-bond commutation first. `beta > 0`, `n >= 1`.
"""
function partition_function_transfer(Hhat::RacHamiltonian, beta::Real)::Float64
    _assert_beta(beta, "partition_function_transfer")
    nqubits(Hhat) ≥ 1 || throw(ArgumentError(
        "partition_function_transfer: need n >= 1, got n=$(nqubits(Hhat)) (rac_partition.h:151)"))
    return _partition_transfer(Hhat, Float64(beta))
end

"""
    lambda_min(M::AbstractMatrix) -> Float64
    lambda_min(H::RacHamiltonian) -> Float64

The smallest eigenvalue `lambda_min` via the C core `rac_lambda_min_herm_d`
(rac_weyl.h:75, `LAPACKE_zheev` eigenvalues-only ascending => `w[0]`; the double-path
companion of the already-bound certified `rac_lambda_min_herm_arb`). On a matrix `M` it
expects an `n x n` Hermitian (asserted C-side). On a `RacHamiltonian` it first assembles
the dense `2^n x 2^n` Hermitian ([`hamiltonian_matrix`](@ref)) — so it is the C ground
energy `lambda_min(H_full)`, the LAPACK counterpart of the pure-Julia
[`ground_energy`](@ref) (ed.jl, `LinearAlgebra.eigmin`); the two AGREE to ~1e-12
(the independent cross-check). The `RacHamiltonian` form is capped at `1 <= n <= 4`
(the dense `2^n` cap, rac_aclh.h:101) — use [`ground_energy`](@ref) for larger `n`.
"""
lambda_min(M::AbstractMatrix)::Float64 = _lambda_min_herm(M)

function lambda_min(H::RacHamiltonian)::Float64
    _assert_dense_cap(H, "lambda_min")
    return _lambda_min_herm(Matrix(hamiltonian_matrix(H)))
end
