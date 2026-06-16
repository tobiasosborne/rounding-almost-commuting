# ccall_partition.jl — the low-level @ccall wrappers over the NEW partition-function
# cores (double path; rac_partition.h, bead rac-gf8.8 of epic rac-gf8 "rounding vs PT
# vs exact"): the dense partition function / free energy, the classical exact-Z of an
# exactly-commuting model, the O(n) chain transfer-matrix Z, plus the double-path
# smallest-eigenvalue extractor rac_lambda_min_herm_d (rac_weyl.h:75 — only the _arb
# companion rac_lambda_min_herm_arb was bound before, in ccall_arb_lemmas.jl). INTERNAL
# (underscore-prefixed, NOT exported); the public verbs (api_partition.jl) sit on top.
#
# WHY A SEPARATE FILE. These cores consume a rac_hamiltonian_t BY POINTER (exactly like
# the rounding driver and the §6 application cores), so they REUSE the _CTerm/_CHam
# mirrors + the _with_cham GC.@preserve helper from ccall_round.jl / ccall_apps.jl —
# no new struct mirror is needed (the cores return a plain `double` scalar, not a nested
# out-struct). Split out for the 200-LOC house limit (Rule 10); included AFTER
# ccall_apps.jl so _with_cham is in scope.
#
# THE C ABI (cited per binding, rac_partition.h / rac_weyl.h):
#   rac_partition_Z_d(const rac_hamiltonian_t *H, double beta)         -> double  (h:98)
#   rac_free_energy_d(const rac_hamiltonian_t *H, double beta)         -> double  (h:105)
#   rac_partition_commuting_d(const rac_hamiltonian_t *Hhat, double b) -> double  (h:120)
#   rac_partition_transfer_d(const rac_hamiltonian_t *Hhat, double b)  -> double  (h:152)
#   rac_lambda_min_herm_d(const double _Complex *H, int n)            -> double  (rac_weyl.h:75)
# The first four take the same rac_hamiltonian_t* the rounding driver does (n,m + a
# rac_term_t[] of (s,r,h[16]) row-major 4x4 terms); marshalled by _with_cham. The last
# takes a FLAT row-major n x n Hermitian (H[i*n+j]=(i,j), rac_weyl.h:72-73) as an
# interleaved double _Complex* — marshalled by _flatten_rc (marshal.jl), zero-copy.
#
# FAIL-LOUD ACROSS THE ABI (Rule 4). The C cores HARD-ASSERT their hypotheses (SIGABRT,
# which Julia cannot catch): beta > 0 and 1 <= n <= RAC_ACLH_MAX_QUBITS=4 for the dense
# Z / free-energy; ADDITIONALLY exact commutation (max pairwise commutator < 1e-10) for
# rac_partition_commuting_d, and the 1D-chain structure + adjacent-bond commutation for
# rac_partition_transfer_d. The public verbs (api_partition.jl) PRE-CHECK beta and the
# n cap in Julia first (keep-the-abort-out-of-Julia, mirror of api.jl); these internal
# wrappers assume the hypotheses hold.

# ----- _partition_Z / _free_energy: the dense path (rac_partition.h:98,105) -----

# _partition_Z(H, beta) -> Float64 = Tr e^{-beta H}, the dense lambda_min-shifted sum.
function _partition_Z(H::RacHamiltonian, beta::Float64)::Float64
    return _with_cham(H) do ham_ref
        ccall(_SYM_PARTITION_Z_D[], Cdouble, (Ptr{_CHam}, Cdouble), ham_ref, beta)
    end
end

# _free_energy(H, beta) -> Float64 = -(1/beta) ln Z, the dense lambda_min-shifted logZ.
function _free_energy(H::RacHamiltonian, beta::Float64)::Float64
    return _with_cham(H) do ham_ref
        ccall(_SYM_FREE_ENERGY_D[], Cdouble, (Ptr{_CHam}, Cdouble), ham_ref, beta)
    end
end

# ----- _partition_commuting / _partition_transfer: the commuting paths -----

# _partition_commuting(Hhat, beta) -> Float64 = Tr e^{-beta Hhat} via the joint
# eigenbasis (rac_partition.h:120). The C side ASSERTS max pairwise commutator < 1e-10
# FIRST (the commutation precondition); pass an exactly-commuting Hhat (a round_hamiltonian
# output) or the C driver aborts.
function _partition_commuting(Hhat::RacHamiltonian, beta::Float64)::Float64
    return _with_cham(Hhat) do ham_ref
        ccall(_SYM_PARTITION_COMMUTING_D[], Cdouble, (Ptr{_CHam}, Cdouble), ham_ref, beta)
    end
end

# _partition_transfer(Hhat, beta) -> Float64 = the O(n) chain transfer-matrix Z
# (rac_partition.h:152). The C side ASSERTS the input is a 1D open chain (each term on
# (i,i+1), every consecutive bond present once) AND adjacent-bond commutation; pass an
# exactly-commuting chain or the C driver aborts.
function _partition_transfer(Hhat::RacHamiltonian, beta::Float64)::Float64
    return _with_cham(Hhat) do ham_ref
        ccall(_SYM_PARTITION_TRANSFER_D[], Cdouble, (Ptr{_CHam}, Cdouble), ham_ref, beta)
    end
end

# ----- _lambda_min_herm: the double-path smallest eigenvalue (rac_weyl.h:75) -----

# _lambda_min_herm(M) -> Float64 = lambda_min(M) of an n x n Hermitian M via
# LAPACKE_zheev (eigenvalues only, ascending => w[0]). M is FLATTENED row-major
# (H[i*n+j]=(i,j), rac_weyl.h:72-73) into the interleaved double _Complex buffer and
# passed zero-copy. The C side asserts n >= 1 and M Hermitian.
function _lambda_min_herm(M::AbstractMatrix)::Float64
    n = LinearAlgebra.checksquare(M)
    flat = _flatten_rc(ComplexF64.(M), n, n)   # row-major n x n -> length-n^2 double _Complex
    return GC.@preserve flat ccall(_SYM_LAMBDA_MIN_HERM_D[], Cdouble,
                                   (Ptr{ComplexF64}, Cint), flat, Cint(n))
end
