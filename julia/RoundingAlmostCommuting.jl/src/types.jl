# types.jl — the two immutable INPUT value-types mirroring the C structs the
# rounding pipeline consumes (rac_round.h:95-106): RacTerm (rac_term_t) and
# RacHamiltonian (rac_hamiltonian_t). The OUTPUT type RacRounded (rac_rounded_t)
# lives in types_rounded.jl (house Rule 10, ≤200 LOC, split by input/output
# concern). Follows the sibling
# ../almost-idempotent-channels/julia/.../src/types_algebra.jl pattern: immutable
# structs, concrete storage, validating inner constructor (Rule 4 fail-loud),
# accessors next to their type, NO ccall (the C-data-driven verbs land with the C
# cores).
#
# STORAGE-LAYOUT CONTRACT (rac.h:17-27, load-bearing — pinned here, obeyed
# everywhere). A 2-local term crossing the C ABI is a ROW-MAJOR flat
# `double _Complex h[16]` (rac_round.h:97): the 4×4 matrix A is stored as the
# length-16 buffer with A[i*4 + j] = entry (i, j), i.e. a single 2×2 qubit
# operator is the 4 contiguous entries [A00, A01, A10, A11] (rac.h:23-24). The
# basis is |i_s i_r> with qubit s = HIGH bit (rac_round.h:92, rac_pauli.h layout).
# On the JULIA SIDE a RacTerm stores h as a 4×4 ComplexF64 Matrix (column-major
# native Julia); the ccall wrappers (separate bead) transpose into the C
# row-major flat buffer. Here we hold the logical 4×4 matrix; the (i,j) entry is
# h[i+1, j+1] in 1-based Julia indexing.

# ============================================================================
# RacTerm — a single 2-local term on the ordered pair (s,r) (rac_term_t,
# rac_round.h:95-98)
# ============================================================================

"""
    RacTerm(s, r, h::AbstractMatrix; n=nothing, atol=1e-9)

A single 2-local Hamiltonian term on the ORDERED qubit pair `(s, r)`,
`0 ≤ s < r` (`< n` when `n` is given), as a 4×4 Hermitian operator `h` in the
|i_s i_r> basis (qubit `s` = HIGH bit). Mirrors the C struct

    typedef struct { int s, r; double _Complex h[16]; } rac_term_t;   (rac_round.h:95-98)

A formally 1-local or 0-local term is STILL stored 4×4 (def:k-LH, main.tex:1106,
|I| ≤ 2): it acts as a multiple of I on the absent factor. The 4×4 is stored as a
column-major Julia `Matrix{ComplexF64}`; the ccall layer transposes to the C
row-major flat `h[16]` = [A00, A01, A10, A11, …] (rac.h:23-24).

Validation (Rule 4 fail-loud, asserting the thm:transforming-hamiltonian
hypotheses, main.tex:1605):
  * `0 ≤ s < r` (and `r < n` when `n` is supplied) — `ArgumentError` naming the
    offending indices (the C side asserts `0 ≤ s < r < n`, rac_round.h:96);
  * `h` is 4×4 — `DimensionMismatch`;
  * `h` is Hermitian to `atol` (`h_I` Hermitian, main.tex:1605) — `ArgumentError`
    naming the measured `‖h − h'‖`;
  * unit norm `‖h‖ ≤ 1 + nrm_atol` (`‖h_I‖ ≤ 1`, main.tex:1605; asserted at round
    time, rac_round.h:94) — `ArgumentError` naming the measured `‖h‖`.

`nrm_atol` (default `atol`) is the SEPARATE tolerance ABOVE 1 for the `‖h‖ ≤ 1 +
nrm_atol` check. It defaults to the tight `atol` for INPUT terms (the hypothesis is
`‖h_I‖ ≤ 1`), but the RETURN-PATH unmarshaller `_cterms_hamiltonian` (ccall_round.jl)
passes the ε-SCALED value `216 ε^{1/6}` (`_rounding_nrm_atol`) for ROUNDED OUTPUTS: the
rounding theorem and the C library (rac_round.c:46 asserts `‖h‖ ≤ 1` on INPUTS only) do
NOT constrain the output norm — snapping to `λ_max·I` plus the global pinch
reconstruction can legitimately produce a rounded term with `‖ĥ_I‖ > 1`, but only up to
the ceiling `‖ĥ_I‖ ≤ ‖h_I‖ + ‖ĥ_I − h_I‖ ≤ 1 + 216 ε^{1/6}`
(eq:overall-rounding-term-error, main.tex:1619; ≈1.1 at `ε = 1e-2` on generic terms).
The ε-scaled ceiling still rejects a genuinely garbage (e.g. norm-50) output at small
`ε`. The Hermiticity check stays at the tight `atol` on both paths.
"""
struct RacTerm
    s::Int                      # qubit index, 0 ≤ s < r  (rac_term_t.s)
    r::Int                      # qubit index, s < r < n  (rac_term_t.r)
    h::Matrix{ComplexF64}       # 4×4 Hermitian, ‖h‖ ≤ 1  (rac_term_t.h[16])
    # The VALIDATING inner constructor. Made the inner constructor (not an outer
    # method) so Julia does NOT auto-generate a permissive
    # RacTerm(::Int,::Int,::Matrix{ComplexF64}) that would shadow validation on an
    # exact-type call like RacTerm(0, 1, ::Matrix{ComplexF64}). Mirrors the
    # CertifiedBracket inner-constructor pattern (types_core.jl).
    function RacTerm(s::Integer, r::Integer, h::AbstractMatrix;
                     n::Union{Integer,Nothing}=nothing, atol::Real=1e-9,
                     nrm_atol::Real=atol)
        0 ≤ s || throw(ArgumentError("RacTerm: s=$s must be ≥ 0 (rac_round.h:96, 0 ≤ s < r < n)"))
        s < r || throw(ArgumentError("RacTerm: need s < r, got s=$s, r=$r (the ordered pair; rac_round.h:96)"))
        if n !== nothing
            r < n || throw(ArgumentError("RacTerm: need r < n, got r=$r, n=$n (rac_round.h:96)"))
        end
        size(h) == (4, 4) ||
            throw(DimensionMismatch("RacTerm: h is $(size(h)), expected (4, 4) (2-local 4×4 term, rac_round.h:97)"))
        H = Matrix{ComplexF64}(h)
        herm = opnorm(H - H')
        herm ≤ atol ||
            throw(ArgumentError("RacTerm: h not Hermitian — ‖h − h'‖ = $herm > atol = $atol " *
                                "(h_I must be Hermitian, main.tex:1605)"))
        nrm = opnorm(H)
        nrm ≤ 1 + nrm_atol ||
            throw(ArgumentError("RacTerm: ‖h‖ = $nrm > 1 (unit norm ‖h_I‖ ≤ 1 required, main.tex:1605)"))
        return new(Int(s), Int(r), H)
    end
end

"""
    support(t::RacTerm) -> Tuple{Int,Int}

The ordered qubit pair `(s, r)` the term acts on (`rac_term_t.{s,r}`).
"""
support(t::RacTerm) = (t.s, t.r)

"""
    matrix(t::RacTerm) -> Matrix{ComplexF64}

The 4×4 Hermitian term `h` (logical, |i_s i_r> basis; `rac_term_t.h`).
"""
matrix(t::RacTerm) = t.h

# ============================================================================
# RacHamiltonian — H = Σ_{(s,r)∈E} h_{s,r} (rac_hamiltonian_t, rac_round.h:100-106)
# ============================================================================

"""
    RacHamiltonian(n, terms::AbstractVector{RacTerm})

A 2-local qubit Hamiltonian `H = Σ_{(s,r)∈E} h_{s,r}` on `n` qubits with `m`
terms, at most one term per unordered pair. Mirrors the C struct

    typedef struct { int n, m; rac_term_t *terms; } rac_hamiltonian_t;   (rac_round.h:100-106)

This is the input `H` of thm:transforming-hamiltonian (main.tex:1601-1607). `m`
is derived as `length(terms)`.

Validation (Rule 4): `n ≥ 1` (rac_round.h:103); every term's `r < n`; at most one
term per unordered pair `{s, r}` (`rac_round.h:101`, "at most one term per
unordered pair") — duplicates raise `ArgumentError`.
"""
struct RacHamiltonian
    n::Int                      # number of qubits, n ≥ 1  (rac_hamiltonian_t.n)
    m::Int                      # number of terms = |E|     (rac_hamiltonian_t.m)
    terms::Vector{RacTerm}      # length-m                  (rac_hamiltonian_t.terms)
    # Validating inner constructor (m is DERIVED, not user-supplied): n ≥ 1, every
    # term's r < n, at most one term per unordered pair. Inner so no permissive
    # 3-field default is generated.
    function RacHamiltonian(n::Integer, terms::AbstractVector{RacTerm})
        n ≥ 1 || throw(ArgumentError("RacHamiltonian: n=$n must be ≥ 1 (rac_round.h:103)"))
        seen = Set{Tuple{Int,Int}}()
        for (k, t) in enumerate(terms)
            t.r < n || throw(ArgumentError(
                "RacHamiltonian: term $k acts on (s=$(t.s), r=$(t.r)) but r ≥ n=$n (rac_round.h:96)"))
            key = (t.s, t.r)
            key in seen && throw(ArgumentError(
                "RacHamiltonian: duplicate term on unordered pair {$(t.s), $(t.r)} " *
                "(at most one term per pair, rac_round.h:101)"))
            push!(seen, key)
        end
        return new(Int(n), length(terms), Vector{RacTerm}(terms))
    end
end

"""
    nqubits(H::RacHamiltonian) -> Int

The number of qubits `n` (`rac_hamiltonian_t.n`).
"""
nqubits(H::RacHamiltonian) = H.n

"""
    nterms(H::RacHamiltonian) -> Int

The number of terms `m = |E|` (`rac_hamiltonian_t.m`).
"""
nterms(H::RacHamiltonian) = H.m

"""
    terms(H::RacHamiltonian) -> Vector{RacTerm}

The length-`m` term list `{h_{s,r}}` (`rac_hamiltonian_t.terms`).
"""
terms(H::RacHamiltonian) = H.terms
