# marshal.jl — the flat-array marshalling layer between Julia ComplexF64 matrices
# (column-major, 1-based) and the librac C ABI (row-major, 0-based, interleaved
# `double _Complex`). Mirrors the sibling
# ../almost-idempotent-channels/julia/.../src/{AlmostIdempotentChannels.jl:114-129
# (_flatten_kraus), ccall.jl:32-65 (_unflatten_kraus, _flatten_NN)} — but adapted
# to THIS project's complex ABI (see "COMPLEX-ABI CONVENTION" below). PURE
# MARSHALLING: no ccall here (the C-data-driven verbs land with the C cores); the
# helpers are INTERNAL (underscore-prefixed, NOT exported). bead rac-8f7.2.
#
# STORAGE-LAYOUT CONTRACT (rac.h:17-27, load-bearing). A complex r×c matrix
# crossing the C ABI is a length-(r*c) ROW-MAJOR buffer with
#     A[i*c + j] = entry (i, j)        (0-based C indices)
# A 2×2 op is the 4 contiguous entries [A00, A01, A10, A11] (rac.h:23-24); a 4×4
# 2-local term is the 16 contiguous entries (rac_round.h:97, rac_term_t.h[16]).
# Julia matrices are COLUMN-major, so flattening transposes: the (i,j) entry of a
# 1-based Julia matrix lands at flat index (i-1)*c + (j-1) + 1.
#
# COMPLEX-ABI CONVENTION (the design decision this bead pins). librac's C ABI uses
# interleaved C99 `double _Complex` buffers EVERYWHERE (rac.h:23-24, e.g.
# rac_2x2_opnorm_herm_d(const double _Complex A[4]), rac_round.h:97
# `double _Complex h[16]`) — NOT separate re/im arrays. Julia's `ComplexF64` is
# `Complex{Float64}`: two contiguous `Float64` laid out (re, im), which is the SAME
# bit layout as C99 `double _Complex`. So we pass a `Vector{ComplexF64}` directly
# as `ccall(..., (Ptr{ComplexF64},), v)` — a zero-copy, byte-exact match.
#
# This DIVERGES from the sibling AIC, which split each matrix into two
# `Vector{Float64}` (re, im) and passed `(Ptr{Cdouble}, Ptr{Cdouble})`. That was
# the faithful mirror of AIC's shim ABI, whose C functions took separate re/im
# pointers (aic_ucp_shim.h; ccall.jl:99-106). Here we mirror THIS project's C ABI,
# which is interleaved — so a single `Ptr{ComplexF64}` is the faithful choice. The
# convention is verified against a known C symbol (rac_2x2_opnorm_herm_d) in
# test_marshal.jl: a complex-off-diagonal fixture (σ_y = [0 i; -i 0]) pins the
# imaginary-part layout, not just the real part.
#
# FAIL LOUD (Rule 4): every flatten asserts its input matrix size and every
# unflatten asserts its input vector length, with an ArgumentError naming the
# offending size — a layout-size bug is this project's worst historical defect
# class (sibling ccall.jl:13).

# ----- 2×2 (a single qubit operator, 4 entries) -----

# Flatten a 2×2 ComplexF64 matrix into the row-major length-4 buffer
# [A00, A01, A10, A11] (rac.h:23-24). Returns a Vector{ComplexF64} passable as
# Ptr{ComplexF64} (the interleaved double _Complex ABI).
function _flatten_2x2(A::AbstractMatrix{<:Number})
    size(A) == (2, 2) || throw(ArgumentError(
        "_flatten_2x2: matrix is $(size(A)), expected (2, 2) (a single 2×2 qubit op, rac.h:23)"))
    return ComplexF64[A[1, 1], A[1, 2], A[2, 1], A[2, 2]]
end

# Inverse of _flatten_2x2: a row-major length-4 buffer → a 2×2 ComplexF64 matrix.
function _unflatten_2x2(v::AbstractVector{<:Number})
    length(v) == 4 || throw(ArgumentError(
        "_unflatten_2x2: vector has length $(length(v)), expected 4 (rac.h:23, [A00,A01,A10,A11])"))
    return ComplexF64[v[1] v[2]; v[3] v[4]]
end

# ----- generic r×c row-major flatten/unflatten (the shared transpose) -----

# Flatten an r×c ComplexF64 matrix into the row-major length-(r*c) buffer
# B[(i-1)*c + j] = A[i, j] (1-based; = A[i*c+j] in 0-based C). The transpose from
# Julia column-major to C row-major (rac.h:18-20).
function _flatten_rc(A::AbstractMatrix{<:Number}, r::Int, c::Int)
    size(A) == (r, c) || throw(ArgumentError(
        "_flatten_rc: matrix is $(size(A)), expected ($r, $c) (rac.h:18-20)"))
    B = Vector{ComplexF64}(undef, r * c)
    @inbounds for i in 1:r, j in 1:c
        B[(i - 1) * c + j] = A[i, j]
    end
    return B
end

# Inverse of _flatten_rc: a row-major length-(r*c) buffer → an r×c ComplexF64 matrix.
function _unflatten_rc(v::AbstractVector{<:Number}, r::Int, c::Int)
    length(v) == r * c || throw(ArgumentError(
        "_unflatten_rc: vector has length $(length(v)), expected $(r*c) = $r×$c (rac.h:18-20)"))
    A = Matrix{ComplexF64}(undef, r, c)
    @inbounds for i in 1:r, j in 1:c
        A[i, j] = v[(i - 1) * c + j]
    end
    return A
end

# ----- 4×4 (a 2-local term, 16 entries) -----

# Flatten a 4×4 ComplexF64 matrix into the row-major length-16 buffer
# h[i*4 + j] = entry (i, j) (rac_round.h:97, rac_term_t.h[16]; the 2-local term
# layout in the |i_s i_r> basis). Returns a Vector{ComplexF64} (the interleaved
# double _Complex ABI).
_flatten_4x4(A::AbstractMatrix{<:Number}) = _flatten_rc(A, 4, 4)

# Inverse of _flatten_4x4: a row-major length-16 buffer → a 4×4 ComplexF64 matrix.
_unflatten_4x4(v::AbstractVector{<:Number}) = _unflatten_rc(v, 4, 4)

# ----- RacHamiltonian → flat (s, r, h) for a rac_hamiltonian_t ccall -----

#=
Internal marshaller: `RacHamiltonian` → the parallel flat arrays a future ccall
layer assembles a `rac_hamiltonian_t` from. The C struct is
`{int n, m; rac_term_t *terms}` with `rac_term_t = {int s, r; double _Complex h[16]}`
(rac_round.h:95-106). From Julia we marshal it to:
  * `n :: Cint`, `m :: Cint`         — the qubit/term counts,
  * `s :: Vector{Cint}` (length m)   — each term's lower qubit index,
  * `r :: Vector{Cint}` (length m)   — each term's upper qubit index,
  * `h :: Vector{ComplexF64}` (length 16m) — the terms' 4×4 row-major buffers
    CONCATENATED in term order: term k occupies h[(k-1)*16 + 1 : k*16], itself the
    [A00,A01,A10,…] layout of _flatten_4x4.
The C glue can build `rac_term_t terms[m]` from these (s[k], r[k], h[(k-1)*16 ..])
without further transposition. Returns a NamedTuple `(n, m, s, r, h)`. The `h`
Vector is passable as `Ptr{ComplexF64}` (the interleaved double _Complex ABI).
=#
function _flatten_hamiltonian(H::RacHamiltonian)
    n = Cint(nqubits(H))
    m = nterms(H)
    s = Vector{Cint}(undef, m)
    r = Vector{Cint}(undef, m)
    h = Vector{ComplexF64}(undef, 16 * m)
    for (k, t) in enumerate(terms(H))
        s[k] = Cint(t.s)
        r[k] = Cint(t.r)
        base = (k - 1) * 16
        flat = _flatten_4x4(matrix(t))     # 4×4 → row-major length-16
        @inbounds for q in 1:16
            h[base + q] = flat[q]
        end
    end
    return (n = n, m = Cint(m), s = s, r = r, h = h)
end
