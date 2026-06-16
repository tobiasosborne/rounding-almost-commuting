# test_marshal.jl — the flat-array marshalling suite (bead rac-8f7.2). Mirrors the
# sibling round-trip cross-check ../almost-idempotent-channels/.../test/test_core.jl:27-59
# (T1 choi_diff), adapted to THIS project's interleaved double _Complex ABI.
#
# Cross-checks (Rule 5/7 — every assertion checks a known value, a bit-exact
# round-trip, or a named error at the size boundary; NO "runs without errors"):
#   M1  byte-exact flatten/unflatten round-trip of a random complex 4×4 (and 2×2);
#   M2  wrong-size inputs throw ArgumentError (both flatten and unflatten);
#   M3  row-major layout is correct AND distinct from column-major vec (a
#       layout-discriminating fixture, not a symmetric one that would re-blind it);
#   M4  the COMPLEX-ABI CONVENTION (Vector{ComplexF64} as Ptr{ComplexF64} matching
#       C99 double _Complex) matches what a ccall to a known C symbol returns —
#       σ_y = [0 i; -i 0] pins the imaginary layout, not just the real part;
#   M5  the RacHamiltonian → flat (n,m,s,r,h) marshaller, with each term's 16-entry
#       block recovering the original 4×4 bit-for-bit.
#
# Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra` from runtests.jl.
# Reaches the INTERNAL helpers via the module-qualified name (they are not
# exported, mirroring the sibling's underscore-prefixed marshalling helpers).

using Libdl  # for the M4 raw-ccall convention check against a known C symbol

const _RAC = RoundingAlmostCommuting

@testset "M1 byte-exact round-trip: _flatten/_unflatten (4×4 and 2×2)" begin
    # A random GENUINELY-complex 4×4 (max|imag| ≫ 0): a real-only fixture would
    # silently make the imaginary-layout half of the round-trip a no-op and reblind
    # the test (sibling T1 NIT, test_core.jl:32-38). === is bit-for-bit equality.
    rng_seed = 0x5a17  # fixed for reproducibility; any seed exercises the same path
    M4 = ComplexF64[
        (1.0 + 2.0im) (3.5 - 0.25im) (-0.5 + 4.0im) (7.0 + 0.0im);
        (0.0 - 1.0im) (2.0 + 2.0im)  (1.25 - 3.0im) (-4.0 - 0.5im);
        (8.0 + 0.0im) (-0.75 + 1.5im) (3.0 + 3.0im) (0.5 - 6.0im);
        (-2.0 + 0.0im) (1.0 + 1.0im) (-3.5 + 0.0im) (9.0 - 2.0im)]
    @test maximum(abs.(imag.(M4))) > 1.0   # guard: the fixture truly exercises imag
    flat = _RAC._flatten_4x4(M4)
    @test length(flat) == 16
    back = _RAC._unflatten_4x4(flat)
    @test back == M4                       # byte-for-byte (ComplexF64 ==, no tol)
    @test all(back .=== M4)                # === bit-identity, incl signed zeros

    M2 = ComplexF64[(1.0 - 2.0im) (0.0 + 3.0im); (5.0 + 0.0im) (-1.0 - 1.0im)]
    flat2 = _RAC._flatten_2x2(M2)
    @test length(flat2) == 4
    @test _RAC._unflatten_2x2(flat2) == M2
    @test all(_RAC._unflatten_2x2(flat2) .=== M2)
end

@testset "M2 wrong-size input throws ArgumentError (flatten + unflatten)" begin
    # flatten: a 3×3 is neither 2×2 nor 4×4
    @test_throws ArgumentError _RAC._flatten_4x4(zeros(ComplexF64, 3, 3))
    @test_throws ArgumentError _RAC._flatten_4x4(zeros(ComplexF64, 4, 3))
    @test_throws ArgumentError _RAC._flatten_2x2(zeros(ComplexF64, 4, 4))
    # the error names the offending size (helps debugging a layout bug)
    err = try _RAC._flatten_4x4(zeros(ComplexF64, 2, 2)); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("(2, 2)", err.msg) && occursin("(4, 4)", err.msg)
    # unflatten: wrong vector length
    @test_throws ArgumentError _RAC._unflatten_4x4(zeros(ComplexF64, 15))
    @test_throws ArgumentError _RAC._unflatten_4x4(zeros(ComplexF64, 17))
    @test_throws ArgumentError _RAC._unflatten_2x2(zeros(ComplexF64, 3))
    err2 = try _RAC._unflatten_4x4(zeros(ComplexF64, 9)); nothing catch e; e end
    @test err2 isa ArgumentError
    @test occursin("9", err2.msg) && occursin("16", err2.msg)
    # non-vacuity: the CORRECT sizes do NOT throw (the guard fires on size only)
    @test _RAC._flatten_4x4(zeros(ComplexF64, 4, 4)) isa Vector{ComplexF64}
    @test _RAC._unflatten_4x4(zeros(ComplexF64, 16)) isa Matrix{ComplexF64}
end

@testset "M3 row-major layout (rac.h:18-20) — and distinct from col-major vec" begin
    # A layout-discriminating 2×2: distinct off-diagonals so row- vs column-major
    # differ. _flatten_2x2 must put A[1,2] at index 2 (the A01 slot), A[2,1] at 3.
    A = ComplexF64[(1.0) (2.0im); (-2.0im) (1.0)]
    flat = _RAC._flatten_2x2(A)
    @test flat == ComplexF64[A[1, 1], A[1, 2], A[2, 1], A[2, 2]]
    @test flat[2] == A[1, 2]               # row-major: A01 at index 2
    @test flat[3] == A[2, 1]               # row-major: A10 at index 3
    @test flat != vec(A)                   # vec is COLUMN-major; layouts differ here

    # 4×4 _flatten_rc transpose: index (i-1)*4 + j must hold A[i,j].
    M = reshape(ComplexF64.(1:16) .+ im .* ComplexF64.(101:116), 4, 4)
    f = _RAC._flatten_4x4(M)
    for i in 1:4, j in 1:4
        @test f[(i - 1) * 4 + j] == M[i, j]
    end
    @test f != vec(M)                      # row-major flat ≠ column-major vec(M)
end

@testset "M4 complex-ABI convention: Ptr{ComplexF64} matches a known C symbol" begin
    # The pinned convention (marshal.jl): pass Vector{ComplexF64} as Ptr{ComplexF64},
    # byte-matching C99 double _Complex. Verify it against rac_2x2_opnorm_herm_d /
    # rac_2x2_gap_d (rac_qubit2x2.h:77, :73) on KNOWN-VALUE Hermitian 2×2 inputs,
    # including a complex-off-diagonal fixture that pins the imaginary layout.
    h = _RAC._LIBRAC_HANDLE[]
    @test h != C_NULL
    opnorm_sym = Libdl.dlsym(h, :rac_2x2_opnorm_herm_d)
    gap_sym = Libdl.dlsym(h, :rac_2x2_gap_d)

    # diag [2, -1] → opnorm 2 (real-only; pins scale + diagonal slots).
    Ad = _RAC._flatten_2x2(ComplexF64[2.0 0.0; 0.0 -1.0])
    nd = GC.@preserve Ad ccall(opnorm_sym, Cdouble, (Ptr{ComplexF64},), Ad)
    @test nd ≈ 2.0

    # σ_y = [0 i; -i 0] → opnorm 1, gap 2. This is the GENUINELY-COMPLEX fixture:
    # if ComplexF64→Ptr{ComplexF64} got the imaginary layout wrong, a Hermitian
    # σ_y would be mis-read as non-Hermitian / wrong-eig and these would fail.
    σy = _RAC._flatten_2x2(ComplexF64[0.0 im; -im 0.0])
    ny = GC.@preserve σy ccall(opnorm_sym, Cdouble, (Ptr{ComplexF64},), σy)
    @test ny ≈ 1.0
    gy = GC.@preserve σy ccall(gap_sym, Cdouble, (Ptr{ComplexF64},), σy)
    @test gy ≈ 2.0                          # eigs ±1, gap = |1 − (−1)| = 2

    # mutation guard: a Hermitian with complex off-diagonal 2i ([1, 2i; -2i, 1]),
    # gap 4, exercises the row-major off-diagonal placement through the ccall too.
    M = _RAC._flatten_2x2(ComplexF64[1.0 2im; -2im 1.0])
    gM = GC.@preserve M ccall(gap_sym, Cdouble, (Ptr{ComplexF64},), M)
    @test gM ≈ 4.0
end

@testset "M5 RacHamiltonian → flat (n,m,s,r,h) marshaller" begin
    σx = ComplexF64[0 1; 1 0]; σz = ComplexF64[1 0; 0 -1]; I2 = ComplexF64[1 0; 0 1]
    h0 = ComplexF64(0.5) .* kron(σx, I2)            # 4×4 Hermitian, on (0,1)
    h1 = ComplexF64(0.5) .* kron(σz, σx)            # 4×4 Hermitian, on (1,2)
    H = RacHamiltonian(3, [RacTerm(0, 1, h0; n=3), RacTerm(1, 2, h1; n=3)])
    fl = _RAC._flatten_hamiltonian(H)
    @test fl.n == Cint(3)
    @test fl.m == Cint(2)
    @test fl.s == Cint[0, 1]
    @test fl.r == Cint[1, 2]
    @test length(fl.h) == 32                         # 16 per term × 2 terms
    # each term's 16-entry block recovers the original 4×4 bit-for-bit, row-major
    @test _RAC._unflatten_4x4(fl.h[1:16]) == h0
    @test _RAC._unflatten_4x4(fl.h[17:32]) == h1
    @test all(_RAC._unflatten_4x4(fl.h[1:16]) .=== h0)
    # the block layout is the per-term row-major flatten, concatenated in term order
    @test fl.h[1:16] == _RAC._flatten_4x4(h0)
    @test fl.h[17:32] == _RAC._flatten_4x4(h1)
end
