# test_types.jl — value-type suite (bead rac-8f7.1). The four immutable
# value-types mirroring the C structs (rac_round.h:95-117) + CertifiedBracket.
# Rule 5/7: every assertion checks a known value, a struct field round-trip, or a
# named error at the hypothesis boundary (main.tex:1605 ‖h_I‖≤1, h_I Hermitian,
# 0≤s<r<n). NO ccall — pure value-types. Assumes `using RoundingAlmostCommuting,
# Test, LinearAlgebra` from runtests.jl.

# Pauli/identity 2×2 blocks for building Hermitian 4×4 terms in the |i_s i_r> basis.
const σx = ComplexF64[0 1; 1 0]
const σz = ComplexF64[1 0; 0 -1]
const I2 = ComplexF64[1 0; 0 1]

# A 4×4 Hermitian unit-norm term: (1/2)(X ⊗ I) has ‖·‖ = 1/2 ≤ 1, Hermitian.
herm_term() = ComplexF64(0.5) .* kron(σx, I2)
# A 4×4 Hermitian term with ‖·‖ = 2 > 1 (kron(σz,σz) is a reflection, ‖·‖=1; ×2).
overnorm_term() = ComplexF64(2.0) .* kron(σz, σz)

@testset "RacTerm: construction + accessors (rac_term_t, rac_round.h:95-98)" begin
    h = herm_term()
    t = RacTerm(0, 1, h; n=2)
    # accessors return the C-struct fields {s, r, h}
    @test support(t) == (0, 1)
    @test t.s == 0
    @test t.r == 1
    @test matrix(t) == h
    @test size(matrix(t)) == (4, 4)
    @test opnorm(matrix(t)) ≈ 0.5     # known value: ‖(1/2) X⊗I‖ = 1/2
    # 1-local term still stored 4×4 (def:k-LH, |I|≤2): (1/2) Z⊗I acts as I on r.
    t1 = RacTerm(0, 2, ComplexF64(0.5) .* kron(σz, I2); n=3)
    @test size(matrix(t1)) == (4, 4)
end

@testset "RacTerm: rejects non-Hermitian h with a NAMED error (main.tex:1605)" begin
    nonherm = ComplexF64[0 1 0 0; 0 0 0 0; 0 0 0 0; 0 0 0 0]   # h ≠ h'
    err = try RacTerm(0, 1, nonherm); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("not Hermitian", err.msg)
    @test occursin("‖h − h'‖", err.msg)
    # mutation guard: confirm a Hermitised copy of the SAME support is accepted,
    # so the rejection is the Hermiticity check, not the support.
    @test RacTerm(0, 1, (nonherm + nonherm') / 2) isa RacTerm
end

@testset "RacTerm: rejects ‖h‖ > 1 with a NAMED error (‖h_I‖≤1, main.tex:1605)" begin
    big = overnorm_term()
    @test opnorm(big) ≈ 2.0           # confirm the fixture actually has ‖h‖ = 2 > 1
    err = try RacTerm(0, 1, big); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("‖h‖", err.msg)
    @test occursin("≤ 1", err.msg) || occursin("unit norm", err.msg)
    # non-vacuity: the SAME matrix scaled to unit norm IS accepted (the assertion
    # fires on the norm, not on shape/Hermiticity — big is already Hermitian).
    @test RacTerm(0, 1, big ./ 2) isa RacTerm     # (1/2)·2·Z⊗Z = Z⊗Z, ‖·‖ = 1
end

@testset "RacTerm: rejects s ≥ r with a NAMED error (0≤s<r<n, rac_round.h:96)" begin
    h = herm_term()
    err = try RacTerm(2, 1, h); nothing catch e; e end       # s > r
    @test err isa ArgumentError
    @test occursin("s < r", err.msg)
    err_eq = try RacTerm(1, 1, h); nothing catch e; e end     # s == r
    @test err_eq isa ArgumentError
    @test occursin("s < r", err_eq.msg)
    err_neg = try RacTerm(-1, 1, h); nothing catch e; e end   # s < 0
    @test err_neg isa ArgumentError
    @test occursin("≥ 0", err_neg.msg)
    # r ≥ n rejected when n is supplied
    err_n = try RacTerm(0, 3, h; n=2); nothing catch e; e end
    @test err_n isa ArgumentError
    @test occursin("r < n", err_n.msg)
    # wrong shape → DimensionMismatch (not 4×4)
    @test_throws DimensionMismatch RacTerm(0, 1, ComplexF64[1 0; 0 1])
end

@testset "RacHamiltonian: construction + accessors (rac_hamiltonian_t, h:100-106)" begin
    t01 = RacTerm(0, 1, herm_term(); n=3)
    t12 = RacTerm(1, 2, ComplexF64(0.5) .* kron(σz, σx); n=3)
    H = RacHamiltonian(3, [t01, t12])
    @test nqubits(H) == 3
    @test nterms(H) == 2              # m derived from length(terms)
    @test H.m == 2
    @test length(terms(H)) == 2
    @test terms(H)[1] === t01
    # n ≥ 1 enforced
    @test_throws ArgumentError RacHamiltonian(0, RacTerm[])
    # term with r ≥ n rejected
    @test_throws ArgumentError RacHamiltonian(2, [RacTerm(0, 2, herm_term())])
    # duplicate unordered pair rejected with a named error
    dup = try RacHamiltonian(2, [RacTerm(0, 1, herm_term()), RacTerm(0, 1, herm_term())])
              nothing catch e; e end
    @test dup isa ArgumentError
    @test occursin("duplicate", dup.msg)
end

@testset "RacRounded: construction + accessors (rac_rounded_t, h:108-117)" begin
    t01 = RacTerm(0, 1, herm_term(); n=2)
    Hhat = RacHamiltonian(2, [t01])
    bnd = 216 * (1e-3)^(1 / 6)        # 216 eps^{1/6} at eps = 1e-3 ≈ 68.5
    R = RacRounded(Hhat, [0.02], bnd, 0.02, 3.0e-12)
    # accessors return the C-struct fields
    @test rounded(R) === Hhat
    @test term_errors(R) == [0.02]
    @test bound(R) ≈ bnd
    @test max_term_error(R) ≈ 0.02
    @test max_pair_commutator(R) ≈ 3.0e-12
    @test R.bound ≈ bnd
    # validation: term_err length must equal m
    @test_throws DimensionMismatch RacRounded(Hhat, [0.02, 0.03], bnd, 0.03, 0.0)
    # validation: max_term_err must equal max(term_err)
    @test_throws ArgumentError RacRounded(Hhat, [0.02], bnd, 0.99, 0.0)
    # validation: max_term_err ≤ bound (eq:overall-rounding-term-error, m.tex:1619)
    over = try RacRounded(Hhat, [bnd + 1.0], bnd, bnd + 1.0, 0.0); nothing catch e; e end
    @test over isa ArgumentError
    @test occursin("> bound", over.msg) || occursin("216 eps", over.msg)
end

@testset "CertifiedBracket: in / width / midpoint / value + validating ctor" begin
    # the arb-path certified error ball, e.g. ‖ĥ_I − h_I‖ ∈ [0.0190, 0.0210]
    b = CertifiedBracket(0.019, 0.021; label="‖ĥ_I − h_I‖")
    @test 0.02 in b
    @test !(0.5 in b)
    @test minimum(b) == 0.019
    @test maximum(b) == 0.021
    @test width(b) ≈ 0.002
    @test midpoint(b) ≈ 0.02
    @test value(b) === nothing
    bv = CertifiedBracket(0.019, 0.021; value=0.02, label="x")
    @test value(bv) == 0.02
    # validating ctor throws: lo > hi
    @test_throws ArgumentError CertifiedBracket(0.5, 0.1)
    # validating ctor throws: value outside [lo-1e-9, hi+1e-9]
    @test_throws ArgumentError CertifiedBracket(0.019, 0.021; value=0.9)
    # mixed-type promotion: CertifiedBracket(0, 1.0) works
    @test CertifiedBracket(0, 1.0) isa CertifiedBracket{Float64}
end
