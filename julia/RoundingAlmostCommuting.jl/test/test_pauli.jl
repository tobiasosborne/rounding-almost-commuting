# test_pauli.jl — the Pauli-decomposition cross-check suite (bead rac-8f7.5). Asserts
# the Julia bindings reproduce the rac_pauli.h cores: single-qubit Pauli-coefficient
# extraction c_a = (1/2) Tr[σ^a A] (fact:pauli-properties main.tex:1086-1092) and the
# 2x2 LOCAL Pauli decomposition A_s^(a) = (1/2) Tr_r[(I⊗σ^a) h] (algebra-fact-pauli-
# decomposition, eqn:A-S-Alpha main.tex:1457-1459) with its exact recompose inverse
# (eqn:local-pauli-decomposition main.tex:1440). Mirrors tests/test_pauli.c at the
# Julia ccall surface (round-trip, the 1/2 guard, the transpose-discriminating fixture,
# Hermiticity), with the additional discriminator the bead asks for: the extracted
# coefficients are checked against an INDEPENDENT Julia Kronecker/partial-trace
# reference on an asymmetric fixture (catches a transpose/factor-order bug).
#
# Cross-checks (Rule 5/7 — every assertion checks the paper's equality, an independent
# Julia oracle, or a named loud rejection; NO "runs without errors"):
#   P1  decompose -> recompose round-trips a random Hermitian (and general) 4x4 to
#       itself to ~1e-12 (a dropped 1/2 would make recompose return 2h); single-qubit
#       coeff -> expand round-trip too (rebuilt from the Paulis in Julia);
#   P2  THE 1/2 GUARD (FINDINGS §B1): coeff(σ^b, a) = δ_ab EXACTLY (= 1 on the
#       diagonal, NOT 2). coeff(Z,3)=1, coeff(I,0)=1, coeff(X,1)=1; 5I+3Z -> c_0=5,
#       c_3=3. Dropping the 1/2 reddens every diagonal value (would be 2, 10, 6);
#   P3  INDEPENDENT Tr_r REFERENCE on an ASYMMETRIC fixture (the bead's discriminator):
#       h = A0⊗I + A2⊗Y with A0=[[1,2],[3,4]] (s-index asymmetric), A2=[[0,1],[0,0]]
#       on the ANTISYMMETRIC Y (r-index sign-flips under transpose). The binding's
#       components match a from-scratch Julia (1/2)Tr_r[(I⊗σ^a)h] (kron + partial
#       trace) AND the exact hand values A^0=A0, A^2=A2, A^1=A^3=0. A transpose on
#       EITHER index, or a swapped factor order, breaks at least one entry;
#   P4  HERMITICITY (main.tex:1442): Hermitian h => every A_s^(a) Hermitian; a
#       non-Hermitian h (iX⊗I) gives a NON-Hermitian A^0 = iX (the iff is real);
#   P5  LOUD rejection: a wrong-size matrix / out-of-range Pauli index / wrong
#       component count throw ArgumentError (NOT a C SIGABRT or buffer overrun), and
#       the SAME verbs accept well-formed inputs (the guard is not vacuous).
#
# Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra, Random` from runtests.jl.
# Reaches the INTERNAL wrappers via the module-qualified name (not exported).

const _RACP = RoundingAlmostCommuting

# Deterministic Paulis (the σ^(a) basis, main.tex:1078-1081) and a fixed RNG.
const _P_I2 = ComplexF64[1 0; 0 1]
const _P_X  = ComplexF64[0 1; 1 0]
const _P_Y  = ComplexF64[0 -im; im 0]
const _P_Z  = ComplexF64[1 0; 0 -1]
const _P_SIGMA = (_P_I2, _P_X, _P_Y, _P_Z)        # σ^(0..3)
const _P_RNG   = MersenneTwister(0x1437)           # main.tex:1437, fixed seed

# A random general (non-Hermitian) 4x4 ComplexF64 — a generic two-qubit term.
_rand_mat4(rng) = complex.(randn(rng, 4, 4), randn(rng, 4, 4))

# A random 4x4 Hermitian: (M + M')/2 of a random M.
function _rand_herm4(rng)
    M = _rand_mat4(rng)
    return (M + M') / 2
end

# A random general 2x2 ComplexF64.
_rand_mat2(rng) = complex.(randn(rng, 2, 2), randn(rng, 2, 2))

# ----- INDEPENDENT references (built from Julia kron / partial trace, no ccall) -----

# Partial trace over the r-subsystem (the LOW / second tensor factor) of a 4x4 operator
# M in the |i_s i_r> basis (qubit s = HIGH bit): (Tr_r M)_{i_s j_s} = sum_k M_{(2 i_s+k),
# (2 j_s+k)}. Returns a 2x2 ComplexF64. This is a from-scratch oracle for eqn:A-S-Alpha,
# NOT a call into rac_pauli.h — its agreement with the binding pins the C index algebra.
function _ptrace_r(M::AbstractMatrix{<:Number})
    @assert size(M) == (4, 4)
    T = zeros(ComplexF64, 2, 2)
    for is in 0:1, js in 0:1, k in 0:1
        T[is+1, js+1] += M[2is + k + 1, 2js + k + 1]
    end
    return T
end

# Independent A_s^(a) = (1/2) Tr_r[(I_s ⊗ σ_r^(a)) h] via Julia kron + _ptrace_r
# (eqn:A-S-Alpha main.tex:1457, WITH the 1/2). The kron(I2, σ^a) places σ^a on the LOW
# factor (qubit r), matching the binding's |i_s i_r> layout. No ccall — the oracle.
function _ref_component(h::AbstractMatrix{<:Number}, a::Int)
    Isσ = kron(_P_I2, _P_SIGMA[a + 1])          # I_s ⊗ σ_r^(a), 4x4
    return 0.5 * _ptrace_r(Isσ * h)
end

# Independent c_a = (1/2) Tr[σ^(a) A] (fact:pauli-properties, WITH the 1/2). No ccall.
_ref_coeff(A::AbstractMatrix{<:Number}, a::Int) = 0.5 * tr(_P_SIGMA[a + 1] * A)

@testset "P1 decompose/recompose + coeff/expand round-trip to ~1e-12" begin
    worst = 0.0
    for t in 1:200
        h = iseven(t) ? _rand_herm4(_P_RNG) : _rand_mat4(_P_RNG)
        comps = _RACP._pauli_decompose(h)
        @test length(comps) == 4
        r = _RACP._pauli_recompose(comps)
        d = opnorm(r - h)
        worst = max(worst, d)
        # EXACT identity h = sum_a A_s^(a) ⊗ σ^a (main.tex:1440). A dropped 1/2 would
        # make r = 2h here (d ~ ‖h‖ = O(1), not ~1e-12).
        @test d ≤ 1e-12
    end
    @test worst < 1e-12

    # single-qubit coeff -> expand round-trip: A = sum_a coeff(A,a) σ^a, rebuilt in
    # Julia from the Pauli basis (the inverse of _pauli_coeff over a=0..3).
    for _ in 1:200
        A = _rand_mat2(_P_RNG)
        c = ComplexF64[_RACP._pauli_coeff(A, a) for a in 0:3]
        B = sum(c[a + 1] .* _P_SIGMA[a + 1] for a in 0:3)
        @test opnorm(B - A) ≤ 1e-12
    end
end

@testset "P2 the 1/2 guard: coeff(σ^b, a) = δ_ab EXACTLY (FINDINGS §B1)" begin
    # c_a(σ^b) = (1/2) Tr[σ^a σ^b] = δ_ab (NOT 2 δ_ab). Dropping the 1/2 gives 2 on the
    # diagonal -> these go RED.
    for b in 0:3, a in 0:3
        c = _RACP._pauli_coeff(_P_SIGMA[b + 1], a)
        want = (a == b) ? 1.0 : 0.0
        @test abs(c - want) ≤ 1e-14
    end
    # Spelled out: coeff(Z,3)=1 (Z = 1·Z, NOT 2), coeff(I,0)=1, coeff(X,1)=1.
    @test _RACP._pauli_coeff(_P_Z, 3) ≈ 1.0 atol=1e-14
    @test _RACP._pauli_coeff(_P_I2, 0) ≈ 1.0 atol=1e-14
    @test _RACP._pauli_coeff(_P_X, 1) ≈ 1.0 atol=1e-14
    # A = 5I + 3Z = diag(8,2): c_0 = 5, c_3 = 3 (the 1/2 makes these exact; without it
    # they would be 10 and 6).
    A = 5.0 .* _P_I2 .+ 3.0 .* _P_Z
    @test _RACP._pauli_coeff(A, 0) ≈ 5.0 atol=1e-14
    @test _RACP._pauli_coeff(A, 3) ≈ 3.0 atol=1e-14
    @test abs(_RACP._pauli_coeff(A, 1)) ≤ 1e-14
    @test abs(_RACP._pauli_coeff(A, 2)) ≤ 1e-14
end

@testset "P3 independent Tr_r reference on an ASYMMETRIC fixture (discriminator)" begin
    # h = A0 ⊗ I + A2 ⊗ Y (tests/test_pauli.c §4b). A0 s-index asymmetric (2 != 3); A2
    # rides on the ANTISYMMETRIC Y (its r-index k_r/l_r transpose flips sign). The EXACT
    # local Pauli decomposition (read off via Tr[σ^a σ^b] = 2 δ_ab) is A^0 = A0,
    # A^2 = A2, A^1 = A^3 = 0.
    A0 = ComplexF64[1 2; 3 4]
    A2 = ComplexF64[0 1; 0 0]
    h = kron(A0, _P_I2) + kron(A2, _P_Y)         # qubit s = HIGH factor (kron's left)
    comps = _RACP._pauli_decompose(h)

    # (a) vs the INDEPENDENT Julia (1/2)Tr_r[(I⊗σ^a)h] oracle (kron + partial trace).
    for a in 0:3
        @test opnorm(comps[a + 1] - _ref_component(h, a)) ≤ 1e-12
    end
    # (b) vs the EXACT hand values. A0, A2 are s-index ASYMMETRIC; A2 carries Y's
    # antisymmetry. An s-index transpose -> A0^T=[[1,3],[2,4]] != A0 (caught); a
    # k_r/l_r r-index transpose -> A^2 = [[0,-1],[0,0]] != A2 (caught). A swapped
    # factor order (s<->r) would put I,Y on the s-side and A0,A2 on the r-side ->
    # different components entirely (caught).
    @test opnorm(comps[1] - A0) ≤ 1e-12          # A^0 = [[1,2],[3,4]]
    @test opnorm(comps[2]) ≤ 1e-12               # A^1 = 0
    @test opnorm(comps[3] - A2) ≤ 1e-12          # A^2 = [[0,1],[0,0]]
    @test opnorm(comps[4]) ≤ 1e-12               # A^3 = 0
    # NON-VACUITY of the discriminator: the transposed fixture's components do NOT match
    # (a transpose bug would have to survive THIS). A0^T != A0 confirms the fixture is
    # genuinely asymmetric, so the A^0 assert above is a real constraint.
    @test opnorm(transpose(A0) - A0) > 0.5
    @test opnorm(_ref_component(h, 2) - transpose(A2)) > 0.5   # A2 != A2^T on Y

    # The independent reference also agrees with the binding on RANDOM h (general and
    # Hermitian) — the asymmetric fixture is the discriminator, this is the breadth.
    for t in 1:100
        hr = iseven(t) ? _rand_herm4(_P_RNG) : _rand_mat4(_P_RNG)
        cr = _RACP._pauli_decompose(hr)
        for a in 0:3
            @test opnorm(cr[a + 1] - _ref_component(hr, a)) ≤ 1e-12
        end
        # the single-qubit coeff matches its independent (1/2)Tr oracle too.
        Ar = _rand_mat2(_P_RNG)
        for a in 0:3
            @test _RACP._pauli_coeff(Ar, a) ≈ _ref_coeff(Ar, a) atol=1e-12
        end
    end
end

@testset "P4 Hermiticity of components (main.tex:1442)" begin
    # Hermitian h => every A_s^(a) Hermitian.
    for _ in 1:100
        h = _rand_herm4(_P_RNG)
        for A in _RACP._pauli_decompose(h)
            @test opnorm(A - A') ≤ 1e-12
        end
    end
    # The iff is real: a NON-Hermitian h gives a non-Hermitian component. h = iX ⊗ I is
    # non-Hermitian and decomposes to A^0 = iX (not Hermitian), A^1=A^2=A^3=0.
    iX = ComplexF64[0 im; im 0]
    h = kron(iX, _P_I2)
    comps = _RACP._pauli_decompose(h)
    @test opnorm(comps[1] - iX) ≤ 1e-12
    @test opnorm(comps[1] - comps[1]') > 0.5     # iX is NOT Hermitian (the iff bites)
    for a in 1:3
        @test opnorm(comps[a + 1]) ≤ 1e-12
    end
end

@testset "P5 LOUD rejection: bad size / index / count throw ArgumentError" begin
    bad3 = ComplexF64[1 0 0; 0 1 0; 0 0 1]       # 3x3, not 2x2 or 4x4
    # _pauli_coeff: wrong-size A and out-of-range index both throw (not a C SIGABRT).
    @test_throws ArgumentError _RACP._pauli_coeff(bad3, 0)
    @test_throws ArgumentError _RACP._pauli_coeff(_P_Z, 4)      # index 4 > 3
    @test_throws ArgumentError _RACP._pauli_coeff(_P_Z, -1)     # index -1 < 0
    # _pauli_decompose: a non-4x4 term throws (would otherwise overrun the C buffer).
    @test_throws ArgumentError _RACP._pauli_decompose(_P_Z)     # 2x2, not 4x4
    @test_throws ArgumentError _RACP._pauli_decompose(bad3)
    # _pauli_recompose: wrong component count and wrong component size throw.
    @test_throws ArgumentError _RACP._pauli_recompose([_P_I2, _P_X, _P_Y])  # 3, not 4
    @test_throws ArgumentError _RACP._pauli_recompose([_P_I2, _P_X, _P_Y, bad3])
    # the error NAMES the offending index (helps at the call site).
    err = try _RACP._pauli_coeff(_P_Z, 7); nothing catch e; e end
    @test err isa ArgumentError
    @test occursin("out of range", err.msg)
    # NON-VACUITY: the SAME verbs accept well-formed inputs (the guard is not on
    # everything — it fires on the precondition).
    @test _RACP._pauli_coeff(_P_Z, 3) isa ComplexF64
    @test _RACP._pauli_decompose(zeros(ComplexF64, 4, 4)) isa Vector
    @test _RACP._pauli_recompose([_P_I2, _P_X, _P_Y, _P_Z]) isa Matrix{ComplexF64}
end
