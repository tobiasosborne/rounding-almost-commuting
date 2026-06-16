# test_models.jl — cross-check suite for the condensed-matter MODEL BUILDERS
# (models.jl, bead rac-gf8.1). The builders emit a RacHamiltonian for the rounding
# vs PT vs exact study (epic rac-gf8). Every assertion checks the builder against an
# INDEPENDENT closed-form baseline (Rule 5/6 — never the same code path):
#   * the TFIM bond norm vs the closed form sqrt(J^2 + h^2);
#   * the realized eps (measured by the librac max_pair_commutator verb) vs the
#     hand-derived closed form 2Jh/(J^2+h^2), and its eps-vs-h LOG-LOG SLOPE = 1.0
#     +/- 0.02 (the headline regression of the bead — eps ~ 2h/J, LINEAR);
#   * the raw (un-rescaled) adjacent-bond commutator vs the by-hand 8x8 lift, = 2Jh;
#   * the rounding output vs the classical Ising target -sJ ZZ (field discarded), and
#     exact post-rounding commutation (max pair commutator 0);
#   * the eps=0 oracle: near_commuting_chain at delta=0 is EXACTLY commuting.
#
# GROUND TRUTH (.cmx_scope.json OBJECTIVE 1; Pfeuty 1970; Sachdev "Quantum Phase
# Transitions"; main.tex:993 operator-norm eps-almost-commuting, main.tex:1601
# thm:transforming-hamiltonian). Assumes `using RoundingAlmostCommuting, Test,
# LinearAlgebra` from runtests.jl.

const _RACM = RoundingAlmostCommuting

# Independent 2x2 Paulis (built here, NOT imported from models.jl — the baseline must
# be an independent code path).
const _BX  = ComplexF64[0 1; 1 0]
const _BY  = ComplexF64[0 -im; im 0]
const _BZ  = ComplexF64[1 0; 0 -1]
const _BI2 = ComplexF64[1 0; 0 1]

# Least-squares slope of log(y) vs log(x) (the scaling-exponent estimator). Used to
# assert eps ~ h^1 (slope 1.0). Independent of the builder.
function _loglog_slope(x::AbstractVector, y::AbstractVector)
    lx = log.(x); ly = log.(y); k = length(lx)
    return (k * sum(lx .* ly) - sum(lx) * sum(ly)) / (k * sum(lx .^ 2) - sum(lx)^2)
end

@testset "tfim_chain: bond norm = sqrt(J^2+h^2) (closed form)" begin
    # The TFIM bond b = -J ZZ - (h/2)(XI + IX); its operator norm is sqrt(J^2+h^2)
    # EXACTLY (.cmx_scope.json). The closed form is checked on a RAW 4x4 bond built
    # INDEPENDENTLY here (it has norm > 1 for J=1, h>0, so it cannot go through the
    # RacTerm constructor, which legitimately enforces ||h_I|| <= 1, main.tex:1605 —
    # that is exactly why the builder RESCALES the whole H). Then we check the SCALED
    # builder makes every ||b|| = 1 with s = 1/sqrt(J^2+h^2).
    J = 1.0
    for h in (1e-3, 0.1, 0.5, 1.0)
        braw = -J .* kron(_BZ, _BZ) .- (h/2) .* (kron(_BX, _BI2) .+ kron(_BI2, _BX))
        @test opnorm(braw) ≈ sqrt(J^2 + h^2) atol=1e-12      # the closed form
        Hsc, s = tfim_chain(4, J, h; periodic=true, rescale=true)
        @test s ≈ 1 / sqrt(J^2 + h^2) atol=1e-12
        for t in terms(Hsc)
            @test opnorm(matrix(t)) ≈ 1.0 atol=1e-12          # ||h_I|| = 1 after rescale
        end
    end
    # rescale=false IS valid when sqrt(J^2+h^2) <= 1 (small J): then s = 1 and the
    # builder returns the physical bonds directly.
    Hraw, sraw = tfim_chain(4, 0.6, 0.3; periodic=true, rescale=false)
    @test sraw == 1.0
    for t in terms(Hraw)
        @test opnorm(matrix(t)) ≈ sqrt(0.6^2 + 0.3^2) atol=1e-12
    end
end

@testset "tfim_chain: raw adjacent-bond commutator = 2Jh (by-hand 8x8 lift)" begin
    # INDEPENDENT baseline: lift the two adjacent UNSCALED bonds to 3 qubits by hand
    # (kron with I on the non-shared qubit) and compute ||[b01, b12]|| directly. The
    # closed form is 2Jh EXACTLY (.cmx_scope.json: [b12,b23] = iJh(Z1 Y2 - Y2 Z3),
    # norm 2Jh). This is a different code path from max_pair_commutator.
    J = 1.0
    for h in (1e-3, 0.05, 0.2, 0.5)
        b = -J .* kron(_BZ, _BZ) .- (h/2) .* (kron(_BX, _BI2) .+ kron(_BI2, _BX))
        L01 = kron(b, _BI2)        # bond on qubits (0,1), I on qubit 2
        L12 = kron(_BI2, b)        # bond on qubits (1,2), I on qubit 0
        comm = opnorm(L01 * L12 - L12 * L01)
        @test comm ≈ 2 * J * h atol=1e-12
    end
end

@testset "tfim_chain: MEASURED eps = 2Jh/(J^2+h^2), slope 1.0 (HEADLINE regression)" begin
    # The realized eps is MEASURED by the librac oracle (Rule 4), asserted against the
    # hand-derived closed form 2Jh/(J^2+h^2) [= s^2 * 2Jh, the rescaled raw commutator].
    # The eps-vs-h LOG-LOG SLOPE over g in {1e-3 .. 0.1} must be 1.0 +/- 0.02 (eps ~ 2h/J,
    # LINEAR; Pfeuty 1970). This is the bead rac-gf8.1 acceptance test.
    J = 1.0
    gs = [1e-3, 3e-3, 1e-2, 3e-2, 0.1]
    epss = Float64[]
    for g in gs
        eps = tfim_chain_epsilon(4, J, g * J; periodic=true)
        push!(epss, eps)
        @test eps ≈ 2 * J * (g * J) / (J^2 + (g * J)^2) atol=1e-10   # closed form
    end
    slope = _loglog_slope(gs, epss)
    @test isapprox(slope, 1.0; atol=0.02)                           # eps ~ h^1
    # The eps/h ratio -> 2/J as h -> 0 (the small-h constant is 2, not 1, not h^2).
    @test isapprox(epss[1] / gs[1], 2.0 / J; atol=1e-2)
end

@testset "tfim_chain: rounding -> classical Ising -sJ ZZ, exact commutation" begin
    # The rounding discards the transverse field: bhat = -sJ ZZ on every bond, and the
    # rounded model commutes EXACTLY (eq:exact-commutation, main.tex:1615). Targets are
    # built independently from _BZ.
    J = 1.0; h = 0.1
    H, s = tfim_chain(4, J, h; periodic=true)
    eps = tfim_chain_epsilon(4, J, h; periodic=true)
    R = round_hamiltonian(H, min(eps, 1.0))
    Hhat = rounded(R)
    target = -s * J .* kron(_BZ, _BZ)
    for t in terms(Hhat)
        @test opnorm(matrix(t) - target) ≤ 1e-13                   # bhat = -sJ ZZ
    end
    @test max_pair_commutator(Hhat) ≤ 1e-12                        # exact commutation
    # per-term rounding error ~ s*h (LINEAR in h), and FAR below the (vacuous) bound
    # 216 eps^{1/6} which exceeds 1 for all physical h.
    @test max_term_error(R) ≤ s * h + 1e-9
    @test bound(R) > 1.0                                            # 216 eps^{1/6} vacuous
end

@testset "tfim_chain: open vs periodic edge/term counts" begin
    # Open chain: m = n-1 bonds; end sites carry the full field on their one bond
    # (deg=1 -> h/1). Periodic: m = n bonds, every site interior (deg=2 -> h/2).
    Hp, _ = tfim_chain(5, 1.0, 0.1; periodic=true)
    Ho, _ = tfim_chain(5, 1.0, 0.1; periodic=false)
    @test nterms(Hp) == 5
    @test nterms(Ho) == 4
    @test nqubits(Hp) == 5 && nqubits(Ho) == 5
    # the periodic wrap bond (0, n-1) is present iff periodic.
    @test (0, 4) in support.(terms(Hp))
    @test !((0, 4) in support.(terms(Ho)))
end

@testset "ising_grid_2d: grid edges, eps linear in h, exact rounding" begin
    # grid_edges(w): n = w^2 qubits, m = 2 w (w-1) bonds (the open-grid graph).
    for w in (2, 3, 4)
        H, s = ising_grid_2d(w, 1.0, 0.05)
        @test nqubits(H) == w * w
        @test nterms(H) == 2 * w * (w - 1)
        @test length(grid_edges(w)) == 2 * w * (w - 1)
        for t in terms(H)
            @test opnorm(matrix(t)) ≤ 1 + 1e-9                     # unit-norm hypothesis
        end
        # rounding -> exactly commuting (the 2-local CLH-in-NP regime, Bravyi-Vyalyi,
        # main.tex:1186; NOT Schuch's 4-local plaquette).
        eps = ising_grid_2d_epsilon(w, 1.0, 0.05)
        R = round_hamiltonian(H, min(eps, 1.0))
        @test max_pair_commutator(rounded(R)) ≤ 1e-12
    end
    # eps is LINEAR in h (small h): slope ~ 1.0 over a w=3 grid.
    hs = [1e-3, 3e-3, 1e-2, 3e-2, 0.1]
    es = [ising_grid_2d_epsilon(3, 1.0, h) for h in hs]
    @test isapprox(_loglog_slope(hs, es), 1.0; atol=0.05)
end

@testset "near_commuting_chain: eps=0 at delta=0 (oracle), O(delta) for small delta" begin
    # delta = 0: every bond -J ZZ is diagonal in the computational basis -> ALL pairwise
    # commutators EXACTLY 0 (the eps=0 oracle; thm:transforming-hamiltonian eps=0
    # reduction). Build the base independently to confirm it is diagonal.
    H0, s0 = near_commuting_chain(5, 0.0)
    for t in terms(H0)
        M = matrix(t)
        @test opnorm(M - Diagonal(diag(M))) ≤ 1e-14                # diagonal => commuting base
    end
    @test near_commuting_chain_epsilon(5, 0.0) ≤ 1e-13            # eps = 0 EXACTLY
    R0 = round_hamiltonian(H0, 1e-12)                              # already commuting
    @test max_pair_commutator(rounded(R0)) ≤ 1e-12

    # small delta: eps = O(delta), LINEAR (slope ~ 1).
    ds = [1e-3, 3e-3, 1e-2, 3e-2, 0.1]
    es = [near_commuting_chain_epsilon(5, d) for d in ds]
    @test all(es .> 0)
    @test isapprox(_loglog_slope(ds, es), 1.0; atol=0.05)
end

@testset "model builders: hypothesis-violation fail-loud (Rule 4)" begin
    @test_throws ArgumentError tfim_chain(1, 1.0, 0.1)            # n >= 2
    @test_throws ArgumentError ising_grid_2d(1, 1.0, 0.1)        # w >= 2
    @test_throws ArgumentError near_commuting_chain(1, 0.1)      # n >= 2
    @test_throws ArgumentError grid_edges(0)                     # w >= 1
end
