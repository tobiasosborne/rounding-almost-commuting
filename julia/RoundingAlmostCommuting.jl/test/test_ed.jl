# test_ed.jl — cross-check suite for the UNCAPPED exact-diagonalization baseline
# (ed.jl, bead rac-gf8.3). ed.jl tensor-lifts a RacHamiltonian (the 2-local input of
# thm:transforming-hamiltonian, main.tex:1601) to the full 2^n dense Hermitian and
# reads lambda_min / spectrum / Z / free energy by LinearAlgebra — UNCAPPED, bypassing
# the n<=4 cap of the C application cores (rac_aclh.h:101, RAC_ACLH_MAX_QUBITS=4).
#
# Every assertion checks ed.jl against an INDEPENDENT baseline (CLAUDE.md Rule 5/6 —
# never the same code path):
#   * the dense lift vs the C `rac_aclh_assemble_full_d` (_aclh_assemble_full) where the
#     n<=4 cap permits — the C ABI layout is the ground truth, ed.jl must reproduce it
#     bit-for-bit, then extends uncapped;
#   * the HEADLINE bead acceptance: lambda_min(TFIM, n in {8,10,12}) / s / n matches the
#     finite-N free-fermion solver tfim_gs_energy_finite (freefermion.jl, a DIFFERENT,
#     Jordan-Wigner code path) to < 1e-8 (we get ~1e-15);
#   * partition function: log_partition_function vs a hand-rolled log-sum-exp over the
#     spectrum, and free_energy_density -> ground_energy/(s n) as beta -> infinity;
#   * the ROUNDED (exactly commuting) TFIM is classical: its dense H is diagonal in the
#     computational basis (off-diagonal norm 0), max_pair_commutator 0, and its
#     classical-diagonal Z equals the dense Z to < 1e-12 (Z_round transfer-matrix-exact);
#   * the energy error |e_round - e_exact| ~ g^2/4 (slope 2, the c_1=0 / double-touch
#     fact), while the per-term rounding error is ~h (slope 1) — the headline
#     quantitative gap of the study.
#
# GROUND TRUTH (.cmx_scope.json OBJECTIVE 1; Pfeuty 1970, Ann. Phys. 57, 79; Sachdev
# "Quantum Phase Transitions" Ch. 4; Bravyi-Vyalyi 2003 for 2-local CLH-in-NP). Assumes
# `using RoundingAlmostCommuting, Test, LinearAlgebra` from runtests.jl.

const _RACED = RoundingAlmostCommuting

# Independent finite-N free-fermion ground energy per site, antiperiodic (Neveu-Schwarz)
# sector momenta k=(2m+1)pi/n: e_n(g) = -(1/(2n)) sum_k 2 sqrt(1+g^2-2g cos k). For the
# PERIODIC TFIM ground state this NS sector IS the global ground energy (the even-parity
# sector contains the ground state for g<1; verified to 1e-15 below). Structurally a
# closed-form sum, independent of the dense matrix eigensolver in ed.jl.
function _ed_ff_finite(n, g; J=1.0)
    s = 0.0
    for m in 0:n-1
        k = (2 * m + 1) * π / n
        s += 2 * sqrt(1 + g^2 - 2 * g * cos(k))
    end
    return -0.5 * J * s / n
end

# Independent log-sum-exp logZ from a precomputed spectrum (the lambda_min-shifted
# stable form), built HERE so it does not reuse ed.jl's own log_partition_function.
function _ed_logZ_from_spectrum(ev, β)
    e0 = minimum(ev)
    return -β * e0 + log(sum(exp(-β * (e - e0)) for e in ev))
end

# Least-squares log-log slope (residual-scaling estimator), independent of the solver.
function _ed_loglog_slope(x, y)
    lx = log.(x); ly = log.(y); k = length(lx)
    return (k * sum(lx .* ly) - sum(lx) * sum(ly)) / (k * sum(lx .^ 2) - sum(lx)^2)
end

@testset "hamiltonian_matrix: == C assemble_full (n<=4), Hermitian, uncapped" begin
    # The pure-Julia uncapped lift must reproduce the C ABI layout EXACTLY where the
    # n<=4 cap of rac_aclh_assemble_full_d permits (the C lift is the layout ground
    # truth). Then ed.jl extends uncapped (n > 4), which the C cores cannot.
    for n in (2, 3, 4)
        H, _ = tfim_chain(n, 1.0, 0.3; periodic=true)
        cfull = _RACED._aclh_assemble_full(H)            # C ground truth (capped n<=4)
        jfull = Matrix(hamiltonian_matrix(H))            # pure-Julia uncapped lift
        @test opnorm(cfull - jfull) < 1e-13
    end
    # also on a 2D grid (entangling supports cross rows) and the near-commuting chain.
    Hg, _ = ising_grid_2d(2, 1.0, 0.4)
    @test opnorm(_RACED._aclh_assemble_full(Hg) - Matrix(hamiltonian_matrix(Hg))) < 1e-13
    Hn, _ = near_commuting_chain(4, 0.1)
    @test opnorm(_RACED._aclh_assemble_full(Hn) - Matrix(hamiltonian_matrix(Hn))) < 1e-13
    # ASYMMETRIC terms (X on the HIGH qubit s, Z on the LOW qubit r — NOT swap-symmetric)
    # discriminate the 4×4 pair-index map (2 i_s + i_r, s HIGH). The TFIM/Ising terms
    # above are swap-symmetric so they could NOT catch a transposed pair index; this one
    # does (it is the mutation oracle for the HIGH/LOW pair ordering).
    Xp = ComplexF64[0 1; 1 0]; Zp = ComplexF64[1 0; 0 -1]
    Ha = RacHamiltonian(3, [RacTerm(0, 1, 0.5 .* kron(Xp, Zp); n=3),
                            RacTerm(1, 2, 0.5 .* kron(Zp, Xp); n=3)])
    @test opnorm(_RACED._aclh_assemble_full(Ha) - Matrix(hamiltonian_matrix(Ha))) < 1e-13
    # the lift is Hermitian (each h_I is) and 2^n x 2^n; UNCAPPED at n=10 (C aborts here).
    H10, _ = tfim_chain(10, 1.0, 0.3; periodic=true)
    M10 = hamiltonian_matrix(H10)
    @test size(M10) == (1024, 1024)
    @test opnorm(Matrix(M10) - Matrix(M10)') < 1e-12
end

@testset "ground_energy: lambda_min(TFIM,n∈{8,10,12}) == free-fermion to 1e-8 (HEADLINE)" begin
    # The bead acceptance test. eigmin of the lifted (rescaled-by-s) TFIM, divided by s
    # and by n, is the physical ground energy per site; it must match the INDEPENDENT
    # finite-N free-fermion sum to < 1e-8 (we get machine precision). g<1 ordered phase
    # included (the periodic-chain ground state lives in the NS sector — verified here).
    for g in (0.1, 0.3, 0.5), n in (8, 10, 12)
        J = 1.0; h = g * J
        H, s = tfim_chain(n, J, h; periodic=true)
        e_per_site = ground_energy(H) / s / n
        @test abs(e_per_site - _ed_ff_finite(n, g)) < 1e-8
    end
    # eigmin agrees with the smallest of the full spectrum (two LinearAlgebra paths).
    H, _ = tfim_chain(8, 1.0, 0.3; periodic=true)
    @test ground_energy(H) ≈ minimum(spectrum(H)) atol = 1e-12
    # spectrum length is 2^n and real (Hermitian).
    @test length(spectrum(H)) == 256
end

@testset "partition_function / free_energy: logZ stable, f -> e0 as β → ∞" begin
    H, s = tfim_chain(6, 1.0, 0.3; periodic=true)
    ev = spectrum(H)
    # log_partition_function == an independent log-sum-exp over the spectrum.
    for β in (0.5, 1.0, 4.0, 20.0)
        @test log_partition_function(H, β) ≈ _ed_logZ_from_spectrum(ev, β) atol = 1e-10
        # Z = exp(logZ); both finite and positive.
        @test partition_function(H, β) ≈ exp(log_partition_function(H, β)) rtol = 1e-10
    end
    # free_energy_density = -(1/(β n)) logZ -> ground_energy/n as β -> ∞ (ground state
    # dominates). CONVERGENCE NEEDS β·gap ≫ 1: the periodic ferromagnetic TFIM ground
    # state is a near-degenerate Z2-doublet, here split by only gap ≈ 3.3e-4 (n=6,
    # g=0.3), so for β ≲ 1/gap BOTH doublet levels contribute and f → e0/n − (log2)/(βn),
    # NOT e0/n. The residual is monotone-decreasing in β and reaches e0/n only once
    # β·gap ≫ 1 (β=1e5 → β·gap≈33 → residual ~1e-16). (.cmx_scope.json OBJECTIVE 1: the
    # exponentially-small doublet splitting ~(h/J)^n.)
    e0_per_site = ground_energy(H) / nqubits(H)
    res = [abs(free_energy_density(H, β) - e0_per_site) for β in (10.0, 1e3, 1e4, 1e5)]
    @test all(diff(res) .< 0)                                   # monotone toward e0/n
    @test free_energy_density(H, 1e5) ≈ e0_per_site atol = 1e-8 # β·gap≈33: converged
    @test free_energy_density(H, 1.0) ≤ e0_per_site + 1e-12     # variational f ≤ e0/n
    @test free_energy(H, 2.0) ≈ nqubits(H) * free_energy_density(H, 2.0) atol = 1e-12
    @test_throws ArgumentError partition_function(H, -1.0)
end

@testset "rounded TFIM is classical: diagonal, max_pair_comm 0, Z_round dense == diag" begin
    # The rounding output Hhat = -sJ ZZ is exactly commuting AND diagonal in the
    # computational basis (the field is discarded by the global Z-basis pinch,
    # lemma:double-extra-cheese, main.tex:1803). Cross-checks: off-diagonal norm 0,
    # max_pair_commutator 0, and the CLASSICAL-diagonal partition function (a different
    # code path: sum over the diagonal, no eigendecomposition) equals the dense logZ to
    # < 1e-12 (the Z_round transfer-matrix-exactness, .cmx_scope.json OBJECTIVE 3).
    n = 6; g = 0.3
    H, s = tfim_chain(n, 1.0, g; periodic=true)
    eps = tfim_chain_epsilon(n, 1.0, g; periodic=true)
    R = round_hamiltonian(H, eps)
    @test max_pair_commutator(R) == 0.0
    Mhat = Matrix(hamiltonian_matrix(rounded(R)))
    @test opnorm(Mhat - Diagonal(Mhat)) < 1e-12          # exactly classical (ZZ only)
    for β in (0.5, 2.0, 5.0)
        @test classical_log_partition_function(rounded(R), β) ≈
              log_partition_function(rounded(R), β) atol = 1e-12
    end
    # classical_log_partition_function REFUSES a non-diagonal (non-classical) H loud.
    @test_throws ArgumentError classical_log_partition_function(H, 1.0)
end

@testset "energy error ~ g²/4 (slope 2) while per-term error ~ h (slope 1)" begin
    # The headline quantitative point (.cmx_scope.json OBJECTIVE 1): rounding discards
    # the field, so the rounded ground energy per site is exactly -J = e(0); the ENERGY
    # error |e_round - e_exact| = g²/4 + O(g⁴) is QUADRATIC (the c_1=0 double-touch
    # fact), whereas the PER-TERM rounding error ‖ĥ-h‖ ~ s·h is LINEAR in h.
    n = 10
    gs = [0.02, 0.05, 0.1, 0.2]
    e_errs = Float64[]
    pt_errs = Float64[]
    for g in gs
        H, s = tfim_chain(n, 1.0, g; periodic=true)
        e_exact = ground_energy(H) / s / n
        push!(e_errs, abs(e_exact - (-1.0)))             # rounded classical -J per site
        eps = tfim_chain_epsilon(n, 1.0, g; periodic=true)
        R = round_hamiltonian(H, eps)
        push!(pt_errs, max_term_error(R))                # ‖ĥ_I - h_I‖ (scaled, ~ s h)
    end
    @test isapprox(_ed_loglog_slope(gs, e_errs), 2.0; atol = 0.05)     # ENERGY: quadratic
    @test isapprox(_ed_loglog_slope(gs, pt_errs), 1.0; atol = 0.05)    # PER-TERM: linear
    # explicit value: at g=0.1 the energy error ≈ g²/4 = 2.5e-3 (cmx number 2.50e-3).
    H, s = tfim_chain(n, 1.0, 0.1; periodic=true)
    @test abs(ground_energy(H) / s / n - (-1.0)) ≈ 0.0025 atol = 5e-5
end
