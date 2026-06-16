# test_freefermion.jl — cross-check suite for the EXACT free-fermion TFIM solver
# (freefermion.jl, bead rac-gf8.2). The solver is the independent analytic ground
# truth for the rounding-vs-PT-vs-exact study (epic rac-gf8). Every assertion checks
# a routine against an INDEPENDENT baseline / closed form (CLAUDE.md Rule 5/6 — never
# the same code path):
#   * the elliptic-E ground energy (AGM engine) vs the DIRECT momentum integral
#     (Gauss-Legendre engine) to < 1e-12 — two different numerical methods;
#   * ellipE itself vs the textbook special values E(0)=π/2, E(1)=1, and vs a
#     coarse hand-rolled midpoint quadrature built HERE (independent of both engines);
#   * e(0) = -J EXACTLY (the classical ferromagnet);
#   * the finite-n free-fermion energy vs an INDEPENDENT per-mode BdG-eigenvalue
#     computation built here, and vs the cmx-verified number (n=18, g=0.3) and the
#     thermodynamic-limit convergence;
#   * the PT series vs the exact e(g): residual is O(g⁸) (only even powers);
#   * the gap closed form Δ = 2J(1-g);
#   * the free-energy density f(β,g) → e(g) as β → ∞.
#
# GROUND TRUTH (.cmx_scope.json OBJECTIVE 1; Pfeuty 1970, Ann. Phys. 57, 79;
# Sachdev "Quantum Phase Transitions" Ch. 4). Assumes `using RoundingAlmostCommuting,
# Test, LinearAlgebra` from runtests.jl.

const _RACFF = RoundingAlmostCommuting

# Independent coarse midpoint quadrature of E(m) = ∫₀^{π/2} sqrt(1 - m sin²θ) dθ.
# A THIRD engine (neither AGM nor Gauss-Legendre), to confirm ellipE on its own.
function _ellipE_midpoint(m; N=20_000)
    s = 0.0
    dθ = (π / 2) / N
    for j in 0:N-1
        θ = (j + 0.5) * dθ
        s += sqrt(1 - m * sin(θ)^2)
    end
    return s * dθ
end

# Independent finite-n free-fermion ground energy via per-momentum BdG 2×2
# diagonalization. For each antiperiodic k the BdG Hamiltonian (Nambu form) is
#   H_k = (J cos k - h) τ_z + (J sin k) τ_y      [τ the Pauli matrices on (c_k, c_{-k}†)]
# with single-particle energies ±ε_k/2, ε_k = 2 sqrt((J cos k - h)² + (J sin k)²)
#       = 2J sqrt(1 + g² - 2 g cos k). The ground energy is the sum of the NEGATIVE
# eigenvalues (filled Dirac sea). This is a matrix-eigvals path, structurally
# independent of the analytic Σ sqrt in tfim_gs_energy_finite.
function _e_finite_bdg(n, g; J=1.0)
    h = g * J
    τy = ComplexF64[0 -im; im 0]
    τz = ComplexF64[1 0; 0 -1]
    Etot = 0.0
    for m in 0:n-1
        k = (2 * m + 1) * π / n
        Hk = (J * cos(k) - h) .* τz .+ (J * sin(k)) .* τy
        ev = eigvals(Hermitian(Hk))           # ±ε_k/2
        Etot += sum(filter(<(0), ev))         # fill the negative branch
    end
    return Etot / n
end

# Least-squares log-log slope (residual-scaling estimator). Independent of the solver.
function _ff_loglog_slope(x, y)
    lx = log.(x); ly = log.(y); k = length(lx)
    return (k * sum(lx .* ly) - sum(lx) * sum(ly)) / (k * sum(lx .^ 2) - sum(lx)^2)
end

@testset "ellipE: special values + independent midpoint quadrature" begin
    # Textbook special values (parameter convention): E(0) = π/2, E(1) = 1.
    @test ellipE(0.0) ≈ π / 2 atol = 1e-15
    @test ellipE(1.0) ≈ 1.0 atol = 1e-12
    # AGM ellipE vs a THIRD engine (coarse midpoint quadrature built here).
    for m in (0.1, 0.4, 0.75, 0.96)
        @test ellipE(m) ≈ _ellipE_midpoint(m) atol = 1e-9
    end
    # parameter (not modulus) convention is mandatory: E(m) ≠ E(m²) for m∉{0,1}.
    @test !isapprox(ellipE(0.5), ellipE(0.25); atol = 1e-3)
    @test_throws ArgumentError ellipE(-0.1)
    @test_throws ArgumentError ellipE(1.5)
end

@testset "tfim_gs_energy_density: elliptic-E == direct integral to 1e-12 (HEADLINE)" begin
    # The bead acceptance test: the AGM elliptic-E form and the Gauss-Legendre direct
    # momentum integral are DIFFERENT code paths; they must agree to < 1e-12 across
    # the ordered phase up to the QCP g = 1.
    for g in (0.0, 0.05, 0.1, 0.3, 0.5, 0.7, 0.9, 0.99, 1.0)
        e_ell = tfim_gs_energy_density(g)
        e_int = tfim_gs_energy_density_integral(g)
        @test abs(e_ell - e_int) < 1e-12
    end
    # e(0) = -J EXACTLY (classical ferromagnet), for any J.
    @test tfim_gs_energy_density(0.0) ≈ -1.0 atol = 1e-14
    @test tfim_gs_energy_density(0.0; J = 2.5) ≈ -2.5 atol = 1e-14
    # cmx-verified number: e(0.3) = -1.0226295149... (matches both engines + finite-n).
    @test tfim_gs_energy_density(0.3) ≈ -1.0226295149208 atol = 1e-10
    # linear scaling in J (e(g) ∝ J).
    @test tfim_gs_energy_density(0.4; J = 3.0) ≈ 3.0 * tfim_gs_energy_density(0.4) atol = 1e-12
end

@testset "tfim_dispersion: ε_k closed form, minimum = gap at k=0" begin
    J = 1.0
    for g in (0.2, 0.5, 0.9)
        h = g * J
        for k in (0.0, 0.5, 1.3, π)
            @test tfim_dispersion(k, J, h) ≈ 2J * sqrt(1 + g^2 - 2g * cos(k)) atol = 1e-13
        end
        # ε is minimized at k = 0, where ε_0 = 2J|1-g| = the gap magnitude.
        @test tfim_dispersion(0.0, J, h) ≈ abs(tfim_gap(g; J = J)) atol = 1e-13
        @test tfim_dispersion(0.0, J, h) ≤ tfim_dispersion(0.7, J, h) + 1e-13
    end
    @test_throws ArgumentError tfim_dispersion(0.0, -1.0, 0.1)
end

@testset "tfim_gs_energy_finite: == independent BdG eigvals, cmx number, converges" begin
    # The analytic finite-n energy must equal the INDEPENDENT per-mode BdG-eigvals
    # computation (matrix eigendecomposition path) to machine precision.
    for g in (0.1, 0.3, 0.6), n in (6, 8, 12, 18)
        @test tfim_gs_energy_finite(n, g) ≈ _e_finite_bdg(n, g) atol = 1e-12
    end
    # cmx-verified: n=18, g=0.3 → -1.0226295149... (matches thermodynamic e(g)).
    @test tfim_gs_energy_finite(18, 0.3) ≈ -1.0226295149236 atol = 1e-10
    # convergence to the thermodynamic limit as n grows (finite-n above, e(g) below).
    e∞ = tfim_gs_energy_density(0.3)
    errs = [abs(tfim_gs_energy_finite(n, 0.3) - e∞) for n in (8, 12, 18, 30)]
    @test errs[end] < errs[1]                       # monotone shrinking
    @test errs[end] < 1e-8                          # n=30 is < 1e-8 from the limit
    @test tfim_gs_energy_finite(60, 0.3) ≈ e∞ atol = 1e-10
    @test_throws ArgumentError tfim_gs_energy_finite(0, 0.3)
end

@testset "tfim_pt_energy_density: even-only series, residual O(g⁸) vs exact" begin
    # PT series: e_PT/J = -1 - g²/4 - g⁴/64 - g⁶/256. c₂ = -1/4 (2nd-order RS PT).
    @test tfim_pt_energy_density(0.0) ≈ -1.0 atol = 1e-15
    # explicit coefficients (independent reconstruction of the closed form).
    g = 0.123
    @test tfim_pt_energy_density(g) ≈ -1 - g^2 / 4 - g^4 / 64 - g^6 / 256 atol = 1e-15
    # residual vs the EXACT energy scales as g⁸ (the next, dropped, term): log-log
    # slope ≈ 8 over a small-g window. The window stays ABOVE machine noise: the
    # smallest residual here (g=0.05) is ~9e-14, the largest (g=0.18) ~1.6e-9 — both
    # far from the ~1e-16 roundoff floor that would corrupt the fit at smaller g.
    gs = [0.05, 0.08, 0.12, 0.18]
    res = [abs(tfim_pt_energy_density(g) - tfim_gs_energy_density(g)) for g in gs]
    @test all(res .> 1e-15)                          # safely above roundoff
    @test isapprox(_ff_loglog_slope(gs, res), 8.0; atol = 0.1)
    # at small g the PT energy tracks the exact energy tightly (c₂ dominant).
    @test abs(tfim_pt_energy_density(0.05) - tfim_gs_energy_density(0.05)) < 1e-9
end

@testset "tfim_gap: Δ = 2J(1-g), closes linearly at the QCP" begin
    for g in (0.0, 0.3, 0.7, 1.0)
        @test tfim_gap(g) ≈ 2 * (1 - g) atol = 1e-14
        @test tfim_gap(g; J = 1.5) ≈ 3.0 * (1 - g) atol = 1e-14
    end
    @test tfim_gap(1.0) ≈ 0.0 atol = 1e-14          # gap closes at g = 1
    # linear closing: Δ(g)/Δ(0) = 1 - g.
    @test tfim_gap(0.25) / tfim_gap(0.0) ≈ 0.75 atol = 1e-14
end

@testset "tfim_free_energy_density: f(β,g) → e(g) as β → ∞" begin
    g = 0.3
    e∞ = tfim_gs_energy_density(g)
    fs = [tfim_free_energy_density(β, g) for β in (1.0, 5.0, 20.0, 100.0)]
    # f decreases toward e(g) (the ground energy) and the residual shrinks with β.
    res = [abs(f - e∞) for f in fs]
    @test res[end] < res[1]                          # monotone toward the limit
    @test tfim_free_energy_density(100.0, g) ≈ e∞ atol = 1e-9   # β=100 hits the GS energy
    # at very high temperature (small β) f ≈ -(ln2)/β per site (the ε→0 entropy term);
    # sanity: f is finite and below the ground energy is impossible (f ≥ e at any β>0
    # is FALSE in general; the variational bound is f ≤ e). Assert f ≤ e(g).
    @test tfim_free_energy_density(2.0, g) ≤ e∞ + 1e-12
    @test_throws ArgumentError tfim_free_energy_density(-1.0, g)
end
