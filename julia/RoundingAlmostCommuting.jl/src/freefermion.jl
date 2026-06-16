# freefermion.jl — the EXACT (Jordan-Wigner free-fermion) solver for the 1D
# transverse-field Ising model, the INDEPENDENT GROUND TRUTH against which the
# rounding algorithm of arXiv:2605.26096 is compared (epic rac-gf8, bead rac-gf8.2).
# Pure Julia (LinearAlgebra only); NO rac/librac dependency — this is the analytic
# benchmark, deliberately on a different code path from the rounding pipeline
# (CLAUDE.md Rule 5/6: assert against an INDEPENDENT baseline). It is itself the
# baseline that the uncapped exact-diagonalization solver (rac-gf8.3) and the
# 3-curve energy figure (rac-gf8.9) are checked against.
#
# PHYSICS (Pfeuty 1970, "The one-dimensional Ising model with a transverse field",
# Ann. Phys. 57, 79; Sachdev, "Quantum Phase Transitions", Ch. 4). The chain
#   H = -J Σ_i Z_i Z_{i+1} - h Σ_i X_i,    g := h/J
# maps under the Jordan-Wigner transformation to free fermions with dispersion
#   ε_k = 2J sqrt(1 + g² - 2 g cos k).                          (Pfeuty eq. 3.1)
# (Translated from Pfeuty's z-field/x-coupling convention to this project's
# x-field/z-coupling convention; the two are related by a global Hadamard, so the
# spectrum is identical.) The ferromagnetic/ordered phase is g < 1, the quantum
# critical point g = 1 (gap closes), the paramagnetic phase g > 1.
#
# GROUND TRUTH (.cmx_scope.json OBJECTIVE 1; every number below reproduced as a
# regression assert in test_freefermion.jl):
#   * thermodynamic ground energy per site
#       e(g)/J = -(1/π) ∫₀^π sqrt(1+g²-2g cos k) dk = -(2/π)(1+g) E(4g/(1+g)²),
#     where E(m) is the COMPLETE ELLIPTIC INTEGRAL OF THE SECOND KIND in the
#     PARAMETER convention E(m) = ∫₀^{π/2} sqrt(1 - m sin²θ) dθ (m = k², not the
#     modulus k). Verified e(g) elliptic == direct integral to < 1e-12 on g∈[0,1];
#     e(0) = -J EXACTLY.
#   * small-g (perturbation-theory) expansion, ONLY EVEN POWERS (the "double-touch"
#     property — every virtual X-flip must be undone by a second X on the same site):
#       e(g)/J = -1 - g²/4 - g⁴/64 - g⁶/256 - ...   (c₂ = -1/4 matches 2nd-order RS PT)
#   * thermodynamic gap in the ordered phase  Δ(g) = 2J(1 - g) = 2J - 2h  (→ 0 at g=1).
#   * finite-n ground energy (even/Neveu-Schwarz parity sector, antiperiodic BC,
#     momenta k = (2m+1)π/n) matches the periodic-chain ED to < 1e-8 and converges
#     to e(g) (g=0.3, n=18 → -1.0226295149..., the thermodynamic value).
#   * thermodynamic free-energy density
#       f(β,g)/J = -(1/(βπ)) ∫₀^π ln(2 cosh(β ε_k/2)) dk   → e(g) as β → ∞.
#
# INDEPENDENCE OF THE TWO ENERGY ROUTINES (Rule 5/6). The elliptic-E form
# [`tfim_gs_energy_density`] computes E(m) by the AGM (arithmetic-geometric-mean)
# iteration — a NON-quadrature algorithm. The direct-integral form
# [`tfim_gs_energy_density_integral`] uses Gauss-Legendre quadrature. They are
# genuinely different code paths, so their agreement to 1e-12 is a real cross-check,
# not a tautology.

using LinearAlgebra

# ============================================================================
# Gauss-Legendre quadrature (Golub-Welsch): nodes/weights as the eigendecomposition
# of the symmetric tridiagonal Jacobi matrix of the Legendre recurrence. The
# quadrature ENGINE for the direct integrals (NOT used for the elliptic-E form,
# which goes through the AGM — see the independence note above).
# ============================================================================

# Nodes x_i ∈ (-1,1) and weights w_i for N-point Gauss-Legendre on [-1,1].
function _gauss_legendre(N::Integer)
    N ≥ 1 || throw(ArgumentError("_gauss_legendre: N=$N must be ≥ 1"))
    N == 1 && return ([0.0], [2.0])
    β = [k / sqrt(4.0 * k^2 - 1.0) for k in 1:N-1]   # off-diagonal of Jacobi matrix
    e = eigen(SymTridiagonal(zeros(N), β))
    x = e.values
    w = 2.0 .* (e.vectors[1, :] .^ 2)                # Golub-Welsch weight = 2·(first comp)²
    return x, w
end

# ∫_a^b f(t) dt by N-point Gauss-Legendre. Exact for polynomials up to degree 2N-1;
# for the smooth Ising integrands convergence is geometric away from the QCP g=1
# (where the integrand sqrt has a boundary singularity but stays integrable; N=128
# resolves it to < 1e-12).
function _gl_integrate(f, a::Real, b::Real, N::Integer)
    x, w = _gauss_legendre(N)
    c = (b - a) / 2
    d = (b + a) / 2
    return c * sum(w[i] * f(c * x[i] + d) for i in 1:N)
end

# ============================================================================
# Complete elliptic integral E(m), PARAMETER convention, via the AGM iteration.
# E(m) = K(m) · (1 - Σ_{n≥0} 2^{n-1} c_n²), with a₀=1, b₀=√(1-m), c₀=√m and
# a_{n+1}=(aₙ+bₙ)/2, b_{n+1}=√(aₙbₙ), c_{n+1}=(aₙ-bₙ)/2; K(m)=π/(2 a_∞).
# (Abramowitz & Stegun 17.6; the AGM converges quadratically.) This is the
# INDEPENDENT (non-quadrature) engine for the elliptic-E energy form.
#
# TERMINATION (load-bearing). A naive `while |cₙ| > tol` loop does NOT terminate
# for some m (e.g. m=0.5): once the AGM has converged, cₙ stalls at an ULP-level
# floor (~5e-17) just above any fixed tol, while the weight 2ⁿ keeps growing and
# 2ⁿcₙ² OVERFLOWS, corrupting E to ±1e28. The robust stop is: break as soon as cₙ
# stops shrinking (a==b to machine precision, or |cₙ| ≥ |cₙ₋₁|, or cₙ==0), with a
# hard cap (AGM needs ≤ ~7 iterations at double precision). The fail-fast guard for
# the divergent term is the shrinking test, not the magnitude tolerance.
# ============================================================================

"""
    ellipE(m::Real) -> Float64

Complete elliptic integral of the second kind in the **parameter** convention,
`E(m) = ∫₀^{π/2} sqrt(1 - m sin²θ) dθ`, `0 ≤ m ≤ 1` (so `m = k²` for modulus `k`).
Computed by the arithmetic-geometric-mean iteration (quadratically convergent),
deliberately a different numerical method from the Gauss-Legendre quadrature used
by the direct-integral energy form. `E(0) = π/2`, `E(1) = 1`.
"""
function ellipE(m::Real)
    (0.0 ≤ m ≤ 1.0) || throw(ArgumentError("ellipE: parameter m=$m must be in [0,1]"))
    m == 0.0 && return π / 2
    m == 1.0 && return 1.0
    a = 1.0
    b = sqrt(1.0 - m)
    c = sqrt(m)
    sumc = 0.5 * c^2                      # n = 0 term: 2⁻¹ c₀²
    pw = 1.0                              # 2^{n-1}; starts at 2⁰ for the n=1 term
    cprev = Inf
    for _ in 1:60                         # hard cap: AGM needs ≤ ~7 at double precision
        cn = (a - b) / 2
        a, b = (a + b) / 2, sqrt(a * b)
        sumc += pw * cn^2
        pw *= 2.0
        # break BEFORE the weight 2ⁿ can overflow against a stalled cₙ (see note above)
        (a == b || abs(cn) ≥ abs(cprev) || cn == 0.0) && break
        cprev = cn
    end
    K = π / (2 * a)
    return K * (1.0 - sumc)
end

# ============================================================================
# Dispersion + energies
# ============================================================================

"""
    tfim_dispersion(k::Real, J::Real, h::Real) -> Float64

The Jordan-Wigner free-fermion dispersion of the 1D TFIM (Pfeuty 1970 eq. 3.1):
`ε_k = 2J sqrt(1 + g² - 2 g cos k)` with `g = h/J`. Non-negative; minimal at
`k = 0` where `ε_0 = 2J|1 - g| = 2|J - h|` (the thermodynamic gap, see
[`tfim_gap`](@ref)).
"""
function tfim_dispersion(k::Real, J::Real, h::Real)
    J > 0 || throw(ArgumentError("tfim_dispersion: J=$J must be > 0"))
    g = h / J
    return 2 * J * sqrt(1 + g^2 - 2 * g * cos(k))
end

"""
    tfim_gs_energy_density(g::Real; J::Real=1.0) -> Float64

Thermodynamic ground-state energy PER SITE of the 1D TFIM via the closed form
(Pfeuty 1970): `e(g) = -(2J/π)(1 + g) E(4g/(1+g)²)`, with `E` the complete elliptic
integral of the second kind in the **parameter** convention ([`ellipE`](@ref)).
`g = h/J ≥ 0`. Equals the direct momentum integral
[`tfim_gs_energy_density_integral`](@ref) to < 1e-12 (the cross-check), and gives
`e(0) = -J` exactly (the classical ferromagnet). Reduces by `1/J` to the physical
per-site energy of the unscaled model.
"""
function tfim_gs_energy_density(g::Real; J::Real=1.0)
    g ≥ 0 || throw(ArgumentError("tfim_gs_energy_density: g=$g must be ≥ 0"))
    J > 0 || throw(ArgumentError("tfim_gs_energy_density: J=$J must be > 0"))
    return -(2 * J / π) * (1 + g) * ellipE(4 * g / (1 + g)^2)
end

"""
    tfim_gs_energy_density_integral(g::Real; J::Real=1.0, N::Integer=128) -> Float64

The INDEPENDENT (Gauss-Legendre quadrature) baseline for the thermodynamic
ground-state energy per site: `e(g) = -(J/π) ∫₀^π sqrt(1 + g² - 2 g cos k) dk`
(= `-(1/(2π)) ∫₀^π ε_k dk`, the filled-Dirac-sea energy per site). `N` is the
quadrature order. This and [`tfim_gs_energy_density`](@ref) (the AGM elliptic-E
form) are different code paths; their agreement to 1e-12 certifies both.
"""
function tfim_gs_energy_density_integral(g::Real; J::Real=1.0, N::Integer=128)
    g ≥ 0 || throw(ArgumentError("tfim_gs_energy_density_integral: g=$g must be ≥ 0"))
    J > 0 || throw(ArgumentError("tfim_gs_energy_density_integral: J=$J must be > 0"))
    return -(J / π) * _gl_integrate(k -> sqrt(1 + g^2 - 2 * g * cos(k)), 0, π, N)
end

"""
    tfim_gs_energy_finite(n::Integer, g::Real; J::Real=1.0) -> Float64

Finite-`n` free-fermion ground-state energy PER SITE in the even (Neveu-Schwarz)
parity sector of the PERIODIC chain: antiperiodic boundary conditions give momenta
`k = (2m+1)π/n`, `m = 0,…,n-1`, and the BdG ground energy is
`E₀ = -(1/2) Σ_k ε_k`, so `e_n(g) = E₀/n = -(J/(2n)) Σ_k sqrt(1+g²-2g cos k)·2`.
Matches the periodic-chain exact diagonalization (rac-gf8.3) to < 1e-8 and
converges to [`tfim_gs_energy_density`](@ref) as `n → ∞`.
"""
function tfim_gs_energy_finite(n::Integer, g::Real; J::Real=1.0)
    n ≥ 1 || throw(ArgumentError("tfim_gs_energy_finite: n=$n must be ≥ 1"))
    g ≥ 0 || throw(ArgumentError("tfim_gs_energy_finite: g=$g must be ≥ 0"))
    J > 0 || throw(ArgumentError("tfim_gs_energy_finite: J=$J must be > 0"))
    s = 0.0
    for m in 0:n-1
        k = (2 * m + 1) * π / n
        s += 2 * sqrt(1 + g^2 - 2 * g * cos(k))    # ε_k / J
    end
    return -0.5 * J * s / n
end

"""
    tfim_pt_energy_density(g::Real; J::Real=1.0) -> Float64

The small-`g` perturbation-theory (Rayleigh-Schrödinger) expansion of the ground
energy per site, truncated at `g⁶`: `e_PT(g)/J = -1 - g²/4 - g⁴/64 - g⁶/256`. ONLY
even powers survive (the double-touch property: every virtual X-flip costs `ΔE=4J`
and must be undone). The leading `c₂ = -1/4` matches 2nd-order PT exactly
(`E^(2)/site = -h²/(4J)`). Agrees with the exact [`tfim_gs_energy_density`](@ref)
to `O(g⁸)`; the residual is the quantity the rounding-vs-PT figure (rac-gf8.9) plots.
"""
function tfim_pt_energy_density(g::Real; J::Real=1.0)
    return J * (-1 - g^2 / 4 - g^4 / 64 - g^6 / 256)
end

"""
    tfim_gap(g::Real; J::Real=1.0) -> Float64

The thermodynamic single-particle (QUASIPARTICLE) gap of the 1D TFIM in the ordered
phase `Δ(g) = 2J(1 - g) = 2J - 2h = min_k ε_k = ε_{k=0}` (Pfeuty 1970; vanishes
LINEARLY at the quantum critical point `g = 1`). For `g > 1` the physical gap is
`2J(g - 1)`; this routine returns the signed `2J(1 - g)` so a sign change flags the
QCP crossing. NOTE: this is the bulk quasiparticle gap, NOT the finite-N
symmetry-broken DOUBLET splitting E₁ - E₀ ~ g^n (the two near-degenerate ordered
ground states), which is exponentially small in `n` in the ferromagnetic phase.
"""
tfim_gap(g::Real; J::Real=1.0) = 2 * J * (1 - g)

"""
    tfim_free_energy_density(β::Real, g::Real; J::Real=1.0, N::Integer=256) -> Float64

Thermodynamic free-energy density (per site) of the 1D TFIM at inverse temperature
`β`: `f(β,g) = -(1/(βπ)) ∫₀^π ln(2 cosh(β ε_k/2)) dk`, with `ε_k` the dispersion
([`tfim_dispersion`](@ref)) and the integral by Gauss-Legendre quadrature (order
`N`). As `β → ∞`, `f → e(g)` ([`tfim_gs_energy_density`](@ref)); this is the
finite-temperature ground truth for the partition-function comparison (rac-gf8).
"""
function tfim_free_energy_density(β::Real, g::Real; J::Real=1.0, N::Integer=256)
    β > 0 || throw(ArgumentError("tfim_free_energy_density: β=$β must be > 0"))
    g ≥ 0 || throw(ArgumentError("tfim_free_energy_density: g=$g must be ≥ 0"))
    J > 0 || throw(ArgumentError("tfim_free_energy_density: J=$J must be > 0"))
    integrand = k -> begin
        εk = 2 * J * sqrt(1 + g^2 - 2 * g * cos(k))
        log(2 * cosh(β * εk / 2))
    end
    return -(1 / (β * π)) * _gl_integrate(integrand, 0, π, N)
end
