# free_energy_envelopes.jl — EXP/Obj3(a): the free-energy error of rounding-to-commuting
# vs inverse temperature beta, against the per-site free-energy bound ||H-Hhat||/n (the
# elementary 1-Lipschitz fact; Weyl; cf. Peierls-Bogoliubov), with the paper's Capel
# Gibbs-state TRACE-DISTANCE envelope e^{2 beta ||H-Hhat||} - 1 drawn as a REFERENCE curve.
# (epic rac-gf8, bead rac-gf8.11, panel a.)
#
# THE MODELS. Two 2-local almost-commuting qubit Hamiltonians (the input of
# thm:transforming-hamiltonian, main.tex:1601), both whole-H rescaled so every ||h_I|| <= 1
# (the unit-norm hypothesis, main.tex:1605):
#   * the weak-field 1D transverse-field Ising chain H = -J sum ZZ - h sum X (eq:ising,
#     main.tex:185), tfim_chain(n, J, h), realized eps = 2g/(1+g^2) at g = h/J;
#   * the near-commuting chain H = -J sum ZZ + delta sum XX (a classical Ising base + a
#     small non-commuting XX), near_commuting_chain(n, delta), realized eps = O(delta).
# Rounding DISCARDS the non-commuting field/perturbation, snapping H to the classical Ising
# chain Hhat = -sJ sum ZZ (the global Z-base pinch, lemma:double-extra-cheese, main.tex:1803;
# max_pair_commutator(Hhat) = 0 exactly). The MECHANICAL rounded output is used (FINDINGS A3).
#
# THE FREE-ENERGY BOUND, AND A REFERENCE CURVE (they concern DIFFERENT objects; this is the
# honest point of the panel):
#   * THE FREE-ENERGY BOUND (1-Lipschitz; Weyl; cf. Peierls-Bogoliubov) bounds the per-site
#     FREE ENERGY: the free energy F(beta) = -(1/beta) ln Tr e^{-beta H} is 1-Lipschitz in the
#     operator norm (via Weyl's inequality on the spectrum plus monotonicity of log-sum-exp),
#     |F(H) - F(Hhat)| <= ||H - Hhat||, hence per site |f_round - f_exact| <= ||H-Hhat||/n.
#     For the TFIM the discarded field is -h sum X with ||sum X|| = n h (commuting unit-norm
#     terms), so ||H-Hhat||_phys = h n EXACTLY and the per-site bound is ||H-Hhat||/n = h
#     EXACTLY (beta-independent). For the near-commuting chain it is delta. THIS is the bound
#     the free-energy error provably obeys at every beta.
#   * THE CAPEL REFERENCE CURVE (prop:continuity, main.tex:1925, cite Capel_2025) bounds the
#     Gibbs-state TRACE distance, NOT the free energy:
#       ||rho_beta(H) - rho_beta(Hhat)||_1 <= e^{2 beta ||H-Hhat||} - 1.
#     It grows UNBOUNDEDLY in beta (the exponential) and is vacuous (>= 1) for all but tiny
#     beta here. It is plotted only as a reference; that it happens to sit above |df| in this
#     regime is EMPIRICAL/incidental, NOT a proven free-energy bound.
#
# THE POINT (the memo's headline for Obj3a). The free-energy error of rounding-to-classical
# is small and SATURATES as beta -> inf at the ground-energy-per-site error (g^2/4 + O(g^4)
# for the TFIM); it obeys the tight, beta-independent 1-Lipschitz bound ||H-Hhat||/n at every
# beta. The paper's Capel curve is correct for the OBJECT IT BOUNDS (the Gibbs-state trace
# distance) but, drawn here for reference against the free energy, is enormously loose
# (e^{2 beta ||H-Hhat||} blows up to 1e+208 at beta=100, g=0.3) -- it is a worst-case
# trace-distance guarantee, not a free-energy estimate (consistent with Obj1/Obj2 and
# paper/FINDINGS: the constants are loose where rounding is physically interesting). That the
# Capel curve sits above the observed |df| here is an empirical observation, not a proven
# free-energy bound.
#
# CODE PATHS (Rule 5/6 — every assertion is against an INDEPENDENT baseline). f_exact is the
# dense exact diagonalization of the full quantum H (free_energy_density, ed.jl, LinearAlgebra
# eigvals on the 2^n lift). f_round is the dense ED of the rounded COMMUTING Hhat AND is
# cross-checked against the C classical joint-eigenbasis core free_energy_commuting
# (api_partition.jl / rac_partition.h:120) — a genuinely different path — to ~1e-10. The
# operator-norm distance ||H-Hhat|| is the dense opnorm of the lifted difference. n=8 (2^8=256,
# dense ED cheap; the rounded chain is open so the n>4 cross-check uses the C transfer matrix).
#
# REGRESSION ASSERTS (the bound is the spec, Rule 3; asserted at run time, fail-loud):
#   (1) max_pair_commutator(Hhat) <= 1e-12 (rounding -> exactly commuting classical Ising).
#   (2) ||H-Hhat||_phys = h*n (TFIM) / delta*n (near-comm) to 1e-10 (discarded field is -h sum X).
#   (3) |f_round - f_exact| <= ||H-Hhat||/n at EVERY beta (the 1-Lipschitz per-site bound holds).
#   (4) f_round (dense ED) == free_energy_commuting (C classical core) to 1e-9 (independent path,
#       on the OPEN chain at small n; the C dense path caps at n<=4 so checked there).
#   (5) the Capel reference curve e^{2 beta ||H-Hhat||}-1 is vacuous (> 1) for beta >= a small
#       threshold (it is the looser, trace-distance object). EMPIRICAL observation (not a
#       proven free-energy bound): it happens to sit above the actual |df| at every sampled beta.
# Palette: Tokyo-Night-Storm (mirror of the sibling docs/plots). ONE 720 px PNG into
# docs/src/assets/, plus a committed results file docs/research/data/obj3_envelopes.md.

using CairoMakie
using RoundingAlmostCommuting
using LinearAlgebra
using Printf

# ---- unified theme (verbatim from the sibling docs/plots) ----
set_theme!(Theme(
    backgroundcolor = "#24283b",
    textcolor = "#c0caf5",
    Axis = (backgroundcolor="#1f2335", xgridcolor=("#565f89",0.4),
            ygridcolor=("#565f89",0.4), xtickcolor="#565f89", ytickcolor="#565f89",
            leftspinecolor="#565f89", bottomspinecolor="#565f89",
            topspinevisible=false, rightspinevisible=false),
    palette = (color = ["#7dcfff","#9ece6a","#bb9af7","#e0af68","#f7768e","#7aa2f7"],),
    fontsize = 15,
))

const NQ = 8          # dense ED of the 2^8 = 256-dim lift (cheap); rounded chain is the
const J0 = 1.0        # classical Ising model, also reachable by the O(n) transfer matrix.

# Build a model, round it, return (Hhat, eps, dist_phys, s) where dist_phys = ||H-Hhat|| in
# physical (un-rescaled) units and s is the whole-H scale. f_exact / f_round below take
# PHYSICAL beta; the rescaled H lives at rescaled beta = beta_phys / s (H_resc = s H_phys, so
# Z(beta_p; H_phys) = Z(beta_p/s; H_resc)) and physical f = (1/s) f_resc(beta_p/s).
function setup_tfim(g::Real)
    H, s = tfim_chain(NQ, J0, g*J0; periodic=true, rescale=true)
    eps = tfim_chain_epsilon(NQ, J0, g*J0; periodic=true, rescale=true)
    Hhat = rounded(round_hamiltonian(H, eps))
    dist = opnorm(Matrix(hamiltonian_matrix(H)) .- Matrix(hamiltonian_matrix(Hhat))) / s
    return (H=H, Hhat=Hhat, eps=eps, dist=dist, s=s, comm=max_pair_commutator(round_hamiltonian(H, eps)))
end

function setup_nearcomm(delta::Real)
    H, s = near_commuting_chain(NQ, delta; J=J0, periodic=true, rescale=true)
    eps = near_commuting_chain_epsilon(NQ, delta; periodic=true, rescale=true)
    Hhat = rounded(round_hamiltonian(H, eps))
    dist = opnorm(Matrix(hamiltonian_matrix(H)) .- Matrix(hamiltonian_matrix(Hhat))) / s
    return (H=H, Hhat=Hhat, eps=eps, dist=dist, s=s, comm=max_pair_commutator(round_hamiltonian(H, eps)))
end

# physical per-site free energies at physical beta (dense ED, ed.jl) ----------------------
f_exact_phys(m, bp) = free_energy_density(m.H,    bp / m.s) / m.s
f_round_phys(m, bp) = free_energy_density(m.Hhat, bp / m.s) / m.s

# ---- the two model instances ----
const G_TFIM   = 0.3                       # TFIM field ratio (eps = 2g/(1+g^2) = 0.5505)
const D_NEAR   = 0.1                       # near-commuting XX strength
mT = setup_tfim(G_TFIM)
mN = setup_nearcomm(D_NEAR)

# ---- assert (1)/(2): rounding -> classical, the discarded-field distance ----
@assert mT.comm ≤ 1e-12 "TFIM Hhat not exactly commuting: $(mT.comm)"
@assert mN.comm ≤ 1e-12 "near-comm Hhat not exactly commuting: $(mN.comm)"
@assert abs(mT.dist - G_TFIM*NQ) ≤ 1e-10 "TFIM ||H-Hhat|| = $(mT.dist) != h*n = $(G_TFIM*NQ)"
@assert abs(mN.dist - D_NEAR*NQ) ≤ 1e-10 "near-comm ||H-Hhat|| = $(mN.dist) != delta*n = $(D_NEAR*NQ)"

# ---- assert (4): f_round (dense ED) == free_energy_commuting (C classical core), small OPEN
#      chain (the C dense joint-eigenbasis path caps at n<=4; check there + transfer at NQ). ----
let n4 = 4
    H4, s4 = near_commuting_chain(n4, D_NEAR; J=J0, periodic=false, rescale=true)
    Hh4 = rounded(round_hamiltonian(H4, near_commuting_chain_epsilon(n4, D_NEAR; periodic=false)))
    fED  = free_energy_density(Hh4, 1.0)
    fCom = free_energy_commuting(Hh4, 1.0) / n4
    @assert abs(fED - fCom) ≤ 1e-9 "free_energy_commuting (C) != dense ED at n=4: $fED vs $fCom"
    # the O(n) transfer matrix on the OPEN rounded chain (uncapped) also agrees:
    Hopen, sopen = near_commuting_chain(NQ, D_NEAR; J=J0, periodic=false, rescale=true)
    Hho = rounded(round_hamiltonian(Hopen, near_commuting_chain_epsilon(NQ, D_NEAR; periodic=false)))
    fEDo = free_energy_density(Hho, 1.0)
    fTr  = -log(partition_function_transfer(Hho, 1.0)) / (1.0 * NQ)
    @assert abs(fEDo - fTr) ≤ 1e-9 "transfer-matrix Z != dense ED at n=$NQ: $fEDo vs $fTr"
    global _xcheck_n4 = abs(fED - fCom); global _xcheck_tr = abs(fEDo - fTr)
end

# ============================================================================
# beta sweep + the bound certification (assert 3 and 5)
# ============================================================================
betas = exp10.(range(log10(0.1), log10(100.0); length = 40))

function sweep(m)
    df = Float64[]; capel = Float64[]
    for bp in betas
        d = abs(f_round_phys(m, bp) - f_exact_phys(m, bp))
        push!(df, d)
        push!(capel, exp(2 * bp * m.dist) - 1)            # Capel Gibbs-state trace-L1 envelope
    end
    return df, capel
end
dfT, capelT = sweep(mT)
dfN, capelN = sweep(mN)
lipT = mT.dist / NQ                                         # 1-Lipschitz per-site bound = h (TFIM)
lipN = mN.dist / NQ                                         # 1-Lipschitz per-site bound = delta (near-comm)

# assert (3): the 1-Lipschitz per-site free-energy bound holds at every beta (both models).
for (i, bp) in enumerate(betas)
    @assert dfT[i] ≤ lipT + 1e-12 "TFIM 1-Lipschitz bound violated at beta=$bp: |df|=$(dfT[i]) > $(lipT)"
    @assert dfN[i] ≤ lipN + 1e-12 "near-comm 1-Lipschitz bound violated at beta=$bp: |df|=$(dfN[i]) > $(lipN)"
end
# EMPIRICAL observation (not a proven free-energy bound): the Capel trace-distance reference
# curve happens to sit above the actual |df| everywhere here; it is also vacuous (>1) past a
# small beta threshold (it is the looser, different object).
for (i, bp) in enumerate(betas)
    @assert capelT[i] ≥ dfT[i] "TFIM Capel reference below actual |df| at beta=$bp (empirical, not a proven bound)"
    @assert capelN[i] ≥ dfN[i] "near-comm Capel reference below actual |df| at beta=$bp (empirical, not a proven bound)"
end
capel_vacuous_beta = betas[findfirst(>=(1.0), capelT)]      # smallest beta where Capel >= 1

# ---- report the key numbers (concrete, Rule 12) ----
println("=== Obj3a free-energy error vs the 1-Lipschitz bound + Capel reference (n=$NQ, J=$J0) ===")
@printf("TFIM g=%.2f: eps=%.4f  ||H-Hhat||=%.4f  1-Lipschitz ||H-Hhat||/n = %.4f\n", G_TFIM, mT.eps, mT.dist, lipT)
@printf("near-comm delta=%.2f: eps=%.4f  ||H-Hhat||=%.4f  1-Lipschitz /n = %.4f\n", D_NEAR, mN.eps, mN.dist, lipN)
@printf("f_round cross-checks: |ED - C-commuting| (n=4) = %.2e ; |ED - transfer| (n=%d) = %.2e\n",
        _xcheck_n4, NQ, _xcheck_tr)
@printf("TFIM |df|: peak = %.5f (at beta=%.2f), beta->inf saturation = %.5f (= g^2/4 = %.5f region)\n",
        maximum(dfT), betas[argmax(dfT)], dfT[end], G_TFIM^2/4)
@printf("Capel becomes vacuous (>=1) at beta=%.3f; Capel at beta=100 = %.3e (TFIM)\n",
        capel_vacuous_beta, capelT[end])

# ============================================================================
# PLOT: two stacked panels (TFIM; near-commuting), log-log error vs the two envelopes.
# ============================================================================
fig = Figure(size = (720, 760))

function panel!(ax, df, capel, lipbound, eps, dist, label)
    flr(v) = max.(v, 1e-14)
    hdf  = scatterlines!(ax, betas, flr(df); color = "#f7768e", linewidth = 2.5, markersize = 7)
    hcap = lines!(ax, betas, flr(capel);     color = "#7aa2f7", linewidth = 2.5, linestyle = :dash)
    hlip = hlines!(ax, [lipbound];           color = "#9ece6a", linewidth = 2, linestyle = :dot)
    hyperbolic = lines!(ax, betas, fill(1.0, length(betas)); color = ("#565f89", 0.7),
                        linewidth = 1, linestyle = :dashdot)
    return hdf, hcap, hlip, hyperbolic
end

axA = Axis(fig[1, 1];
    title = "1D TFIM g=$(G_TFIM) (eps=$(round(mT.eps;digits=3))): free-energy error vs the bound + Capel reference  (eq:ising, main.tex:185)",
    titlesize = 11, xlabel = "inverse temperature  beta", ylabel = "error / bound",
    xscale = log10, yscale = log10)
hdfA, hcapA, hlipA, hvA = panel!(axA, dfT, capelT, lipT, mT.eps, mT.dist, "TFIM")
text!(axA, 0.12, lipT; text = @sprintf("1-Lipschitz ||H-Hhat||/n = h = %.2f", lipT),
      align = (:left, :bottom), color = "#9ece6a", fontsize = 10, offset = (0, 2))
text!(axA, 30.0, capelT[end]; text = @sprintf("Capel ref -> %.0e\n(vacuous)", capelT[end]),
      align = (:right, :top), color = "#7aa2f7", fontsize = 10, offset = (0, -4))
axislegend(axA, [hdfA, hcapA, hlipA, hvA],
    ["|f_round - f_exact| (dense ED, per site)",
     "Capel e^{2 beta ||H-Hhat||}-1 reference (trace dist; prop:continuity, main.tex:1925)",
     "1-Lipschitz ||H-Hhat||/n  (Weyl; cf. Peierls-Bogoliubov)",
     "1 (trace-distance saturation)"];
    position = :rb, framevisible = true, backgroundcolor = ("#1f2335", 0.9),
    labelcolor = "#c0caf5", patchsize = (24, 12), labelsize = 9)

axB = Axis(fig[2, 1];
    title = "Near-commuting chain delta=$(D_NEAR) (eps=$(round(mN.eps;digits=3))): -J sum ZZ + delta sum XX",
    titlesize = 11, xlabel = "inverse temperature  beta", ylabel = "error / bound",
    xscale = log10, yscale = log10)
hdfB, hcapB, hlipB, hvB = panel!(axB, dfN, capelN, lipN, mN.eps, mN.dist, "near-comm")
text!(axB, 0.12, lipN; text = @sprintf("1-Lipschitz ||H-Hhat||/n = delta = %.2f", lipN),
      align = (:left, :bottom), color = "#9ece6a", fontsize = 10, offset = (0, 2))
axislegend(axB, [hdfB, hcapB, hlipB, hvB],
    ["|f_round - f_exact| (dense ED, per site)",
     "Capel e^{2 beta ||H-Hhat||}-1 reference (trace dist)",
     "1-Lipschitz ||H-Hhat||/n  (Weyl; cf. Peierls-Bogoliubov)",
     "1 (trace-distance saturation)"];
    position = :rb, framevisible = true, backgroundcolor = ("#1f2335", 0.9),
    labelcolor = "#c0caf5", patchsize = (24, 12), labelsize = 9)

out = joinpath(@__DIR__, "..", "src", "assets", "free_energy_envelopes.png")
save(out, fig; px_per_unit = 2)
println("WROTE ", abspath(out))

# ============================================================================
# committed machine-readable results file (the memo cites these numbers).
# ============================================================================
datadir = joinpath(@__DIR__, "..", "research", "data")
mkpath(datadir)
datafile = joinpath(datadir, "obj3_envelopes.md")
open(datafile, "w") do io
    println(io, "# Obj3(a) — free-energy error of rounding-to-commuting vs the 1-Lipschitz bound (Capel as reference)")
    println(io)
    println(io, "Generated by `docs/plots/free_energy_envelopes.jl` (bead rac-gf8.11, panel a).")
    println(io, "Models: 1D TFIM g=$(G_TFIM) and near-commuting chain delta=$(D_NEAR), n=$NQ, J=$J0,")
    println(io, "whole-H rescaled (||h_I||<=1, main.tex:1605). Rounding: thm:transforming-hamiltonian,")
    println(io, "main.tex:1601 (mechanical output, FINDINGS A3). Free-energy bound: |df| <= ||H-Hhat||/n,")
    println(io, "the elementary 1-Lipschitz fact (Weyl; cf. Peierls-Bogoliubov). Capel reference curve:")
    println(io, "prop:continuity, main.tex:1925 (Capel_2025) -- bounds the Gibbs-state TRACE distance,")
    println(io, "NOT the free energy; drawn here only as a reference.")
    println(io)
    println(io, "## Headline numbers")
    println(io)
    @printf(io, "- TFIM g=%.2f: eps = %.4f (= 2g/(1+g^2)); ||H-Hhat||_phys = %.4f = h*n EXACTLY; ", G_TFIM, mT.eps, mT.dist)
    @printf(io, "1-Lipschitz ||H-Hhat||/n = h = %.4f (beta-independent).\n", lipT)
    @printf(io, "- near-comm delta=%.2f: eps = %.4f; ||H-Hhat||_phys = %.4f = delta*n; 1-Lipschitz /n = %.4f.\n",
            D_NEAR, mN.eps, mN.dist, lipN)
    @printf(io, "- rounding -> classical Ising EXACTLY: max_pair_commutator(Hhat) = %.1e (TFIM), %.1e (near-comm).\n",
            mT.comm, mN.comm)
    @printf(io, "- f_round cross-checks (INDEPENDENT paths): |dense-ED - C-classical| = %.2e (n=4); ", _xcheck_n4)
    @printf(io, "|dense-ED - O(n) transfer| = %.2e (n=%d).\n", _xcheck_tr, NQ)
    @printf(io, "- TFIM |f_round-f_exact|: peak %.5f at beta=%.2f, saturates to %.5f as beta->inf ", maximum(dfT), betas[argmax(dfT)], dfT[end])
    @printf(io, "(the ground-energy-per-site error, ~ g^2/4 = %.5f). 1-Lipschitz bound %.4f holds at EVERY beta.\n", G_TFIM^2/4, lipT)
    @printf(io, "- Capel reference curve e^{2 beta ||H-Hhat||}-1 (Gibbs-state TRACE distance, NOT the free energy) ")
    @printf(io, "becomes vacuous (>=1) at beta=%.3f and reaches %.3e at beta=100 (TFIM): correct for the trace\n",
            capel_vacuous_beta, capelT[end])
    println(io, "  distance but enormously loose against the free energy. That it sits above |df| here is EMPIRICAL.")
    println(io)
    println(io, "## Sweep table (TFIM g=$(G_TFIM), physical per-site units)")
    println(io)
    println(io, "| beta | |f_round-f_exact| | Capel e^{2b||H-Hhat||}-1 (ref) | 1-Lipschitz ||H-Hhat||/n |")
    println(io, "|------|-------------------|--------------------------------|--------------------------|")
    for bp in (0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0)
        i = argmin(abs.(betas .- bp))
        @printf(io, "| %.1f | %.6f | %.3e | %.4f |\n", betas[i], dfT[i], capelT[i], lipT)
    end
    println(io)
    println(io, "## Regression assertions (all PASS at run time)")
    println(io)
    println(io, "1. max_pair_commutator(Hhat) <= 1e-12 (rounding -> exactly commuting classical Ising).")
    println(io, "2. ||H-Hhat||_phys = h*n (TFIM) / delta*n (near-comm) to 1e-10 (the discarded field).")
    println(io, "3. |f_round - f_exact| <= ||H-Hhat||/n at EVERY beta (the 1-Lipschitz per-site bound).")
    println(io, "4. f_round dense-ED == free_energy_commuting (C classical core, n=4) and == O(n) transfer")
    println(io, @sprintf("   matrix (n=%d) to 1e-9 (independent code paths).", NQ))
    println(io, "5. Capel reference curve e^{2 beta ||H-Hhat||}-1 is vacuous (>1) for")
    println(io, @sprintf("   beta >= %.3f. EMPIRICAL (not a proven free-energy bound): it sits above the actual", capel_vacuous_beta))
    println(io, "   |df| at every sampled beta.")
    println(io)
    println(io, "## Interpretation")
    println(io)
    println(io, "The free-energy error of rounding-to-classical is small, peaks near beta~1, and")
    println(io, "saturates as beta->inf at the ground-energy-per-site error (~g^2/4 for the TFIM). It")
    println(io, "obeys the TIGHT, beta-independent 1-Lipschitz bound ||H-Hhat||/n at every beta (the free")
    println(io, "energy is 1-Lipschitz in op-norm via Weyl + monotonicity; cf. Peierls-Bogoliubov). The")
    println(io, "paper's Capel Gibbs-state trace-distance curve e^{2 beta ||H-Hhat||}-1 is correct for the")
    println(io, "object it bounds (||rho(H)-rho(Hhat)||_1), a DIFFERENT quantity, and is drawn here only as")
    println(io, "a reference: it grows exponentially in beta (1e+208 at beta=100, g=0.3). That it exceeds")
    println(io, "the observed |df| in this regime is empirical/incidental, NOT a proven free-energy bound.")
end
println("WROTE ", abspath(datafile))
