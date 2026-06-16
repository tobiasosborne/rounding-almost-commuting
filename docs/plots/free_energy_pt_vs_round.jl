# free_energy_pt_vs_round.jl — EXP/Obj3(b): the free-energy density of the weak-field 1D
# TFIM by THREE methods across all temperatures — exact (dense ED), the high-temperature
# perturbation expansion (HTE, accurate only beta < 0.5), and rounding-to-commuting (the
# free energy of the COMMUTING surrogate Hhat, exactly solvable at ALL beta).
# (epic rac-gf8, bead rac-gf8.11, panel b.)
#
# THE MODEL is the weak-field 1D transverse-field Ising chain H = -J sum ZZ - h sum X
# (eq:ising, main.tex:185), tfim_chain(n, J, h), whole-H rescaled so ||h_I|| <= 1
# (main.tex:1605); realized eps = 2g/(1+g^2) at g = h/J. n=8 (dense ED of the 2^8=256-dim
# lift is cheap). Physical per-site units; physical beta (the rescaled H lives at rescaled
# beta = beta_phys / s, H_resc = s H_phys, so physical f = (1/s) f_resc(beta_phys/s)).
#
# THREE METHODS, THREE INDEPENDENT CODE PATHS (Rule 5/6):
#   f_exact(beta)  dense exact diagonalization of the FULL quantum H (free_energy_density,
#                  ed.jl; LinearAlgebra eigvals on the 2^n lift) -- the ground truth.
#   f_HTE(beta)    the high-temperature (small-beta) cumulant expansion to O(beta),
#                  f_HTE = -(log2)/beta + m1/n - beta kappa2/(2n) (tfim_hte_free_energy,
#                  perturbation.jl), built from LOCAL traces Tr H, Tr H^2 -- NEVER the 2^n
#                  matrix (M4). Accurate only for beta < ~0.5; the dropped term is O(beta^2)
#                  in f so the residual scales ~beta^3, and at LOW temperature f_HTE DIVERGES
#                  (-(log2)/beta -> -inf), the wrong limit.
#   f_round(beta)  the free energy of the COMMUTING rounded surrogate Hhat (the classical
#                  Ising chain -sJ sum ZZ, thm:transforming-hamiltonian main.tex:1601;
#                  mechanical output, FINDINGS A3) -- dense ED of Hhat, cross-checked against
#                  the C classical joint-eigenbasis core (free_energy_commuting,
#                  rac_partition.h:120) and the O(n) transfer matrix (rac_partition.h:152).
#                  Because Hhat commutes EXACTLY, this is an exactly-solvable classical model
#                  at EVERY temperature: f_round has a small, UNIFORMLY BOUNDED error (the
#                  1-Lipschitz bound ||H-Hhat||/n = h holds for all beta, panel a), getting the
#                  CORRECT ground-energy limit (-J -> -1 region) as beta -> inf.
#
# THE POINT (the memo's headline for Obj3b). The HTE and rounding are COMPLEMENTARY
# approximations on opposite temperature regimes: the HTE is essentially exact at high
# temperature (beta < 0.5, where rounding-to-classical has its full ~g^2/4 error) but blows
# up at low temperature; rounding-to-classical is uniformly accurate across ALL beta (small
# bounded error, correct ground-state limit) but never as sharp as the HTE in its window.
# Rounding buys an EXACTLY-SOLVABLE surrogate good at all temperatures; the HTE buys an O(m)
# analytic series good only when beta is small.
#
# REGRESSION ASSERTS (the bound is the spec, Rule 3; asserted at run time, fail-loud):
#   (1) eps = 2g/(1+g^2) to 1e-12; max_pair_commutator(Hhat) <= 1e-12 (rounding -> commuting).
#   (2) f_HTE residual vs f_exact has log-log slope ~3.0 (+/- 0.3) in beta on the small-beta
#       window beta in [0.05, 0.3] (the dropped O(beta^2)-in-f term -> ~beta^3 residual).
#   (3) f_round error |f_round - f_exact| stays BOUNDED (<= the 1-Lipschitz bound h = g) at EVERY
#       beta, including beta -> inf (where the HTE error grows without bound).
#   (4) at large beta the HTE error EXCEEDS the rounding error by orders (>= 100x at beta=10):
#       the HTE diverges, rounding does not (the crossover beta* is reported).
#   (5) f_round (dense ED) == free_energy_commuting (C classical core) and == O(n) transfer
#       matrix to 1e-9 (independent paths; the C dense path is checked at n<=4).
# Palette: Tokyo-Night-Storm (mirror of the sibling docs/plots). ONE 720 px PNG into
# docs/src/assets/, plus a committed results file docs/research/data/obj3_pt_vs_round.md.

using CairoMakie
using RoundingAlmostCommuting
using LinearAlgebra
using Printf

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

const NQ = 8
const J0 = 1.0
const G0 = 0.3                      # field ratio g = h/J; eps = 2g/(1+g^2)

# ---- build the TFIM, round it (physical-units helpers as in panel a) ----
H, s = tfim_chain(NQ, J0, G0*J0; periodic=true, rescale=true)
eps = tfim_chain_epsilon(NQ, J0, G0*J0; periodic=true, rescale=true)
R = round_hamiltonian(H, eps)
Hhat = rounded(R)
dist = opnorm(Matrix(hamiltonian_matrix(H)) .- Matrix(hamiltonian_matrix(Hhat))) / s   # = h*n
lipbound = dist / NQ                                                                    # = h (1-Lipschitz per-site bound)

@assert abs(eps - 2G0/(1+G0^2)) ≤ 1e-12 "eps = $eps != 2g/(1+g^2)"
@assert max_pair_commutator(R) ≤ 1e-12 "Hhat not commuting: $(max_pair_commutator(R))"

f_exact(bp) = free_energy_density(H,    bp / s) / s
f_hte(bp)   = tfim_hte_free_energy(H,   bp / s) / s
f_round(bp) = free_energy_density(Hhat, bp / s) / s

# ---- assert (5): f_round independent-path cross-checks ----
let n4 = 4
    H4, _ = tfim_chain(n4, J0, G0*J0; periodic=false, rescale=true)   # OPEN chain (transfer-shape)
    Hh4 = rounded(round_hamiltonian(H4, tfim_chain_epsilon(n4, J0, G0*J0; periodic=false)))
    fED  = free_energy_density(Hh4, 1.0)
    fCom = free_energy_commuting(Hh4, 1.0) / n4
    @assert abs(fED - fCom) ≤ 1e-9 "free_energy_commuting (C) != dense ED at n=4: $fED vs $fCom"
    Ho, _ = tfim_chain(NQ, J0, G0*J0; periodic=false, rescale=true)
    Hho = rounded(round_hamiltonian(Ho, tfim_chain_epsilon(NQ, J0, G0*J0; periodic=false)))
    fEDo = free_energy_density(Hho, 1.0)
    fTr  = -log(partition_function_transfer(Hho, 1.0)) / (1.0 * NQ)
    @assert abs(fEDo - fTr) ≤ 1e-9 "transfer Z != dense ED at n=$NQ: $fEDo vs $fTr"
    global _xc_n4 = abs(fED - fCom); global _xc_tr = abs(fEDo - fTr)
end

# ============================================================================
# beta sweep
# ============================================================================
betas = exp10.(range(log10(0.03), log10(20.0); length = 50))
fE = f_exact.(betas); fH = f_hte.(betas); fR = f_round.(betas)
errH = abs.(fH .- fE); errR = abs.(fR .- fE)

# assert (3): rounding error stays bounded by the 1-Lipschitz bound h at every beta.
for (i, bp) in enumerate(betas)
    @assert errR[i] ≤ lipbound + 1e-12 "rounding error unbounded at beta=$bp: $(errR[i]) > $lipbound"
end

# assert (2): HTE residual log-log slope ~3 on the small-beta window.
bwin = [0.05, 0.07, 0.1, 0.15, 0.2, 0.3]
hwin = [abs(f_hte(b) - f_exact(b)) for b in bwin]
lg = log.(bwin); lh = log.(hwin); nW = length(bwin)
slope_hte = (nW*sum(lg.*lh) - sum(lg)*sum(lh)) / (nW*sum(lg.^2) - sum(lg)^2)
@assert abs(slope_hte - 3.0) ≤ 0.3 "HTE residual log-log slope = $slope_hte, expected 3.0 +/- 0.3"

# assert (4): at large beta the HTE error dwarfs the rounding error.
errH10 = abs(f_hte(10.0) - f_exact(10.0)); errR10 = abs(f_round(10.0) - f_exact(10.0))
@assert errH10 ≥ 100 * errR10 "HTE error at beta=10 not >= 100x rounding error: $errH10 vs $errR10"
# the crossover beta* where rounding becomes more accurate than the HTE.
ci = findfirst(i -> errR[i] < errH[i], eachindex(betas))
beta_star = ci === nothing ? NaN : betas[ci]

# ---- report (Rule 12) ----
println("=== Obj3b TFIM free energy: exact vs HTE vs round (n=$NQ, g=$G0, eps=$(round(eps;digits=4))) ===")
@printf("HTE residual log-log slope (beta in [0.05,0.3]) = %.4f  (target ~3.0)\n", slope_hte)
@printf("rounding error bounded by 1-Lipschitz h = %.4f at every beta (max errR = %.5f)\n", lipbound, maximum(errR))
@printf("crossover beta* (rounding overtakes HTE) = %.3f\n", beta_star)
@printf("beta=10: HTE error = %.4f, rounding error = %.5f (ratio %.0fx)\n", errH10, errR10, errH10/errR10)
@printf("f_round cross-checks: |ED-C-commuting| (n=4) = %.2e ; |ED-transfer| (n=%d) = %.2e\n", _xc_n4, NQ, _xc_tr)

# ============================================================================
# PLOT: two stacked panels (the three f curves; the two residuals).
# ============================================================================
fig = Figure(size = (720, 760))

axA = Axis(fig[1, 1];
    title = "1D TFIM g=$(G0) (eps=$(round(eps;digits=3))): free energy by exact / HTE / rounding  (eq:ising, main.tex:185)",
    titlesize = 11, xlabel = "inverse temperature  beta", ylabel = "free energy per site  f(beta)/J",
    xscale = log10)
hE = lines!(axA, betas, fE;      color = "#7dcfff", linewidth = 3)
hH = lines!(axA, betas, fH;      color = "#e0af68", linewidth = 2, linestyle = :dashdot)
hR = lines!(axA, betas, fR;      color = "#f7768e", linewidth = 2.5, linestyle = :dash)
ylims!(axA, -3.0, -0.8)
vlines!(axA, [0.5]; color = ("#565f89", 0.8), linewidth = 1, linestyle = :dash)
text!(axA, 0.5, -0.85; text = "HTE window\nbeta < 0.5", align = (:center, :top),
      color = "#565f89", fontsize = 10, offset = (0, -2))
axislegend(axA, [hE, hH, hR],
    ["f_exact (dense ED of full TFIM)",
     "f_HTE = -(log2)/beta + m1/n - beta kappa2/(2n)  (M4, O(m) local traces)",
     "f_round (commuting surrogate, exact at all beta)"];
    position = :rt, framevisible = true, backgroundcolor = ("#1f2335", 0.9),
    labelcolor = "#c0caf5", patchsize = (24, 12), labelsize = 9)

axB = Axis(fig[2, 1];
    title = "Residual vs exact: the HTE is sharp at high T but diverges; rounding is uniformly bounded",
    titlesize = 11, xlabel = "inverse temperature  beta", ylabel = "|f_method - f_exact| / J",
    xscale = log10, yscale = log10)
flr(v) = max.(v, 1e-14)
hBH = scatterlines!(axB, betas, flr(errH); color = "#e0af68", linewidth = 2, markersize = 6)
hBR = scatterlines!(axB, betas, flr(errR); color = "#f7768e", linewidth = 2.5, markersize = 7)
hBp = hlines!(axB, [lipbound]; color = "#9ece6a", linewidth = 2, linestyle = :dot)
isnan(beta_star) || vlines!(axB, [beta_star]; color = ("#bb9af7", 0.9), linewidth = 1.5, linestyle = :dash)
text!(axB, 0.06, 5e-4; text = @sprintf("HTE residual ~ beta^3\nslope = %.2f", slope_hte),
      align = (:left, :top), color = "#e0af68", fontsize = 10)
isnan(beta_star) || text!(axB, beta_star, 2e-3; text = @sprintf("crossover\nbeta* = %.2f", beta_star),
      align = (:left, :bottom), color = "#bb9af7", fontsize = 10, offset = (3, 0))
text!(axB, 0.06, lipbound; text = @sprintf("1-Lipschitz bound h = %.2f", lipbound),
      align = (:left, :bottom), color = "#9ece6a", fontsize = 10, offset = (0, 2))
axislegend(axB, [hBH, hBR, hBp],
    ["|f_HTE - f_exact|  (-> inf as beta grows)",
     "|f_round - f_exact|  (bounded at all beta)",
     "1-Lipschitz ||H-Hhat||/n = h  (Weyl; cf. Peierls-Bogoliubov)"];
    position = :lt, framevisible = true, backgroundcolor = ("#1f2335", 0.9),
    labelcolor = "#c0caf5", patchsize = (24, 12), labelsize = 9)

out = joinpath(@__DIR__, "..", "src", "assets", "free_energy_pt_vs_round.png")
save(out, fig; px_per_unit = 2)
println("WROTE ", abspath(out))

# ============================================================================
# committed machine-readable results file (the memo cites these numbers).
# ============================================================================
datadir = joinpath(@__DIR__, "..", "research", "data")
mkpath(datadir)
datafile = joinpath(datadir, "obj3_pt_vs_round.md")
open(datafile, "w") do io
    println(io, "# Obj3(b) — TFIM free energy: exact vs high-temperature expansion vs rounding")
    println(io)
    println(io, "Generated by `docs/plots/free_energy_pt_vs_round.jl` (bead rac-gf8.11, panel b).")
    println(io, "Model: 1D TFIM g=$G0, n=$NQ, J=$J0 (eq:ising, main.tex:185), whole-H rescaled.")
    println(io, "Rounding: thm:transforming-hamiltonian, main.tex:1601 (mechanical output,")
    println(io, "FINDINGS A3). HTE: O(beta) cumulant expansion from local traces (M4,")
    println(io, "perturbation.jl). Exact / f_round: dense ED (ed.jl) + C classical core")
    println(io, "(free_energy_commuting, rac_partition.h:120) + O(n) transfer (rac_partition.h:152).")
    println(io)
    println(io, "## Headline numbers")
    println(io)
    @printf(io, "- eps = %.4f (= 2g/(1+g^2)); ||H-Hhat||/n = 1-Lipschitz bound h = %.4f.\n", eps, lipbound)
    @printf(io, "- HTE residual log-log slope (beta in [0.05,0.3]) = %.4f (~ beta^3, the dropped O(beta^2)-in-f term).\n", slope_hte)
    @printf(io, "- rounding error UNIFORMLY BOUNDED: max |f_round-f_exact| = %.5f over the sweep, <= 1-Lipschitz h = %.4f.\n", maximum(errR), lipbound)
    @printf(io, "- crossover beta* (rounding becomes more accurate than HTE) = %.3f.\n", beta_star)
    @printf(io, "- at beta=10: HTE error = %.4f, rounding error = %.5f (HTE worse by %.0fx; the HTE -> -inf).\n", errH10, errR10, errH10/errR10)
    @printf(io, "- f_round cross-checks (INDEPENDENT paths): |dense-ED - C-classical| = %.2e (n=4); |dense-ED - O(n) transfer| = %.2e (n=%d).\n",
            _xc_n4, _xc_tr, NQ)
    println(io)
    println(io, "Note: the HTE residual slope above is fit on a DEDICATED window")
    println(io, "{0.05, 0.07, 0.1, 0.15, 0.2, 0.3} (not the table rows below), and the beta=10")
    println(io, "HTE/rounding error figures are evaluated at EXACTLY beta=10.0 (not the nearest")
    println(io, "grid row, beta=10.30).")
    println(io)
    println(io, "## Sweep table (physical per-site units, J=1)")
    println(io)
    println(io, "| beta | f_exact | f_HTE | f_round | |f_HTE-f_exact| | |f_round-f_exact| |")
    println(io, "|------|---------|-------|---------|-----------------|-------------------|")
    for bp in (0.05, 0.1, 0.2, 0.3, 0.5, 0.8, 1.0, 2.0, 5.0, 10.0)
        i = argmin(abs.(betas .- bp))
        @printf(io, "| %.2f | %.5f | %.5f | %.5f | %.3e | %.3e |\n",
                betas[i], fE[i], fH[i], fR[i], errH[i], errR[i])
    end
    println(io)
    println(io, "## Regression assertions (all PASS at run time)")
    println(io)
    println(io, "1. eps = 2g/(1+g^2) to 1e-12; max_pair_commutator(Hhat) <= 1e-12.")
    println(io, @sprintf("2. HTE residual log-log slope = %.4f in [3.0-0.3, 3.0+0.3] (the ~beta^3 high-T residual).", slope_hte))
    println(io, @sprintf("3. |f_round - f_exact| <= 1-Lipschitz h = %.4f at EVERY beta (uniformly bounded; max = %.5f).", lipbound, maximum(errR)))
    println(io, @sprintf("4. at beta=10 the HTE error (%.4f) >= 100x the rounding error (%.5f).", errH10, errR10))
    println(io, @sprintf("5. f_round dense-ED == C classical core (n=4) and == O(n) transfer (n=%d) to 1e-9.", NQ))
    println(io)
    println(io, "## Interpretation")
    println(io)
    println(io, "The high-temperature expansion and rounding-to-commuting are COMPLEMENTARY")
    println(io, "approximations on opposite temperature regimes. The HTE is essentially exact at high")
    println(io, "temperature (beta < 0.5; residual ~ beta^3) but diverges at low temperature (the")
    println(io, "-(log2)/beta term -> -inf, the wrong ground-state limit). Rounding-to-classical gives")
    println(io, "an EXACTLY-SOLVABLE surrogate that is uniformly accurate across ALL temperatures (small")
    println(io, "bounded error, correct beta->inf limit) but is never as sharp as the HTE inside its")
    println(io, "window. Rounding buys all-temperature solvability; the HTE buys an O(m) analytic series")
    println(io, "good only for small beta.")
end
println("WROTE ", abspath(datafile))
