# np_containment.jl — figure 3 (the NP-containment gap, corollary:NP-Containment).
#
# The (gamma, eps)-2-ACLH instance lands in NP when the REDUCED relative gap
# gammap = gamma - 432 eps^{1/6} stays above the 1/poly(n) admissibility threshold
# thr (corollary:NP-Containment, main.tex:1898). The constant DOUBLES 216 -> 432
# because BOTH promise thresholds move inward by 216 m eps^{1/6} (paper/FINDINGS §A6;
# the reduction thm:aclh-to-clh-reduction, main.tex:1881). Because 432 eps^{1/6}
# shrinks only as the 1/6-power, gammap drops below thr at a SMALL eps — the figure
# shows the crossover and shades the in-NP region (where a Bravyi-Vyalyi witness
# exists, thm:clh-in-np, main.tex:1186, relied on not reproved).
#
# DATA SOURCE (honest): the exactly-commuting triangle (diagonal in the computational
# basis -> exact commutation) with promise window (a,b) = (0,1), so the relative gap
# gamma = (b-a)/m = 1/3 (KKR form, main.tex:1181), and thr = poly_threshold(3, 2) =
# 1/3^2 = 1/9. Each point is the LIVE in_np / aclh_to_clh output against build/librac.so.
# Log-x (eps), linear-y (gammap). Palette: Tokyo-Night-Storm. ONE 720 px PNG.

using CairoMakie
using RoundingAlmostCommuting
using LinearAlgebra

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

const FZ  = ComplexF64[1 0; 0 -1]
const FI2 = ComplexF64[1 0; 0 1]

# the exactly-commuting triangle (diagonal in Z, I -> all pairwise commutators 0).
function commuting_triangle()
    h01 = 0.5 .* kron(FZ, FI2) .+ 0.3 .* kron(FI2, FZ)
    h12 = 0.4 .* kron(FZ, FI2) .+ 0.2 .* kron(FI2, FZ)
    h02 = 0.25 .* kron(FZ, FI2) .+ 0.35 .* kron(FI2, FZ)
    RacHamiltonian(3, [RacTerm(0,1,h01;n=3), RacTerm(1,2,h12;n=3), RacTerm(0,2,h02;n=3)])
end

Hc = commuting_triangle()
@assert max_pair_commutator(Hc) == 0.0 "the NP-containment fixture must commute exactly"
thr = poly_threshold(3, 2.0)                 # 1/3^2 = 1/9 (rac_npc.h:135)
a, b = 0.0, 1.0
gamma = (b - a) / nterms(Hc)                 # relative gap = 1/3 (main.tex:1181)

epslist = [1e-30, 1e-25, 1e-22, 1e-20, 1e-18, 1e-16, 1e-14, 1e-12, 1e-10, 1e-8, 1e-6]
gammaps = Float64[]; verdicts = Bool[]; margins = Float64[]
for eps in epslist
    v = in_np(Hc, eps, a, b, thr)
    # the verdict is gammap >= thr (corollary:NP-Containment); margin = gammap - thr.
    @assert isapprox(v.gamma, gamma; atol=1e-12) "relative gap mismatch at eps=$eps"
    @assert isapprox(v.gammap, gamma - 432 * eps^(1/6); atol=1e-6) "gammap != gamma - 432 eps^{1/6} at eps=$eps"
    @assert v.in_np == (v.margin >= 0) "verdict must equal (margin >= 0) at eps=$eps"
    @assert v.max_pair_comm <= 1e-10 "reduced Ĥ must commute exactly (the NP witness precondition)"
    push!(gammaps, v.gammap); push!(verdicts, v.in_np); push!(margins, v.margin)
    println("eps=$eps  gammap=$(round(v.gammap,sigdigits=5))  margin=$(round(v.margin,sigdigits=4))  in_np=$(v.in_np)")
end

# the crossover eps where gammap == thr  <=>  432 eps^{1/6} == gamma - thr.
eps_star = ((gamma - thr) / 432)^6
println("crossover eps* (gammap = thr) = ", eps_star, "  (gamma=$gamma, thr=$(round(thr,sigdigits=4)))")
@assert any(verdicts) && !all(verdicts) "the sweep must STRADDLE the in-NP boundary (some true, some false)"

fig = Figure(size = (720, 470))
ax = Axis(fig[1, 1];
    title = "NP containment: reduced gap γ′ = γ − 432 ε^{1/6} vs the 1/poly(n) threshold  (main.tex:1898)",
    titlesize = 11.5,
    xlabel = "ε  (commutator budget)",
    ylabel = "reduced relative gap  γ′ = γ − 432 ε^{1/6}",
    xscale = log10)

ylims!(ax, -0.15, gamma + 0.03)

# shade the in-NP region (gammap >= thr) lightly green across the eps range.
xfill = 10 .^ range(log10(minimum(epslist)) - 0.3, log10(maximum(epslist)) + 0.3; length = 80)
band!(ax, xfill, fill(thr, length(xfill)), fill(gamma + 0.03, length(xfill)); color = ("#9ece6a", 0.10))

# the gammap curve (teal), split by verdict colour at the points.
hcurve = lines!(ax, epslist, gammaps; color = "#7dcfff", linewidth = 2.5)
vcols = [v ? "#9ece6a" : "#f7768e" for v in verdicts]
hpts = scatter!(ax, epslist, gammaps; color = vcols, markersize = 12,
                strokecolor = "#24283b", strokewidth = 1)

# the threshold line thr = 1/poly(n) (dashed) and gamma (dotted).
hthr = hlines!(ax, [thr]; color = "#e0af68", linestyle = :dash, linewidth = 2)
hgam = hlines!(ax, [gamma]; color = ("#565f89", 0.9), linestyle = :dot, linewidth = 1.5)

# the crossover marker.
vlines!(ax, [eps_star]; color = ("#bb9af7", 0.8), linestyle = :dash, linewidth = 1.5)
text!(ax, eps_star, thr; text = "crossover ε* = $(round(eps_star, sigdigits=2))",
      align = (:left, :bottom), color = "#bb9af7", fontsize = 11, offset = (6, 4))

text!(ax, maximum(epslist), thr; text = "thr = 1/n² = $(round(thr, sigdigits=3))",
      align = (:right, :bottom), color = "#e0af68", fontsize = 11, offset = (-2, 3))
text!(ax, minimum(epslist), gamma; text = "γ = (b−a)/m = $(round(gamma, sigdigits=3))",
      align = (:left, :top), color = "#c0caf5", fontsize = 11, offset = (4, -2))

# legend with verdict colour key (poly elements).
in_el  = MarkerElement(color = "#9ece6a", marker = :circle, markersize = 12)
out_el = MarkerElement(color = "#f7768e", marker = :circle, markersize = 12)
axislegend(ax,
    [hcurve, in_el, out_el, hthr],
    ["γ′ = γ − 432 ε^{1/6}", "in NP (γ′ ≥ thr, witness exists)",
     "not in NP (γ′ < thr)", "1/poly(n) threshold"];
    position = :lb, framevisible = true, backgroundcolor = ("#1f2335", 0.85),
    labelcolor = "#c0caf5", patchsize = (18, 14), labelsize = 11)

out = joinpath(@__DIR__, "..", "src", "assets", "np_containment.png")
save(out, fig; px_per_unit = 2)
println("WROTE ", abspath(out))
