# term_error_bound.jl — figure 1 (the headline bound certificate).
#
# The realized per-term rounding error max_I ‖ĥ_I − h_I‖ of round_hamiltonian sits
# UNDER the paper's envelope 216 eps^{1/6} (eq:overall-rounding-term-error,
# main.tex:1619) for every eps in the sweep, and the empirical ratio
# err/(216 eps^{1/6}) is <= 1 — the SAME invariant the C test asserts (test_round.c:22
# "empirical max ratio (err / 216 eps^{1/6}) <= 1"). The rounded output commutes
# EXACTLY (max_pair_commutator ~ 1e-17, eq:exact-commutation, main.tex:1615).
#
# DATA SOURCE (honest): the test-suite fixture ac_triangle (a paper-faithful
# eps-almost-commuting 3-qubit triangle: an exactly-commuting diagonal base in the
# computational basis plus an X-basis perturbation on term (0,1), the perturbation
# RESCALED by the measure-and-rescale loop until the MEASURED max pairwise commutator
# is <= eps — the same discipline as the C build_random_H, test_round.c:262). Each
# point is the LIVE output of round_hamiltonian against build/librac.so. The worked
# triangle of main.tex:748 (h_12 = X⊗|0><0| + (1/100) Z⊗|1><1|, …) is plotted as a
# named anchor at its own commutator budget. Palette: Tokyo-Night-Storm (mirror of
# the sibling docs/plots). Log–log axes. ONE 720 px PNG into docs/src/assets/.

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

# ---- 2x2 building blocks (the sigma^(a) basis, main.tex:1078) ----
const FX  = ComplexF64[0 1; 1 0]
const FZ  = ComplexF64[1 0; 0 -1]
const FI2 = ComplexF64[1 0; 0 1]
const FP0 = ComplexF64[1 0; 0 0]
const FP1 = ComplexF64[0 0; 0 1]

# eps-almost-commuting triangle (inlined from test/fixtures.jl, then RESCALED so the
# measured commutator is genuinely <= eps — the hypothesis of thm:transforming-
# hamiltonian, main.tex:1605). Returns (H, measured cin <= eps).
function ac_triangle(eps::Real)
    base01 = 0.5 .* kron(FZ, FI2) .+ 0.3 .* kron(FI2, FZ)
    h12 = 0.4 .* kron(FZ, FI2) .+ 0.2 .* kron(FI2, FZ)
    h02 = 0.25 .* kron(FZ, FI2) .+ 0.35 .* kron(FI2, FZ)
    pert = kron(FX, FI2)
    s = sqrt(eps)
    local H, c
    for _ in 1:60
        h01 = base01 .+ s .* pert
        n01 = opnorm(h01); n01 > 1 && (h01 ./= n01)
        H = RacHamiltonian(3, [RacTerm(0,1,h01;n=3), RacTerm(1,2,h12;n=3), RacTerm(0,2,h02;n=3)])
        c = max_pair_commutator(H)
        c <= eps && return H, c
        s *= (eps / c) * 0.9
    end
    return H, c
end

# the worked triangle of main.tex:826-830 (the deterministic crown fixture).
function worked_triangle()
    h12 = kron(FX, FP0) .+ 0.01 .* kron(FZ, FP1)
    h13 = kron(FX, FX)
    h23 = kron(FP0, FX) .+ 0.01 .* kron(FP1, FZ)
    RacHamiltonian(3, [RacTerm(0,1,h12;n=3), RacTerm(0,2,h13;n=3), RacTerm(1,2,h23;n=3)])
end

# ---- collect the sweep ----
epslist = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
errs   = Float64[]; bounds = Float64[]; ratios = Float64[]; comms = Float64[]
for eps in epslist
    H, c = ac_triangle(eps)
    @assert c <= eps + 1e-12 "construction: input must satisfy ‖[h_I,h_J]‖ <= eps (Rule 4)"
    R = round_hamiltonian(H, eps)
    err = max_term_error(R); bnd = bound(R)
    # the test_round.c:22 invariant: empirical ratio err/(216 eps^{1/6}) <= 1.
    @assert err <= bnd + 1e-9 "bound VIOLATED at eps=$eps: err=$err > 216 eps^{1/6}=$bnd"
    @assert max_pair_commutator(R) <= 1e-10 "rounded output must commute exactly at eps=$eps"
    push!(errs, err); push!(bounds, bnd); push!(ratios, err/bnd); push!(comms, max_pair_commutator(R))
    println("eps=$eps  cin=$(round(c,sigdigits=3))  err=$(round(err,sigdigits=4))  bound=$(round(bnd,sigdigits=4))  ratio=$(round(err/bnd,sigdigits=4))  comm=$(max_pair_commutator(R))")
end
max_ratio = maximum(ratios)
@assert max_ratio <= 1.0 "empirical max ratio err/(216 eps^{1/6}) = $max_ratio > 1 (test_round.c:22)"

# the worked-triangle anchor (its own commutator budget; round at that eps).
Hw = worked_triangle(); cw = max_pair_commutator(Hw)
epsw = max(cw, 1e-6)
Rw = round_hamiltonian(Hw, epsw)
errw = max_term_error(Rw); bndw = bound(Rw)
println("worked triangle: cin=$(round(cw,sigdigits=3))  eps=$(round(epsw,sigdigits=3))  err=$(round(errw,sigdigits=4))  ratio=$(round(errw/bndw,sigdigits=4))")

# ---- plot ----
fig = Figure(size = (720, 460))
ax = Axis(fig[1, 1];
    title = "Per-term rounding error vs the 216 ε^{1/6} envelope  (test_round.c, eq:overall-rounding-term-error)",
    titlesize = 12.5,
    xlabel = "ε  (commutator budget ‖[h_I, h_J]‖ ≤ ε)",
    ylabel = "operator-norm error",
    xscale = log10, yscale = log10)

# the 216 eps^{1/6} envelope (dashed red), the certified ceiling.
xenv = 10 .^ range(log10(minimum(epslist)) - 0.2, log10(maximum(epslist)) + 0.2; length = 60)
henv = lines!(ax, xenv, 216 .* xenv .^ (1/6); color = "#f7768e", linestyle = :dash, linewidth = 2.5)

# the realized per-term errors (teal scatter+line).
herr = scatterlines!(ax, epslist, errs; color = "#7dcfff", markersize = 12, linewidth = 2)

# the worked-triangle anchor (gold diamond).
hw = scatter!(ax, [epsw], [errw]; color = "#e0af68", marker = :diamond, markersize = 16,
              strokecolor = "#24283b", strokewidth = 1)
text!(ax, epsw, errw; text = "worked triangle\n(main.tex:748)",
      align = (:left, :top), color = "#e0af68", fontsize = 11, offset = (8, -2))

# annotate the max empirical ratio (the headline number), placed in the empty
# lower-right band so it clears the top-left legend.
text!(ax, maximum(epslist), minimum(errs);
      text = "max empirical ratio\nerr / 216ε^{1/6} = $(round(max_ratio, sigdigits=3))  (≤ 1)",
      align = (:right, :bottom), color = "#9ece6a", fontsize = 12, offset = (-4, 6))

axislegend(ax,
    [henv, herr, hw],
    ["216 ε^{1/6} envelope (eq:overall-rounding-term-error)",
     "realized max_I ‖ĥ_I − h_I‖ (round_hamiltonian)",
     "worked triangle (main.tex:748)"];
    position = :lt, framevisible = true, backgroundcolor = ("#1f2335", 0.85),
    labelcolor = "#c0caf5", patchsize = (20, 14), labelsize = 11)

out = joinpath(@__DIR__, "..", "src", "assets", "term_error_bound.png")
save(out, fig; px_per_unit = 2)
println("WROTE ", abspath(out))
