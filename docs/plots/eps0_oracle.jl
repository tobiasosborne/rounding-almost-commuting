# eps0_oracle.jl — figure 2 (the eps=0 oracle collapse, the cleanest ground truth).
#
# The headline bound ‖ĥ_I − h_I‖ <= 216 eps^{1/6} (eq:overall-rounding-term-error,
# main.tex:1619) COLLAPSES to 0 as eps -> 0: on an input that becomes EXACTLY
# commuting (commutator budget cin -> 0) the algorithm has no room — every gap-or-snap
# branch is a no-op (‖B − P_A(B)‖ = ‖[B,A]‖/Δ(A) = 0 when [B,A]=0, thm:pinch,
# main.tex:1221), so the output equals the input to machine ε and commutes exactly
# (eq:exact-commutation, main.tex:1615). The C cross-check is test_round.c's
# test_eps0_oracle ("already-commuting terms must be left ~unchanged", max ‖ĥ−h‖ ~ 1e-16).
#
# DATA SOURCE (honest): a one-parameter family interpolating to the exactly-commuting
# triangle — the diagonal commuting base (built from Z, I, so all pairwise commutators
# are EXACTLY 0) plus an X-basis perturbation of scale s on term (0,1). As s -> 0 the
# input commutator cin -> 0; eps is set to the measured cin (>= cin, the hypothesis),
# and the realized error -> 0. Each point is the LIVE output of round_hamiltonian
# against build/librac.so. The s=0 endpoint (exactly commuting) is the oracle: error
# at machine ε, comm = 0. Log–log; the floor renders sub-machine-ε points. Palette:
# Tokyo-Night-Storm. ONE 720 px PNG into docs/src/assets/.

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

const FX  = ComplexF64[0 1; 1 0]
const FZ  = ComplexF64[1 0; 0 -1]
const FI2 = ComplexF64[1 0; 0 1]

# the commuting diagonal triangle + an X perturbation of scale s on term (0,1).
# At s = 0 every term is diagonal in the computational basis -> ALL pairwise
# commutators EXACTLY 0 (the eps=0 oracle, fixtures.jl commuting_triangle).
function family(s::Real)
    h01 = 0.5 .* kron(FZ, FI2) .+ 0.3 .* kron(FI2, FZ) .+ s .* kron(FX, FI2)
    h12 = 0.4 .* kron(FZ, FI2) .+ 0.2 .* kron(FI2, FZ)
    h02 = 0.25 .* kron(FZ, FI2) .+ 0.35 .* kron(FI2, FZ)
    n01 = opnorm(h01); n01 > 1 && (h01 ./= n01)
    RacHamiltonian(3, [RacTerm(0,1,h01;n=3), RacTerm(1,2,h12;n=3), RacTerm(0,2,h02;n=3)])
end

DISPLAY_FLOOR = 1e-18   # machine-ε / exact-0 points render at this floor on log axes

scales = [0.3, 0.1, 0.03, 0.01, 0.003, 1e-3, 1e-4, 1e-5, 1e-6]
cins  = Float64[]; errs = Float64[]; comms = Float64[]
for s in scales
    H = family(s)
    cin = max_pair_commutator(H)
    eps = max(cin, 1e-15)               # eps >= cin (the hypothesis); strict 0 < eps <= 1
    R = round_hamiltonian(H, eps)
    err = max_term_error(R); comm = max_pair_commutator(R)
    # the oracle invariant: as cin shrinks the error shrinks with it (here err ~ cin),
    # and the output commutes exactly throughout (test_round.c test_eps0_oracle).
    @assert err <= bound(R) + 1e-9 "bound at eps=$eps"
    @assert comm <= 1e-10 "rounded output must commute exactly at s=$s"
    push!(cins, cin); push!(errs, err); push!(comms, comm)
    println("s=$s  cin=$(round(cin,sigdigits=3))  err=$(round(err,sigdigits=4))  comm=$comm")
end

# the s = 0 EXACTLY-commuting oracle endpoint: input commutes exactly, so the
# rounding leaves it unchanged (error at machine ε) and the output commutes exactly.
H0 = family(0.0)
@assert max_pair_commutator(H0) == 0.0 "s=0 family must commute EXACTLY (the oracle)"
R0 = round_hamiltonian(H0, 1e-15)
err0 = max_term_error(R0); comm0 = max_pair_commutator(R0)
@assert err0 <= 1e-9 "eps=0 oracle: already-commuting terms must be left ~unchanged (test_round.c)"
@assert comm0 <= 1e-10 "eps=0 oracle: Hhat must be exactly commuting"
println("s=0 (oracle): cin=0  err=$err0  comm=$comm0")

# display values: floor the machine-ε endpoint so it renders on the log axis.
xdisp = vcat(cins, max(max_pair_commutator(H0), DISPLAY_FLOOR))
ydisp = vcat(max.(errs, DISPLAY_FLOOR), max(err0, DISPLAY_FLOOR))

fig = Figure(size = (720, 460))
ax = Axis(fig[1, 1];
    title = "The ε = 0 oracle: rounding error → 0 as the input becomes exactly commuting  (test_round.c)",
    titlesize = 12,
    xlabel = "input commutator budget  cin = max_{I,J} ‖[h_I, h_J]‖",
    ylabel = "realized error  max_I ‖ĥ_I − h_I‖",
    xscale = log10, yscale = log10)

# a slope-1 reference (faint): the error tracks the commutator budget linearly here.
xref = 10 .^ range(log10(DISPLAY_FLOOR) + 0.5, log10(maximum(cins)) + 0.2; length = 60)
href = lines!(ax, xref, xref; color = ("#565f89", 0.8), linestyle = :dot, linewidth = 1.5)

# the realized errors as the budget shrinks (teal).
hpts = scatterlines!(ax, xdisp[1:end-1], ydisp[1:end-1]; color = "#7dcfff", markersize = 11, linewidth = 2)

# the s = 0 exactly-commuting oracle endpoint (green star at the floor).
hor = scatter!(ax, [xdisp[end]], [ydisp[end]]; color = "#9ece6a", marker = :star5,
               markersize = 18, strokecolor = "#24283b", strokewidth = 1)
text!(ax, xdisp[end], ydisp[end]; text = "exactly commuting (cin=0):\nerror = $(round(err0, sigdigits=2)), comm = 0",
      align = (:left, :bottom), color = "#9ece6a", fontsize = 11, offset = (10, 2))

axislegend(ax,
    [hpts, hor, href],
    ["realized error (round_hamiltonian)",
     "ε = 0 oracle (exactly commuting input)",
     "slope 1 (error tracks cin)"];
    position = :lt, framevisible = true, backgroundcolor = ("#1f2335", 0.85),
    labelcolor = "#c0caf5", patchsize = (20, 14), labelsize = 11)

out = joinpath(@__DIR__, "..", "src", "assets", "eps0_oracle.png")
save(out, fig; px_per_unit = 2)
println("WROTE ", abspath(out))
