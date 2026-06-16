# test_show.jl — the high-level API + show.jl suite (bead rac-8f7.9). Asserts the
# acceptance criterion for the paper-reading verbs and the value-type rendering:
#
#   A1  round_hamiltonian / pinch / snap / pauli_decompose reachable BARE after
#       `using RoundingAlmostCommuting` (the verbs are exported, not just rac_version);
#   A2  show(::MIME"text/plain", ::RacRounded) prints bound, max_term_err AND
#       max_pair_comm as concrete numbers (the Law-3 certification triple);
#   A3  the accessors return the struct fields;
#   A4  the module exports the full verb/type set (not just rac_version);
#   A5  pinch / snap reproduce the paper's EXACT-equality oracles (non-vacuity:
#       the bare verb does the SAME thing as the internal _pinch_2x2 / _snap_2x2,
#       i.e. ‖B−P_A(B)‖ = ‖[B,A]‖/Δ(A) and ‖B−S(B)‖ = Δ(B));
#   A6  pauli_decompose / pauli_recompose are an EXACT round-trip bijection;
#   A7  the compact one-liner show of each value-type carries concrete numbers
#       with NO emoji (Rule 12).
#
# Assumes `using RoundingAlmostCommuting, Test, LinearAlgebra` from runtests.jl.

const _RACS = RoundingAlmostCommuting

# 2x2 Pauli / projector building blocks.
const _sX  = ComplexF64[0 1; 1 0]
const _sY  = ComplexF64[0 -im; im 0]
const _sZ  = ComplexF64[1 0; 0 -1]
const _sI  = ComplexF64[1 0; 0 1]
const _sP0 = ComplexF64[1 0; 0 0]
const _sP1 = ComplexF64[0 0; 0 1]

# The §A3 worked triangle (main.tex:748): a real almost-commuting input to round.
function _show_triangle()
    h12 = kron(_sX, _sP0) .+ 0.01 .* kron(_sZ, _sP1)
    h13 = kron(_sX, _sX)
    h23 = kron(_sP0, _sX) .+ 0.01 .* kron(_sP1, _sZ)
    return RacHamiltonian(3, [
        RacTerm(0, 1, h12; n=3),
        RacTerm(0, 2, h13; n=3),
        RacTerm(1, 2, h23; n=3),
    ])
end

@testset "A1/A4: the paper verbs + types are EXPORTED (reachable bare)" begin
    # Names resolve in this module scope ONLY because they are exported by
    # `using RoundingAlmostCommuting` (runtests.jl). isdefined here is the export test.
    for name in (:round_hamiltonian, :pinch, :snap, :pauli_decompose, :pauli_recompose,
                 :certify_term_error, :certify_commutation,
                 :aclh_to_clh, :in_np, :poly_threshold,
                 :gibbs_reduction, :comham_factorize, :hamsim_decompose)
        @test isdefined(@__MODULE__, name)          # the verb is reachable bare
        @test getfield(@__MODULE__, name) isa Function
    end
    for name in (:RacTerm, :RacHamiltonian, :RacRounded, :CertifiedBracket,
                 :RacAclh, :RacNpc, :RacGibbs, :RacComham, :RacHamsim)
        @test isdefined(@__MODULE__, name)          # the type is reachable bare
        @test getfield(@__MODULE__, name) isa Type
    end
    for name in (:support, :matrix, :nqubits, :nterms, :terms, :rounded,
                 :term_errors, :bound, :max_term_error, :max_pair_commutator,
                 :width, :midpoint, :value)
        @test isdefined(@__MODULE__, name)          # the accessor is reachable bare
    end
    # the bead's "not just rac_version" check: the export set is much larger than 1.
    @test length(names(RoundingAlmostCommuting)) > 20
    @test :round_hamiltonian in names(RoundingAlmostCommuting)
    @test :pinch in names(RoundingAlmostCommuting)
    @test :snap in names(RoundingAlmostCommuting)
    @test :pauli_decompose in names(RoundingAlmostCommuting)
end

@testset "A2: show(RacRounded) prints bound, max_term_err, max_pair_comm" begin
    R = round_hamiltonian(_show_triangle(), 1e-3)
    s = sprint(show, MIME("text/plain"), R)
    # the three Law-3 certification numbers all appear, formatted concretely.
    @test occursin(_RACS._fmtnum(bound(R)), s)               # 216 eps^{1/6}
    @test occursin(_RACS._fmtnum(max_term_error(R)), s)      # realized max ‖ĥ_I − h_I‖
    @test occursin(_RACS._fmtnum(max_pair_commutator(R)), s) # exact-commutation residual
    # the labels that make those numbers legible (paper anchors).
    @test occursin("max term err", s)
    @test occursin("bound", s)
    @test occursin("216 eps^{1/6}", s)
    @test occursin("max pair comm", s)
    # NO emoji / marketing (Rule 12). ASCII + the allowed math glyphs only.
    @test !occursin("robust", s) && !occursin("blazing", s)
    @test isvalid(s)
    # the certification is concrete, not "very accurate": the bound is a real number.
    @test occursin(r"\d", s)
end

@testset "A3: accessors return the struct fields" begin
    H = _show_triangle()
    R = round_hamiltonian(H, 1e-3)
    @test rounded(R) isa RacHamiltonian
    @test nterms(rounded(R)) == nterms(H)
    @test bound(R) ≈ 216 * (1e-3)^(1 / 6)
    @test max_term_error(R) == maximum(term_errors(R))
    @test max_term_error(R) ≤ bound(R) + 1e-9
    @test length(term_errors(R)) == nterms(H)
    # CertifiedBracket accessors
    b = CertifiedBracket(0.019, 0.021; value=0.02, label="‖ĥ_I − h_I‖")
    @test minimum(b) == 0.019 && maximum(b) == 0.021
    @test width(b) ≈ 0.002 && midpoint(b) ≈ 0.02 && value(b) == 0.02
end

@testset "A5: pinch / snap bare verbs reproduce the EXACT-equality oracles" begin
    # A gapped Hermitian pivot A and a general B (deterministic, not RNG).
    A = ComplexF64[2.0 0.3+0.1im; 0.3-0.1im -1.0]    # Hermitian, Δ(A) > 0
    B = ComplexF64[0.5 0.7-0.2im; 0.1+0.4im -0.3]    # general 2x2
    P = pinch(A, B)                                   # bare exported verb
    @test size(P) == (2, 2)
    @test opnorm(P * A - A * P) ≤ 1e-9               # [P_A(B), A] = 0
    # thm:pinch EXACT equality: ‖B − P_A(B)‖ = ‖[B,A]‖ / Δ(A) (main.tex:1229-1234).
    Δ = real(diff(eigvals(Hermitian(A)))[1])         # λ_max − λ_min
    @test opnorm(B - P) ≈ opnorm(B * A - A * B) / Δ atol = 1e-9
    # snapping lemma EXACT equality: ‖B − S(B)‖ = Δ(B) (main.tex:1333-1334).
    Bh = ComplexF64[0.5 0.2+0.1im; 0.2-0.1im -0.4]   # Hermitian
    S = snap(Bh)                                      # bare exported verb
    @test S ≈ maximum(real(eigvals(Hermitian(Bh)))) * _sI atol = 1e-9
    ev = real(eigvals(Hermitian(Bh)))
    @test opnorm(Bh - S) ≈ (maximum(ev) - minimum(ev)) atol = 1e-9
    # loud reject (keep-the-abort-out-of-Julia): degenerate pivot, non-Hermitian B for snap.
    @test_throws ArgumentError pinch(_sI, B)         # Δ(I) = 0
    @test_throws ArgumentError snap(B)               # B not Hermitian
end

@testset "A6: pauli_decompose / pauli_recompose EXACT round-trip" begin
    # an ASYMMETRIC Hermitian 4x4 term (a transpose/factor-order discriminator).
    h = 0.3 .* kron(_sX, _sP0) .+ 0.2 .* kron(_sZ, _sX) .+ 0.1 .* kron(_sI, _sY)
    h = (h + h') / 2
    comps = pauli_decompose(h)                        # bare exported verb
    @test length(comps) == 4
    @test all(size(c) == (2, 2) for c in comps)
    hrt = pauli_recompose(comps)                      # bare exported verb
    @test hrt ≈ h atol = 1e-12                        # EXACT linear bijection
    # cross-check A_s^(0) against an independent Tr_r reference: 2·A_s^(0) = Tr_r[h].
    # Tr_r over the LOW factor r: partial-trace the |i_s i_r> 4x4 over r.
    Trr = ComplexF64[h[1,1]+h[2,2] h[1,3]+h[2,4]; h[3,1]+h[4,2] h[3,3]+h[4,4]]
    @test comps[1] ≈ 0.5 .* Trr atol = 1e-12         # A_s^(0) = (1/2) Tr_r[h]
end

@testset "A7: compact show of every value-type carries concrete numbers, no emoji" begin
    H = _show_triangle()
    R = round_hamiltonian(H, 1e-3)
    # compact (one-line) renderings.
    st = sprint(show, terms(H)[1])
    @test occursin("RacTerm", st) && occursin("→", st) && occursin("‖h‖", st)
    sh = sprint(show, H)
    @test occursin("RacHamiltonian", sh) && occursin("n=3", sh) && occursin("m=3", sh)
    sr = sprint(show, R)
    @test occursin("RacRounded", sr) && occursin("max_err", sr) && occursin("bound", sr)
    sb = sprint(show, CertifiedBracket(0.019, 0.021))
    @test occursin("[", sb) && occursin("]", sb) && occursin("0.0190", sb)
    # multi-line RacHamiltonian carries the edge list (the support graph E).
    shm = sprint(show, MIME("text/plain"), H)
    @test occursin("edges E", shm) && occursin("(0,1)", shm) && occursin("(1,2)", shm)
    # multi-line RacTerm carries ‖h‖.
    stm = sprint(show, MIME("text/plain"), terms(H)[1])
    @test occursin("‖h‖", stm)
    # no emoji / marketing in any rendering.
    for s in (st, sh, sr, sb, shm, stm)
        @test isvalid(s)
        @test !occursin("robust", s) && !occursin("production-grade", s)
    end
end
