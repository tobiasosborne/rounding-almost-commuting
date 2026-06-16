# ccall_round.jl — the low-level @ccall wrapper over the HEADLINE rounding driver
# rac_round_hamiltonian_d (rac_round.h:132, thm:transforming-hamiltonian
# main.tex:1601), its buffer-freeing companion rac_rounded_clear (rac_round.h:136),
# and the post-rounding commutation oracle rac_round_max_pair_comm_d
# (rac_round.h:143). Split from marshal.jl/api.jl to keep each file under the
# 200-LOC house limit (Rule 10). INTERNAL (underscore-prefixed, NOT exported); the
# public verb round_hamiltonian (api.jl) is built on top. bead rac-8f7.6.
#
# WHY STRUCT MIRRORS (NOT parallel flat arrays). Unlike the sibling AIC C ABI,
# whose shims take only flat (re,im) pointer arrays, the rac rounding driver
# consumes/produces NESTED C STRUCTS BY POINTER:
#     rac_round_hamiltonian_d(rac_rounded_t *out, const rac_hamiltonian_t *H, double eps)
# So we mirror the three C structs as isbits Julia structs whose byte layout
# matches the C records EXACTLY (verified by a gcc offsetof probe, recorded below),
# and pass `Ptr` to them. The mirror is the single source of truth for the struct
# ABI — a layout drift fails the test_round.jl size assertions, not silently at run.
#
# C STRUCT LAYOUT (gcc x86-64, verified 2026-06-15; rac_round.h:95-117):
#   rac_term_t       size=264  off s=0, r=4, h=8     {int s,r; double _Complex h[16]}
#   rac_hamiltonian_t size=16  off n=0, m=4, terms=8 {int n,m; rac_term_t *terms}
#   rac_rounded_t    size=48   off Hhat=0, term_err=16, bound=24,
#                                  max_term_err=32, max_pair_comm=40
#   (double _Complex = 16 bytes; ComplexF64 has the identical (re,im) bit layout.)
# Julia's default struct layout (8-byte alignment for the Ptr/double/NTuple
# fields) reproduces these offsets; Base.{sizeof,fieldoffset} are ASSERTED against
# the C numbers in test_round.jl, so a Julia/C ABI divergence fails loud.
#
# GC DISCIPLINE (Rule 4, the leak/dangle traps).
#  * INPUT: the term array (a Vector{_CTerm}) and the _CHam wrapper are kept alive
#    across the ccall by GC.@preserve; the wrapper holds a raw Ptr into the term
#    Vector, so the Vector MUST outlive the call (preserved alongside).
#  * OUTPUT: the driver malloc's out.Hhat.terms and out.term_err with C malloc. We
#    unmarshal them into native Julia (RacRounded) and then ALWAYS call
#    rac_rounded_clear to free the C buffers — in a try/finally so an unmarshal
#    error still frees (no leak). After clear the C pointers are dangling; we never
#    touch them again (the RacRounded is a deep copy).

# ----- isbits mirrors of the three C structs (rac_round.h:95-117) -----

# rac_term_t = {int s, r; double _Complex h[16]} (rac_round.h:95-98). h is the 4x4
# row-major term as a flat NTuple{16,ComplexF64} (the [A00,A01,A10,...] layout,
# rac.h:23-24). isbits so a Vector{_CTerm} is one contiguous C-compatible block.
struct _CTerm
    s::Cint
    r::Cint
    h::NTuple{16,ComplexF64}
end

# rac_hamiltonian_t = {int n, m; rac_term_t *terms} (rac_round.h:100-106). `terms`
# is a raw Ptr into a Julia-owned Vector{_CTerm} kept alive by GC.@preserve.
struct _CHam
    n::Cint
    m::Cint
    terms::Ptr{_CTerm}
end

# rac_rounded_t = {rac_hamiltonian_t Hhat; double *term_err; double bound;
# double max_term_err; double max_pair_comm} (rac_round.h:108-117). The driver
# fills this; Hhat.terms and term_err are C-malloc'd (freed by rac_rounded_clear).
struct _CRounded
    Hhat::_CHam
    term_err::Ptr{Cdouble}
    bound::Cdouble
    max_term_err::Cdouble
    max_pair_comm::Cdouble
end

# Zero-initialized C structs. `Ref{T}()` for an isbits T allocates UNINITIALIZED
# memory; rac_rounded_clear / rac_hamsim_clear (rac_round.h:136) free their pointer
# fields UNCONDITIONALLY, relying on "safe on a zeroed out" — valid malloc result
# OR NULL. Passing a zeroed Ref makes the finally-clause free()s provably safe even
# if a future C path returns before fully writing the out-pointer fields, instead of
# depending on the driver always fully populating `out`. (Today the driver either
# SIGABRTs on a precondition or returns fully populated, so this is hardening, not a
# live bug.)
_zero_cham() = _CHam(Cint(0), Cint(0), Ptr{_CTerm}(C_NULL))
_zero_crounded() = _CRounded(_zero_cham(), Ptr{Cdouble}(C_NULL), 0.0, 0.0, 0.0)

# ----- RacHamiltonian -> Vector{_CTerm} (the contiguous C term array) -----

# Build the contiguous Vector{_CTerm} mirroring rac_hamiltonian_t.terms from a
# RacHamiltonian. Each term's 4x4 matrix is flattened row-major (_flatten_4x4) into
# the NTuple{16}. The Vector is C-layout-contiguous (isbits element); a raw Ptr to
# it is the rac_term_t* the driver reads.
function _hamiltonian_cterms(H::RacHamiltonian)
    m = nterms(H)
    ct = Vector{_CTerm}(undef, m)
    for (k, t) in enumerate(terms(H))
        flat = _flatten_4x4(matrix(t))           # 4x4 -> row-major length-16
        ct[k] = _CTerm(Cint(t.s), Cint(t.r), NTuple{16,ComplexF64}(flat))
    end
    return ct
end

# The eps-SCALED return-path norm tolerance (eq:overall-rounding-term-error,
# main.tex:1619). The rounding theorem bounds the per-term rounding error by
#     ||hat_h_I - h_I|| <= 216 eps^{1/6},
# so a rounded output is norm-bounded by the triangle inequality
#     ||hat_h_I|| <= ||h_I|| + ||hat_h_I - h_I|| <= 1 + 216 eps^{1/6}
# (the input hypothesis ||h_I|| <= 1, main.tex:1605). RacTerm's nrm_atol is the
# tolerance ABOVE 1 (the check is ||h|| <= 1 + nrm_atol, types.jl:85), so the
# principled return-path value is exactly 216 eps^{1/6}. This admits EVERY valid
# rounded/Delta output (the C library rac_round.c:46 asserts ||h|| <= 1 on INPUTS
# only; snapping to lambda_max*I plus the global pinch reconstruction legitimately
# gives ||hat_h_I|| ~ 1.1 at eps = 1e-2 on generic terms) while still REJECTING a
# genuinely garbage output (e.g. a norm-50 term) at small eps — unlike the old flat
# 216.0, which accepted anything up to ||h|| = 217 regardless of eps.
_rounding_nrm_atol(eps::Real)::Float64 = 216.0 * eps^(1 / 6)

# Inverse: a C term array (already copied into a Vector{_CTerm}) -> RacHamiltonian.
# Each NTuple{16} is unflattened back to a 4x4 ComplexF64 matrix. `n` is the qubit
# count (the driver preserves it from the input). The rounded terms are validated by
# RacTerm's constructor (Hermiticity at the TIGHT atol) but with the eps-SCALED norm
# tolerance nrm_atol = 216 eps^{1/6} (see _rounding_nrm_atol above): this unmarshals C
# OUTPUTS (rounded Hhat / reduction Delta / hamsim Delta), which are NOT
# hypothesis-constrained in norm but ARE bounded by 1 + 216 eps^{1/6}. `eps` MUST be
# threaded from the driver call so the ceiling tracks the input commutator budget.
function _cterms_hamiltonian(ct::Vector{_CTerm}, n::Int; eps::Real)
    nrm_atol = _rounding_nrm_atol(eps)
    rt = Vector{RacTerm}(undef, length(ct))
    for (k, c) in enumerate(ct)
        h = _unflatten_4x4(collect(c.h))
        rt[k] = RacTerm(Int(c.s), Int(c.r), h; n=n, nrm_atol=nrm_atol)
    end
    return RacHamiltonian(n, rt)
end

# ----- _round_hamiltonian: the driver wrapper (rac_round.h:132) -----

# _round_hamiltonian(H::RacHamiltonian, eps::Float64) -> RacRounded
#   Marshals H into a rac_hamiltonian_t, calls rac_round_hamiltonian_d, unmarshals
# rac_rounded_t into a native RacRounded (deep copy), then frees the C buffers via
# rac_rounded_clear. The C driver ASSERTS 0 < eps <= 1, each term Hermitian /
# ||h|| <= 1, 0 <= s < r < n, and the paper inequalities (a violated hypothesis is
# a C abort that KILLS Julia); the public verb round_hamiltonian (api.jl) PRE-checks
# eps and the term invariants in Julia first (mirror of AIC basin.jl's
# keep-the-abort-out-of-Julia discipline), so this internal wrapper assumes them.
function _round_hamiltonian(H::RacHamiltonian, eps::Float64)::RacRounded
    n = nqubits(H)
    m = nterms(H)
    ct = _hamiltonian_cterms(H)                  # Julia-owned contiguous C terms
    out_ref = Ref(_zero_crounded())             # zeroed so clear() is safe on any return path
    rounded = GC.@preserve ct begin
        ham = _CHam(Cint(n), Cint(m), pointer(ct))
        ham_ref = Ref(ham)
        GC.@preserve ham_ref begin
            ccall(_SYM_ROUND_HAMILTONIAN_D[], Cdouble,
                  (Ptr{_CRounded}, Ptr{_CHam}, Cdouble),
                  out_ref, ham_ref, eps)
        end
        # Unmarshal the C return into native Julia, then ALWAYS free the C buffers.
        r = out_ref[]                            # _CRounded by value (pointers still C-owned)
        try
            mhat = Int(r.Hhat.m)
            mhat == m || error("rac_round_hamiltonian_d: out.Hhat.m=$mhat != input m=$m")
            # Copy the C-malloc'd term array (rac_term_t[mhat]) into a Julia Vector.
            cterms = unsafe_wrap(Array, r.Hhat.terms, mhat; own=false)
            Hhat = _cterms_hamiltonian(Vector{_CTerm}(cterms), Int(r.Hhat.n); eps=eps)
            # Copy the C-malloc'd per-term errors (double[mhat]).
            te = copy(unsafe_wrap(Array, r.term_err, mhat; own=false))
            RacRounded(Hhat, te, Float64(r.bound), Float64(r.max_term_err),
                       Float64(r.max_pair_comm))
        finally
            # Free out.Hhat.terms and out.term_err (rac_round.h:136). Safe on a
            # zeroed out; safe to call after a partial fill. Pass the SAME out_ref
            # so clear sees the live malloc'd pointers.
            ccall(_SYM_ROUNDED_CLEAR[], Cvoid, (Ptr{_CRounded},), out_ref)
        end
    end
    return rounded
end

# ----- _max_pair_comm: the post-rounding commutation oracle (rac_round.h:143) -----

# _max_pair_comm(Hhat::RacHamiltonian) -> Float64
#   max over overlapping rounded pairs of ||[hat_h_I, hat_h_J]|| (eq:exact-commutation
# residual, main.tex:1615). The headline guarantees this is EXACTLY 0; exposed for the
# cross-check. Reuses the _CTerm/_CHam marshalling (the driver's own representation).
function _max_pair_comm(Hhat::RacHamiltonian)::Float64
    ct = _hamiltonian_cterms(Hhat)
    res = GC.@preserve ct begin
        ham = _CHam(Cint(nqubits(Hhat)), Cint(nterms(Hhat)), pointer(ct))
        ham_ref = Ref(ham)
        GC.@preserve ham_ref ccall(_SYM_ROUND_MAX_PAIR_COMM_D[], Cdouble,
                                   (Ptr{_CHam},), ham_ref)
    end
    return Float64(res)
end
