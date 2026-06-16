# ccall_apps.jl — the low-level @ccall wrappers over the Section-6 APPLICATION cores
# (double path). This file holds the SHARED isbits C-struct mirrors + helpers for ALL
# five application families, and the REDUCTION/COMPLEXITY wrappers: the ACLH->CLH
# reduction (rac_aclh.h, thm:aclh-to-clh-reduction main.tex:1881) and the
# NP-containment decision (rac_npc.h, corollary:NP-Containment main.tex:1896). The
# SAMPLING/SIMULATION wrappers (gibbs / comham / hamsim) live in ccall_apps_sim.jl
# (split for the 200-LOC house limit, Rule 10), included AFTER this file so they can
# reuse the mirrors and helpers defined here. INTERNAL (underscore-prefixed, NOT
# exported); the public verbs (api_apps.jl) are built on top. bead rac-8f7.8.
#
# WHY STRUCT MIRRORS. Like the rounding driver (ccall_round.jl), these cores consume
# rac_hamiltonian_t / rac_rounded_t BY POINTER and return their results as nested C
# structs filled through an out-pointer. We mirror each C result struct as an isbits
# Julia struct whose byte layout matches the C record EXACTLY (verified by a gcc
# offsetof probe, recorded below), pass `Ref` to them, and copy the members out into
# the native value-types (types_apps.jl). Reuses the _CTerm/_CHam/_CRounded mirrors
# and the _hamiltonian_cterms / _cterms_hamiltonian marshallers from ccall_round.jl.
#
# C STRUCT LAYOUT (gcc x86-64, verified 2026-06-16; offsetof probe):
#   rac_npc_t     size=48  off in_np=0  gamma=8  gammap=16 thr=24 margin=32 max_pair_comm=40
#   rac_gibbs_t   size=56  off param_ok=0 rounding_err=8 round_bound=16 capel_rhs=24
#                                gibbs_dist=32 total_err=40 delta=48
#   rac_comham_t  size=32  off residual=0 max_pair_comm=8 commuting=16 t=24
#   rac_hamsim_t  size=104 off Hhat=0 Delta=48 alpha_A=64 alpha_B=72 bound_B=80
#                                bound_A=88 decomp_resid=96
#   (rac_rounded_t=48, rac_hamiltonian_t=16, rac_term_t=264 — from ccall_round.jl.)
# The C `int` fields (in_np, param_ok, commuting) are padded to the next 8-byte slot
# because the following member is a double; Julia's Cint-then-Cdouble struct layout
# reproduces this. Base.{sizeof,fieldoffset} are ASSERTED against these C numbers in
# test_apps.jl, so a Julia/C ABI drift fails loud, not silently at run.
#
# GC DISCIPLINE (Rule 4). The INPUT term arrays are kept alive across each ccall by
# GC.@preserve (the _CHam wrapper holds a raw Ptr into a Julia-owned Vector{_CTerm}).
# Two cores ALLOCATE C buffers the caller must free:
#   * rac_aclh_to_clh_d   mallocs Hp.Hhat.terms + Hp.term_err -> rac_rounded_clear;
#   * rac_hamsim_decompose_d mallocs out.Hhat (via round) + out.Delta.terms ->
#     rac_hamsim_clear.
# Both are unmarshalled into native Julia (deep copy) and freed in a try/finally so an
# unmarshal error still frees (no leak). The other cores (npc/gibbs/comham) return
# pure-scalar structs — no C-owned buffers.

# ----- isbits mirrors of the application C result structs -----

# rac_npc_t (rac_npc.h:97-105). in_np is a C int; the trailing 4-byte pad to align
# gamma at offset 8 is implicit in the Cint-then-Cdouble Julia layout.
struct _CNpc
    in_np::Cint
    gamma::Cdouble
    gammap::Cdouble
    thr::Cdouble
    margin::Cdouble
    max_pair_comm::Cdouble
end

# rac_gibbs_t (rac_gibbs.h:125-133). param_ok is a C int (padded to 8).
struct _CGibbs
    param_ok::Cint
    rounding_err::Cdouble
    round_bound::Cdouble
    capel_rhs::Cdouble
    gibbs_dist::Cdouble
    total_err::Cdouble
    delta::Cdouble
end

# rac_comham_t (rac_comham.h:115-120). commuting is a C int at offset 16 (after two
# doubles), padded so t lands at offset 24.
struct _CComham
    residual::Cdouble
    max_pair_comm::Cdouble
    commuting::Cint
    t::Cdouble
end

# rac_hamsim_t (rac_hamsim.h:94-104). Nests _CRounded (Hhat, 48 bytes) and _CHam
# (Delta, 16 bytes), then five doubles. Both Hhat.terms/term_err and Delta.terms are
# C-malloc'd (freed via rac_hamsim_clear).
struct _CHamsim
    Hhat::_CRounded
    Delta::_CHam
    alpha_A::Cdouble
    alpha_B::Cdouble
    bound_B::Cdouble
    bound_A::Cdouble
    decomp_resid::Cdouble
end

# Zeroed _CHamsim (see _zero_crounded in ccall_round.jl for the rationale): makes
# rac_hamsim_clear's unconditional free()s safe regardless of how far the C driver
# wrote `out` before returning.
_zero_chamsim() = _CHamsim(_zero_crounded(), _zero_cham(), 0.0, 0.0, 0.0, 0.0, 0.0)

# ----- shared: run a closure with a live rac_hamiltonian_t pointer -----

# Build the Julia-owned contiguous _CTerm array + the _CHam wrapper for H, keep them
# alive across `f(ham_ref::Ref{_CHam})`, and return f's value. Centralizes the
# GC.@preserve discipline every app core needs (the _CHam holds a raw Ptr into ct).
function _with_cham(f, H::RacHamiltonian)
    ct = _hamiltonian_cterms(H)
    return GC.@preserve ct begin
        ham = _CHam(Cint(nqubits(H)), Cint(nterms(H)), pointer(ct))
        ham_ref = Ref(ham)
        GC.@preserve ham_ref f(ham_ref)
    end
end

# Copy a C-owned rac_rounded_t (read by value as a _CRounded; its terms/term_err
# pointers are still C-malloc'd) into a native RacRounded (deep copy). Mirror of the
# unmarshal in ccall_round.jl:_round_hamiltonian, factored for reuse here. `eps` is
# threaded to _cterms_hamiltonian for the eps-SCALED return-path norm tolerance
# 216 eps^{1/6} (eq:overall-rounding-term-error, main.tex:1619; see ccall_round.jl).
function _unmarshal_rounded(r::_CRounded; eps::Real)
    mhat = Int(r.Hhat.m)
    cterms = unsafe_wrap(Array, r.Hhat.terms, mhat; own=false)
    Hhat = _cterms_hamiltonian(Vector{_CTerm}(cterms), Int(r.Hhat.n); eps=eps)
    te = copy(unsafe_wrap(Array, r.term_err, mhat; own=false))
    return RacRounded(Hhat, te, Float64(r.bound), Float64(r.max_term_err),
                      Float64(r.max_pair_comm))
end

# ===========================================================================
# ACLH -> CLH reduction (rac_aclh.h:123, thm:aclh-to-clh-reduction main.tex:1881)
# ===========================================================================

# _aclh_to_clh(H, eps, a, b) -> RacAclh
#   Calls rac_aclh_to_clh_d, which fills a caller-provided rac_rounded_t *Hp (malloc'd
# terms/term_err) and outputs ap, bp, gammap; the return is the shift
# |lambda_min(H')-lambda_min(H)| (certified <= 216 m eps^{1/6}). Unmarshals Hp into a
# native RacRounded, then frees the C buffers via rac_rounded_clear (try/finally).
function _aclh_to_clh(H::RacHamiltonian, eps::Float64, a::Float64, b::Float64)::RacAclh
    hp_ref = Ref(_zero_crounded())
    ap = Ref{Cdouble}(0.0); bp = Ref{Cdouble}(0.0); gammap = Ref{Cdouble}(0.0)
    return _with_cham(H) do ham_ref
        shift = ccall(_SYM_ACLH_TO_CLH_D[], Cdouble,
                      (Ptr{_CHam}, Cdouble, Cdouble, Cdouble,
                       Ptr{_CRounded}, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}),
                      ham_ref, eps, a, b, hp_ref, ap, bp, gammap)
        try
            Hhat = _unmarshal_rounded(hp_ref[]; eps=eps)
            RacAclh(Hhat, a, b, Float64(ap[]), Float64(bp[]), Float64(gammap[]),
                    Float64(shift))
        finally
            ccall(_SYM_ROUNDED_CLEAR[], Cvoid, (Ptr{_CRounded},), hp_ref)
        end
    end
end

# _aclh_assemble_full(H) -> Matrix{ComplexF64}
#   The full 2^n x 2^n Hermitian H_full = sum_{(s,r)} lift(h_{s,r}) (rac_aclh.h:134),
# row-major into a length-(2^n)^2 buffer; unflattened to a 2^n x 2^n Julia matrix.
# The INDEPENDENT lambda_min reference used in the cross-check.
function _aclh_assemble_full(H::RacHamiltonian)::Matrix{ComplexF64}
    dim = 1 << nqubits(H)
    full = Vector{ComplexF64}(undef, dim * dim)
    _with_cham(H) do ham_ref
        GC.@preserve full ccall(_SYM_ACLH_ASSEMBLE_FULL_D[], Cvoid,
                                (Ptr{ComplexF64}, Ptr{_CHam}), full, ham_ref)
    end
    return _unflatten_rc(full, dim, dim)
end

# ===========================================================================
# NP-containment (rac_npc.h:126, corollary:NP-Containment main.tex:1896)
# ===========================================================================

# _npc_in_np(H, eps, a, b, thr) -> RacNpc
#   Calls rac_npc_in_np_d (which internally runs the reduction, re-certifies exact
# commutation of Ĥ, and decides gammap >= thr) and copies the rac_npc_t out. The
# internal rounded instance is freed C-side before return (the caller owns nothing).
function _npc_in_np(H::RacHamiltonian, eps::Float64, a::Float64, b::Float64,
                    thr::Float64)::RacNpc
    out = Ref{_CNpc}()
    _with_cham(H) do ham_ref
        ccall(_SYM_NPC_IN_NP_D[], Cint,
              (Ptr{_CNpc}, Ptr{_CHam}, Cdouble, Cdouble, Cdouble, Cdouble),
              out, ham_ref, eps, a, b, thr)
    end
    c = out[]
    return RacNpc(c.in_np != 0, Float64(c.gamma), Float64(c.gammap), Float64(c.thr),
                  Float64(c.margin), Float64(c.max_pair_comm))
end

# _npc_poly_threshold(n, c) -> Float64 = 1/n^c (rac_npc.h:135), the 1/poly(n)
# admissibility threshold helper for the n^{-c} family.
_npc_poly_threshold(n::Integer, c::Real)::Float64 =
    ccall(_SYM_NPC_POLY_THRESHOLD[], Cdouble, (Cint, Cdouble), Cint(n), Float64(c))
