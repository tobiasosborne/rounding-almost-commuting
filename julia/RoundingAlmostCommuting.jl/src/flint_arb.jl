# flint_arb.jl — the FLINT/arb marshalling layer for the CERTIFIED (_arb) path.
# The rac arb certifiers (rac_round.h:151,158; rac_commutator_tri.h:94;
# rac_transitivity.h:123; rac_transitivity_almost.h:134; rac_weyl.h:96;
# rac_op_norm_ptrace.h:89-102; rac_double_cheese.h:160; rac_comm_propagates.h:125)
# take/return OPAQUE FLINT handles (arb_t outputs, acb_mat_t inputs) across the ABI,
# NOT doubles. The bead (rac-8f7.7) says: "Since arb_t/acb_mat_t are opaque, prefer C
# shims taking/returning doubles+prec where a raw arb_t crossing the ABI is awkward;
# otherwise expose via small double-in/ball-out shims." We cannot add C shims (the
# library is frozen / not rebuilt this stream), so we provide the double-in/ball-out
# shims IN JULIA: allocate the FLINT structs here, populate acb_mat_t from Julia
# matrices, call the rac certifier, and extract the arb_t output as a rigorous
# CertifiedBracket (lo FLOORED, hi CEILed — outward rounding survives arb -> double).
#
# WHY THIS IS RIGOROUS. A FLINT arb_t is [midpoint ± radius]. We read the two-sided
# enclosure with arb_get_lbound_arf / arb_get_ubound_arf then arf_get_d with
# ARF_RND_FLOOR (lo) / ARF_RND_CEIL (hi), so the [lo, hi] doubles still CONTAIN the
# true value: lo <= (true) <= hi. Same FLOOR/CEIL-outward discipline as the sibling
# AIC C shims (ccall.jl:16) — performed Julia-side since the rac ABI hands us the raw
# arb_t, not a [lo,hi] pair.
#
# FLINT STRUCT LAYOUT (FLINT 3.0.1, x86-64; gcc offsetof/sizeof probe 2026-06-16;
# /usr/include/flint/{arb_types,acb_types,arf_types}.h): arb_struct size 48,
# arf_struct 32, acb_struct {real; imag} 96, acb_mat_struct {entries; slong r; slong
# c; acb_ptr* rows} size 32 with rows at offset 24. We treat arb/arf/acb as OPAQUE
# byte buffers of the right size and let FLINT (arb_init/acb_mat_init/...) manage them.
# The ONE structural fact we use is acb_mat_entry(M,i,j) = M->rows[i] + j (a #define,
# NOT an exported symbol): rows is an array of acb_ptr (8-byte pointers); entry (i,j)
# is the acb_struct at rows[i] + j*sizeof(acb). We compute that address in Julia and
# set it via the EXPORTED acb_set_arb_arb. FLINT is dlopen'd separately (RTLD_GLOBAL)
# so a missing symbol fails loud at __init__ (mirroring librac.jl's discipline).

# ----- FLINT struct sizes (the gcc probe; do NOT guess — a wrong size corrupts) ---
const _SZ_ARB     = 48     # sizeof(arb_struct)
const _SZ_ACB     = 96     # sizeof(acb_struct)
const _SZ_ARF     = 32     # sizeof(arf_struct)
const _SZ_ACB_MAT = 32     # sizeof(acb_mat_struct)
const _OFF_ACB_MAT_ROWS = 24   # offsetof(acb_mat_struct, rows)

# ARF_RND rounding modes (flint/arf.h:30-34). We use FLOOR for the lower endpoint
# and CEIL for the upper, so arf -> double rounds OUTWARD (the enclosure survives).
const _ARF_RND_FLOOR = Cint(2)
const _ARF_RND_CEIL  = Cint(3)

# Default arb working precision: 128 bits, ample headroom over the double path (prec=53
# is the primary cross-check anchor, exercised in the tests). The term-err certifier's
# internal assert(err <= 216 eps^{1/6}) needs slack — a too-tight ball overshooting the
# bound SIGABRTs (Julia cannot catch a C abort), so keep it loose.
const _ARB_PREC_DEFAULT = 128

const _LIBFLINT_PATH = "libflint.so.18"
const _LIBFLINT_HANDLE = Ref{Ptr{Cvoid}}(C_NULL)

# FLINT symbol table (one Ref per entry point; filled by _flint_init in __init__).
const _F_ARB_INIT           = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ARB_CLEAR          = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ARB_SET_D          = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ARB_GET_LBOUND_ARF = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ARB_GET_UBOUND_ARF = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ARF_INIT           = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ARF_CLEAR          = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ARF_GET_D          = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ACB_MAT_INIT       = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ACB_MAT_CLEAR      = Ref{Ptr{Cvoid}}(C_NULL)
const _F_ACB_SET_ARB_ARB    = Ref{Ptr{Cvoid}}(C_NULL)

const _ALL_FLINT_SYMS = (
    (:arb_init,           _F_ARB_INIT),
    (:arb_clear,          _F_ARB_CLEAR),
    (:arb_set_d,          _F_ARB_SET_D),
    (:arb_get_lbound_arf, _F_ARB_GET_LBOUND_ARF),
    (:arb_get_ubound_arf, _F_ARB_GET_UBOUND_ARF),
    (:arf_init,           _F_ARF_INIT),
    (:arf_clear,          _F_ARF_CLEAR),
    (:arf_get_d,          _F_ARF_GET_D),
    (:acb_mat_init,       _F_ACB_MAT_INIT),
    (:acb_mat_clear,      _F_ACB_MAT_CLEAR),
    (:acb_set_arb_arb,    _F_ACB_SET_ARB_ARB),
)

# dlopen libflint (RTLD_GLOBAL like librac) and dlsym every FLINT entry point. Called
# from RoundingAlmostCommuting.__init__ AFTER the librac handle is up. Fails loud if
# a symbol is missing (Libdl.dlsym throws) — never a silent NULL that segfaults later.
# The hardcoded FLINT struct sizes/offsets above (_SZ_ARB=48, _SZ_ACB=96, _SZ_ARF=32,
# _SZ_ACB_MAT=32, _OFF_ACB_MAT_ROWS=24) and the rows[]-based acb_mat_entry address
# arithmetic are an INTERNAL, non-ABI-stable FLINT detail, probed against FLINT 3.0.1
# (soname .18). They are NOT part of FLINT's stable ABI promise; the acb_mat internals
# were reorganized in the FLINT 3.1 entries refactor. A FLINT bump that keeps the public
# functions ABI-compatible but changes acb_mat_struct internals would make
# _acb_mat_entry_ptr compute wrong addresses -> silent memory corruption / wrong
# certified balls. Guard at load time: dlsym the `flint_version` symbol (flint.h:105
# `extern char flint_version[]`, so the symbol address IS the C string) and fail loud
# on a mismatch instead of corrupting silently.
const _FLINT_VALIDATED_PREFIX = "3.0"   # struct layout probed against this family
function _flint_check_version()
    vp = Libdl.dlsym(_LIBFLINT_HANDLE[], :flint_version)
    ver = unsafe_string(convert(Ptr{UInt8}, vp))
    if !startswith(ver, "3.")
        error("RoundingAlmostCommuting: libflint reports version \"$ver\", but the " *
              "hardcoded arb/acb_mat struct sizes+offsets in flint_arb.jl assume the " *
              "FLINT 3.x rows-layout family. Re-probe sizeof(arb_struct)/sizeof(acb_struct)/" *
              "offsetof(acb_mat_struct,rows) and update flint_arb.jl before using this version.")
    elseif !startswith(ver, _FLINT_VALIDATED_PREFIX)
        @warn "RoundingAlmostCommuting: libflint version \"$ver\" is FLINT 3.x but the " *
              "acb_mat internal layout was validated only against $(_FLINT_VALIDATED_PREFIX).x. " *
              "If the certified-arb tests fail, re-probe the struct offsets in flint_arb.jl."
    end
    return ver
end

function _flint_init()
    flags = Libdl.RTLD_NOW | Libdl.RTLD_GLOBAL
    _LIBFLINT_HANDLE[] = Libdl.dlopen(_LIBFLINT_PATH, flags)
    _flint_check_version()      # fail loud on an ABI-incompatible FLINT before any acb_mat use
    for (sym, ref) in _ALL_FLINT_SYMS
        ref[] = Libdl.dlsym(_LIBFLINT_HANDLE[], sym)
    end
    return nothing
end

# ----- arb_t handle: an opaque 48-byte buffer FLINT init/clears ------------------

# Allocate + arb_init a fresh arb_t. Returns the Ptr{Cvoid} to a length-_SZ_ARB byte
# buffer kept alive by the caller via GC.@preserve (the buffer is the storage; FLINT
# writes the mantissa limbs into it / heap-allocated extensions it frees on clear).
_arb_new() = Vector{UInt8}(undef, _SZ_ARB)

# arb_init / arb_clear / arb_set_d on a raw arb_t pointer.
_arb_init(p::Ptr) = ccall(_F_ARB_INIT[], Cvoid, (Ptr{Cvoid},), p)
_arb_clear(p::Ptr) = ccall(_F_ARB_CLEAR[], Cvoid, (Ptr{Cvoid},), p)
_arb_set_d(p::Ptr, x::Real) = ccall(_F_ARB_SET_D[], Cvoid, (Ptr{Cvoid}, Cdouble), p, Float64(x))

# Extract the rigorous two-sided [lo, hi] of an initialized arb_t: arb_get_lbound_arf
# / arb_get_ubound_arf into a scratch arf_t, then arf_get_d with FLOOR (lo) / CEIL
# (hi) so the double endpoints round OUTWARD and still contain the true value.
function _arb_lohi(p::Ptr, prec::Int)
    arf = Vector{UInt8}(undef, _SZ_ARF)
    lo = 0.0
    hi = 0.0
    GC.@preserve arf begin
        ap = pointer(arf)
        ccall(_F_ARF_INIT[], Cvoid, (Ptr{Cvoid},), ap)
        ccall(_F_ARB_GET_LBOUND_ARF[], Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Clong), ap, p, Clong(prec))
        lo = ccall(_F_ARF_GET_D[], Cdouble, (Ptr{Cvoid}, Cint), ap, _ARF_RND_FLOOR)
        ccall(_F_ARB_GET_UBOUND_ARF[], Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Clong), ap, p, Clong(prec))
        hi = ccall(_F_ARF_GET_D[], Cdouble, (Ptr{Cvoid}, Cint), ap, _ARF_RND_CEIL)
        ccall(_F_ARF_CLEAR[], Cvoid, (Ptr{Cvoid},), ap)
    end
    return (lo, hi)
end

# Run `f(p)` with a freshly arb_init'd arb_t pointer `p` (f calls the rac certifier
# to fill it), then extract the rigorous [lo, hi] and ALWAYS arb_clear (try/finally,
# so a certifier abort path still frees). Returns (lo, hi). The buffer is preserved
# across f and the extraction. This is the double-in/ball-out shim the bead asks for.
function _with_arb(f, prec::Int)
    buf = _arb_new()
    return GC.@preserve buf begin
        p = pointer(buf)
        _arb_init(p)
        try
            f(p)
            _arb_lohi(p, prec)
        finally
            _arb_clear(p)
        end
    end
end

# ----- acb_mat_t handle: a FLINT matrix built from a Julia ComplexF64 matrix ------

# acb_mat handle: the 32-byte acb_mat_struct buffer FLINT init/clears. We keep the
# struct buffer alive (GC.@preserve) for the lifetime of the matrix; acb_mat_init
# heap-allocates the entries/rows which acb_mat_clear frees.
_acb_mat_new() = Vector{UInt8}(undef, _SZ_ACB_MAT)
_acb_mat_init(p::Ptr, r::Int, c::Int) =
    ccall(_F_ACB_MAT_INIT[], Cvoid, (Ptr{Cvoid}, Clong, Clong), p, Clong(r), Clong(c))
_acb_mat_clear(p::Ptr) = ccall(_F_ACB_MAT_CLEAR[], Cvoid, (Ptr{Cvoid},), p)

# Address of acb_mat entry (i,j) (0-based): rows[i] + j, where rows is the
# acb_ptr* at offset _OFF_ACB_MAT_ROWS in the struct (acb_mat_entry #define,
# acb_mat.h:29). rows[i] is an acb_ptr (8 bytes); the entry is the acb_struct at
# rows[i] + j*_SZ_ACB.
function _acb_mat_entry_ptr(matp::Ptr, i::Int, j::Int)
    base = Ptr{Cvoid}(matp)
    rows = unsafe_load(Ptr{Ptr{Cvoid}}(base + _OFF_ACB_MAT_ROWS))   # acb_ptr* rows
    rowi = unsafe_load(Ptr{Ptr{Cvoid}}(rows), i + 1)                # rows[i] (1-based load)
    return rowi + j * _SZ_ACB
end

# Set acb_mat entry (i,j) (0-based) to re + im*i via the EXPORTED acb_set_arb_arb on
# two scratch arb_t (set from doubles). acb_set_arb_arb copies the arb values in, so
# the scratch arbs are cleared immediately after.
function _acb_mat_set!(matp::Ptr, i::Int, j::Int, re::Float64, im::Float64)
    are = Vector{UInt8}(undef, _SZ_ARB)
    aim = Vector{UInt8}(undef, _SZ_ARB)
    GC.@preserve are aim begin
        rp = pointer(are); ip = pointer(aim)
        _arb_init(rp); _arb_init(ip)
        _arb_set_d(rp, re); _arb_set_d(ip, im)
        ent = _acb_mat_entry_ptr(matp, i, j)
        ccall(_F_ACB_SET_ARB_ARB[], Cvoid, (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cvoid}), ent, rp, ip)
        _arb_clear(rp); _arb_clear(ip)
    end
    return nothing
end

# Run `f(matp)` with an acb_mat_t (r x c) populated from the Julia matrix A (entry
# (i,j) = A[i+1,j+1], LOGICAL indexing — the rac arb cores index acb_mat_entry(M,i,j)
# logically, NOT the flat row-major double-path layout; see rac_op_norm_ptrace_arb.c:40
# acb_mat_entry(M, 2*is+kr, 2*js+kr)). ALWAYS acb_mat_clear (try/finally). `f` typically
# captures the matp to pass into a multi-matrix certifier; for those, NEST _with_acb_mat.
function _with_acb_mat(f, A::AbstractMatrix{<:Number})
    r, c = size(A)
    buf = _acb_mat_new()
    return GC.@preserve buf begin
        matp = pointer(buf)
        _acb_mat_init(matp, r, c)
        try
            @inbounds for i in 0:r-1, j in 0:c-1
                z = ComplexF64(A[i+1, j+1])
                _acb_mat_set!(matp, i, j, real(z), imag(z))
            end
            f(matp)
        finally
            _acb_mat_clear(matp)
        end
    end
end
