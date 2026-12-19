# ============================================================================
# Gint.jl  --  Julia ccall FFI binding for SymGINT (libsymgint.so, stdlib only)
# ============================================================================
# Quick start:
#   include("bindings/julia/Gint.jl")
#   using .Gint
#   g   = Gint.Session("tables")
#   sys = Gint.system(g, ["O", "H", "H"],
#                     [0.0 0.0 0.0; 0.0 1.4304 -1.4304; 0.0 1.1072 1.1072],
#                     "MCP-DZP") # coords is 3 x natm (column-major)
#   S, H = Gint.ovl(sys), Gint.hcore(sys)
#   J, K = Gint.jk(sys, D)
#   sym  = Gint.symmetry(sys, "C2v")
# ============================================================================
module Gint

export Session, System, Builder, SymSpace, SymX2e,
       system, builder, add_atom!, add_shell!, set_mcp_local!, add_mcp_core!, build!,
       ovl, kin, nuc, hcore, dipole, eri_full, eri_shell, jk, jengine,
       symmetry, reduce_1e, build_2e, sym_jk, diagnostics, trace_diag

function _find_lib()::String
    env = get(ENV, "LIBSYMGINT_PATH", get(ENV, "LIBGINT_C_PATH", ""))
    if !isempty(env) && isfile(env)
        return env
    end
    for cand in (
        normpath(joinpath(@__DIR__, "..", "..", "libsymgint.so")),
        normpath(joinpath(@__DIR__, "libsymgint.so")),
        "libsymgint.so",
        normpath(joinpath(@__DIR__, "..", "..", "libgint_c.so")),
    )
        if isfile(cand)
            return cand
        end
    end
    return "libsymgint.so"
end

const libgint_c = _find_lib()

mutable struct Session
    ptr::Ptr{Cvoid}
    function Session(tables_dir::Union{AbstractString,Nothing}=nothing; max_l::Integer=6)
        p = tables_dir === nothing ?
            ccall((:gint_ffi_open, libgint_c), Ptr{Cvoid}, (Ptr{Cchar}, Cint), C_NULL, Cint(max_l)) :
            ccall((:gint_ffi_open, libgint_c), Ptr{Cvoid}, (Cstring, Cint), String(tables_dir), Cint(max_l))
        p == C_NULL && error("gint_ffi_open failed")
        s = new(p)
        finalizer(close, s)
        return s
    end
end

function Base.close(s::Session)
    if s.ptr != C_NULL
        ccall((:gint_ffi_close, libgint_c), Cvoid, (Ptr{Cvoid},), s.ptr)
        s.ptr = C_NULL
    end
end

function last_error(s::Session)::String
    p = ccall((:gint_ffi_last_error, libgint_c), Cstring, (Ptr{Cvoid},), s.ptr)
    return p == C_NULL ? "" : unsafe_string(p)
end

function load_gbas!(s::Session, path::AbstractString)
    rc = ccall((:gint_ffi_load_gbas, libgint_c), Cint, (Ptr{Cvoid}, Cstring), s.ptr, String(path))
    rc != 0 && error(last_error(s))
    return nothing
end

function load_gmcp!(s::Session, path::AbstractString)
    rc = ccall((:gint_ffi_load_gmcp, libgint_c), Cint, (Ptr{Cvoid}, Cstring), s.ptr, String(path))
    rc != 0 && error(last_error(s))
    return nothing
end

mutable struct System
    sess::Session
    ptr::Ptr{Cvoid}
    function System(sess::Session, ptr::Ptr{Cvoid})
        s = new(sess, ptr)
        finalizer(close, s)
        return s
    end
end

function Base.close(sys::System)
    if sys.ptr != C_NULL
        ccall((:gint_ffi_sys_destroy, libgint_c), Cvoid, (Ptr{Cvoid},), sys.ptr)
        sys.ptr = C_NULL
    end
end

"""
    system(sess, atoms, coords_3xN, basis_name)

`atoms`: Vector of element symbols (`["O","H","H"]`) or atomic numbers (`[8,1,1]`).
`coords_3xN`: 3 x natm `Matrix{Float64}` in bohr (column `a` is atom `a`'s `(x, y, z)`).
"""
function system(s::Session, atoms::AbstractVector{<:Integer},
                coords::AbstractMatrix{<:Real}, basis_name::AbstractString)
    size(coords, 1) == 3 || error("coords must be 3 x natm")
    natm = length(atoms)
    size(coords, 2) == natm || error("coords column count must match length(atoms)")
    zs  = Cint.(atoms)
    xyz = Matrix{Float64}(coords)
    p = ccall((:gint_ffi_sys_create, libgint_c), Ptr{Cvoid},
              (Ptr{Cvoid}, Cint, Ptr{Cint}, Ptr{Cdouble}, Cstring),
              s.ptr, Cint(natm), zs, xyz, String(basis_name))
    p == C_NULL && error(last_error(s))
    return System(s, p)
end

function system(s::Session, atoms::AbstractVector{<:AbstractString},
                coords::AbstractMatrix{<:Real}, basis_name::AbstractString)
    size(coords, 1) == 3 || error("coords must be 3 x natm")
    natm = length(atoms)
    size(coords, 2) == natm || error("coords column count must match length(atoms)")
    strs = String.(atoms)
    xyz  = Matrix{Float64}(coords)
    p = ccall((:gint_ffi_sys_create_sym, libgint_c), Ptr{Cvoid},
              (Ptr{Cvoid}, Cint, Ptr{Cstring}, Ptr{Cdouble}, Cstring),
              s.ptr, Cint(natm), strs, xyz, String(basis_name))
    p == C_NULL && error(last_error(s))
    return System(s, p)
end

natm(sys::System)    = Int(ccall((:gint_ffi_sys_natm,    libgint_c), Cint, (Ptr{Cvoid},), sys.ptr))
nshell(sys::System)  = Int(ccall((:gint_ffi_sys_nshell,  libgint_c), Cint, (Ptr{Cvoid},), sys.ptr))
nelec(sys::System)   = Int(ccall((:gint_ffi_sys_nelec,   libgint_c), Cint, (Ptr{Cvoid},), sys.ptr))
e_nuc(sys::System)   = Float64(ccall((:gint_ffi_sys_enuc, libgint_c), Cdouble, (Ptr{Cvoid},), sys.ptr))
has_mcp(sys::System) = ccall((:gint_ffi_sys_has_mcp, libgint_c), Cint, (Ptr{Cvoid},), sys.ptr) != 0
use_sph(sys::System) = ccall((:gint_ffi_sys_use_sph, libgint_c), Cint, (Ptr{Cvoid},), sys.ptr) != 0
nao(sys::System; sph::Bool=true) = Int(ccall((:gint_ffi_sys_nao, libgint_c), Cint,
                                             (Ptr{Cvoid}, Cint), sys.ptr, Cint(sph)))

function _mat1e(sys::System, fn::Symbol, sph::Bool)
    n = nao(sys; sph=sph)
    M = zeros(Float64, n, n)
    rc = if fn === :ovl
        ccall((:gint_ffi_1e_ovl, libgint_c), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cdouble}),
              sys.sess.ptr, sys.ptr, Cint(sph), M)
    elseif fn === :kin
        ccall((:gint_ffi_1e_kin, libgint_c), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cdouble}),
              sys.sess.ptr, sys.ptr, Cint(sph), M)
    elseif fn === :nuc
        ccall((:gint_ffi_1e_nuc, libgint_c), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cdouble}),
              sys.sess.ptr, sys.ptr, Cint(sph), M)
    else
        ccall((:gint_ffi_1e_hcore, libgint_c), Cint, (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cdouble}),
              sys.sess.ptr, sys.ptr, Cint(sph), M)
    end
    rc != 0 && error(last_error(sys.sess))
    return M
end

ovl(sys::System; sph::Bool=true)   = _mat1e(sys, :ovl, sph)
kin(sys::System; sph::Bool=true)   = _mat1e(sys, :kin, sph)
nuc(sys::System; sph::Bool=true)   = _mat1e(sys, :nuc, sph)
hcore(sys::System; sph::Bool=true) = _mat1e(sys, :hcore, sph)

function dipole(sys::System; origin::AbstractVector{<:Real}=[0.0, 0.0, 0.0], sph::Bool=true)
    n = nao(sys; sph=sph)
    orig = Float64.(origin)
    D = zeros(Float64, n, n, 3)
    rc = ccall((:gint_ffi_1e_dipole, libgint_c), Cint,
               (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cdouble}, Ptr{Cdouble}),
               sys.sess.ptr, sys.ptr, Cint(sph), orig, D)
    rc != 0 && error(last_error(sys.sess))
    return D
end

function eri_full(sys::System; sph::Bool=true)
    n = nao(sys; sph=sph)
    eri = zeros(Float64, n, n, n, n)
    rc = ccall((:gint_ffi_2e_full, libgint_c), Cint,
               (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cdouble}),
               sys.sess.ptr, sys.ptr, Cint(sph), eri)
    rc != 0 && error(last_error(sys.sess))
    return eri
end

function eri_shell(sys::System, P::Integer, Q::Integer, R::Integer, S::Integer; sph::Bool=true)
    # 1-based Julia shell indices
    dims = Int[]
    for idx in (P, Q, R, S)
        a = Ref{Cint}(0); l = Ref{Cint}(0); np = Ref{Cint}(0)
        ccall((:gint_ffi_sys_shell_info, libgint_c), Cint,
              (Ptr{Cvoid}, Cint, Ref{Cint}, Ref{Cint}, Ref{Cint}),
              sys.ptr, Cint(idx - 1), a, l, np)
        lv = Int(l[])
        push!(dims, sph ? (2 * lv + 1) : ((lv + 1) * (lv + 2) ÷ 2))
    end
    buf = Array{Float64,4}(undef, dims[1], dims[2], dims[3], dims[4])
    nval = ccall((:gint_ffi_2e_shell, libgint_c), Cint,
                 (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Cint, Cint, Cint, Cint, Ptr{Cdouble}),
                 sys.sess.ptr, sys.ptr, Cint(P - 1), Cint(Q - 1), Cint(R - 1), Cint(S - 1),
                 Cint(sph), buf)
    nval < 0 && error("gint_ffi_2e_shell failed")
    return buf
end

function jk(sys::System, D::AbstractMatrix{<:Real}; sph::Bool=true)
    n = nao(sys; sph=sph)
    Dm = Matrix{Float64}(D)
    J  = zeros(Float64, n, n)
    K  = zeros(Float64, n, n)
    rc = ccall((:gint_ffi_jk, libgint_c), Cint,
               (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cdouble}, Ptr{Cdouble}, Ptr{Cdouble}),
               sys.sess.ptr, sys.ptr, Cint(sph), Dm, J, K)
    rc != 0 && error(last_error(sys.sess))
    return J, K
end

function jengine(sys::System, D::AbstractMatrix{<:Real}; sph::Bool=true, thresh::Real=1e-14)
    n  = nao(sys; sph=sph)
    Dm = Matrix{Float64}(D)
    J  = zeros(Float64, n, n)
    rc = ccall((:gint_ffi_jengine, libgint_c), Cint,
               (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Cdouble, Ptr{Cdouble}, Ptr{Cdouble}),
               sys.sess.ptr, sys.ptr, Cint(sph), Float64(thresh), Dm, J)
    rc != 0 && error(last_error(sys.sess))
    return J
end

# ---- Explicit / Mixed Builder ----

mutable struct Builder
    sess::Session
    ptr::Ptr{Cvoid}
    function Builder(sess::Session)
        p = ccall((:gint_ffi_builder_new, libgint_c), Ptr{Cvoid}, (Ptr{Cvoid},), sess.ptr)
        b = new(sess, p)
        finalizer(b) do x
            if x.ptr != C_NULL
                ccall((:gint_ffi_builder_free, libgint_c), Cvoid, (Ptr{Cvoid},), x.ptr)
                x.ptr = C_NULL
            end
        end
        return b
    end
end

builder(s::Session) = Builder(s)

function add_atom!(b::Builder, z::Integer, xyz::AbstractVector{<:Real};
                   basis::Union{AbstractString,Nothing}=nothing,
                   mcp::Union{AbstractString,Nothing}=nothing)
    bn = basis === nothing ? nothing : String(basis)
    mn = mcp   === nothing ? nothing : String(mcp)
    idx = GC.@preserve bn mn ccall(
        (:gint_ffi_builder_add_atom, libgint_c), Cint,
        (Ptr{Cvoid}, Cint, Cdouble, Cdouble, Cdouble, Ptr{Cchar}, Ptr{Cchar}),
        b.ptr, Cint(z), Float64(xyz[1]), Float64(xyz[2]), Float64(xyz[3]),
        bn === nothing ? C_NULL : pointer(bn),
        mn === nothing ? C_NULL : pointer(mn))
    idx < 0 && error("add_atom! failed")
    return Int(idx) + 1  # 1-based Julia atom index
end

function add_shell!(b::Builder, atm_idx::Integer, l::Integer,
                    exp::AbstractVector{<:Real}, coef::AbstractVector{<:Real};
                    is_raw::Bool=true)
    ex = Float64.(exp); co = Float64.(coef)
    rc = ccall((:gint_ffi_builder_add_shell, libgint_c), Cint,
               (Ptr{Cvoid}, Cint, Cint, Cint, Ptr{Cdouble}, Ptr{Cdouble}, Cint),
               b.ptr, Cint(atm_idx - 1), Cint(l), Cint(length(ex)), ex, co, Cint(is_raw))
    rc != 0 && error("add_shell! failed")
    return nothing
end

function set_mcp_local!(b::Builder, atm_idx::Integer, z_eff::Real,
                        n_power::AbstractVector{<:Integer},
                        coeff::AbstractVector{<:Real},
                        alpha::AbstractVector{<:Real})
    np = Cint.(n_power); co = Float64.(coeff); al = Float64.(alpha)
    rc = ccall((:gint_ffi_builder_set_mcp_local, libgint_c), Cint,
               (Ptr{Cvoid}, Cint, Cdouble, Cint, Ptr{Cint}, Ptr{Cdouble}, Ptr{Cdouble}),
               b.ptr, Cint(atm_idx - 1), Float64(z_eff), Cint(length(np)), np, co, al)
    rc != 0 && error("set_mcp_local! failed")
    return nothing
end

function add_mcp_core!(b::Builder, atm_idx::Integer, l::Integer, b_shift::Real,
                       exp::AbstractVector{<:Real}, coef::AbstractVector{<:Real})
    ex = Float64.(exp); co = Float64.(coef)
    rc = ccall((:gint_ffi_builder_add_mcp_core, libgint_c), Cint,
               (Ptr{Cvoid}, Cint, Cint, Cdouble, Cint, Ptr{Cdouble}, Ptr{Cdouble}),
               b.ptr, Cint(atm_idx - 1), Cint(l), Float64(b_shift), Cint(length(ex)), ex, co)
    rc != 0 && error("add_mcp_core! failed")
    return nothing
end

function build!(b::Builder)
    p = ccall((:gint_ffi_builder_finish, libgint_c), Ptr{Cvoid}, (Ptr{Cvoid},), b.ptr)
    b.ptr = C_NULL
    p == C_NULL && error(last_error(b.sess))
    return System(b.sess, p)
end

# ---- High-Symmetry & Linear Layer ----

mutable struct SymSpace
    sys::System
    ptr::Ptr{Cvoid}
    function SymSpace(sys::System, ptr::Ptr{Cvoid})
        sp = new(sys, ptr)
        finalizer(close, sp)
        return sp
    end
end

function Base.close(sp::SymSpace)
    if sp.ptr != C_NULL
        ccall((:gint_ffi_sym_destroy, libgint_c), Cvoid, (Ptr{Cvoid},), sp.ptr)
        sp.ptr = C_NULL
    end
end

mutable struct SymX2e
    ptr::Ptr{Cvoid}
    n_quartets_w::Int
    n_quartets_eval::Int
    function SymX2e(ptr::Ptr{Cvoid}, nw::Int, ne::Int)
        x = new(ptr, nw, ne)
        finalizer(close, x)
        return x
    end
end

function Base.close(x::SymX2e)
    if x.ptr != C_NULL
        ccall((:gint_ffi_x2e_destroy, libgint_c), Cvoid, (Ptr{Cvoid},), x.ptr)
        x.ptr = C_NULL
    end
end

function symmetry(sys::System, group_name::AbstractString)
    p = ccall((:gint_ffi_sym_create, libgint_c), Ptr{Cvoid},
              (Ptr{Cvoid}, Ptr{Cvoid}, Cstring),
              sys.sess.ptr, sys.ptr, String(group_name))
    p == C_NULL && error(last_error(sys.sess))
    return SymSpace(sys, p)
end

sym_nao(sp::SymSpace)  = Int(ccall((:gint_ffi_sym_nao,  libgint_c), Cint, (Ptr{Cvoid},), sp.ptr))
sym_nsh(sp::SymSpace)  = Int(ccall((:gint_ffi_sym_nsh,  libgint_c), Cint, (Ptr{Cvoid},), sp.ptr))
sym_nirr(sp::SymSpace) = Int(ccall((:gint_ffi_sym_nirr, libgint_c), Cint, (Ptr{Cvoid},), sp.ptr))

function diagnostics(sp::SymSpace)
    c = Ref{Cdouble}(0.0); i = Ref{Cdouble}(0.0); o = Ref{Cdouble}(0.0)
    ccall((:gint_ffi_sym_diagnostics, libgint_c), Cint,
          (Ptr{Cvoid}, Ref{Cdouble}, Ref{Cdouble}, Ref{Cdouble}), sp.ptr, c, i, o)
    return (comm_err_S = c[], inter_err = i[], ortho_err = o[])
end

function reduce_1e(sp::SymSpace; use_skeleton::Bool=true)
    n = sym_nsh(sp)
    S_r = zeros(Float64, n, n)
    H_r = zeros(Float64, n, n)
    res = Ref{Cdouble}(0.0)
    rc = ccall((:gint_ffi_sym_1e_reduce, libgint_c), Cint,
               (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ptr{Cdouble}, Ptr{Cdouble}, Ref{Cdouble}),
               sp.sys.sess.ptr, sp.ptr, Cint(use_skeleton), S_r, H_r, res)
    rc != 0 && error(last_error(sp.sys.sess))
    return S_r, H_r, res[]
end

function build_2e(sp::SymSpace; mode::Integer=0)
    nw = Ref{Clong}(0); ne = Ref{Clong}(0)
    p = ccall((:gint_ffi_sym_2e_build, libgint_c), Ptr{Cvoid},
              (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Ref{Clong}, Ref{Clong}),
              sp.sys.sess.ptr, sp.ptr, Cint(mode), nw, ne)
    p == C_NULL && error(last_error(sp.sys.sess))
    return SymX2e(p, Int(nw[]), Int(ne[]))
end

Base.length(x::SymX2e) = Int(ccall((:gint_ffi_x2e_count, libgint_c), Clong, (Ptr{Cvoid},), x.ptr))
trace_diag(x::SymX2e)  = Float64(ccall((:gint_ffi_x2e_trace_diag, libgint_c), Cdouble, (Ptr{Cvoid},), x.ptr))

function sym_jk(sp::SymSpace, D_ao::AbstractMatrix{<:Real}; use_skeleton::Bool=true)
    n = sym_nao(sp)
    Dm = Matrix{Float64}(D_ao)
    J  = zeros(Float64, n, n)
    K  = zeros(Float64, n, n)
    rc = ccall((:gint_ffi_sym_jk, libgint_c), Cint,
               (Ptr{Cvoid}, Ptr{Cvoid}, Ptr{Cdouble}, Cint, Ptr{Cdouble}, Ptr{Cdouble}),
               sp.sys.sess.ptr, sp.ptr, Dm, Cint(use_skeleton), J, K)
    rc != 0 && error(last_error(sp.sys.sess))
    return J, K
end

function jengine(sys::System, D::AbstractMatrix{<:Real}; sph::Bool=true, thresh::Real=1e-14)
    n  = nao(sys; sph=sph)
    Dm = Matrix{Float64}(D)
    J  = zeros(Float64, n, n)
    rc = ccall((:gint_ffi_jengine, libgint_c), Cint,
               (Ptr{Cvoid}, Ptr{Cvoid}, Cint, Cdouble, Ptr{Cdouble}, Ptr{Cdouble}),
               sys.sess.ptr, sys.ptr, Cint(sph), Float64(thresh), Dm, J)
    rc != 0 && error(last_error(sys.sess))
    return J
end

end # module Gint
