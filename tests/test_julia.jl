# test_julia.jl -- End-to-end verification of Julia ccall FFI for libgint_c.
# Run: julia tests/test_julia.jl

using LinearAlgebra

include(joinpath(@__DIR__, "..", "bindings", "julia", "Gint.jl"))
using .Gint

function rhf_energy(sys::Gint.System)
    S = Gint.ovl(sys)
    H = Gint.hcore(sys)
    n = size(S, 1)
    nocc = Gint.nelec(sys) ÷ 2
    ev = eigen(Symmetric(S))
    X = (ev.vectors ./ sqrt.(ev.values)') * ev.vectors'
    D = zeros(n, n)
    E_prev = 0.0
    E = 0.0
    for it in 1:100
        J, K = Gint.jk(sys, D)
        F = H + 2.0 * J - K
        E = Gint.e_nuc(sys) + sum(D .* (H + F))
        C = X * eigen(Symmetric(X' * F * X)).vectors
        Dnew = C[:, 1:nocc] * C[:, 1:nocc]'
        if it > 2 && abs(E - E_prev) < 1e-12 && maximum(abs.(Dnew - D)) < 1e-10
            return E
        end
        D = 0.6 * Dnew + 0.4 * D
        E_prev = E
    end
    return E
end

println("=== Julia (ccall) FFI Test ===")
tables = normpath(joinpath(@__DIR__, "..", "tables"))
g = Gint.Session(tables)

# 1. One-line named H2O / STO-3G
xyz = [0.0 0.0 0.0; 0.0 1.4304 -1.4304; 0.0 1.1072 1.1072]
h2o = Gint.system(g, ["O", "H", "H"], xyz, "STO-3G")
@assert Gint.nao(h2o) == 7 && Gint.nelec(h2o) == 10 && !Gint.has_mcp(h2o)
E_h2o = rhf_energy(h2o)
@assert abs(E_h2o - (-74.96295)) < 1e-3
println("  H2O / STO-3G RHF = ", E_h2o)

D_id = Matrix{Float64}(I, Gint.nao(h2o), Gint.nao(h2o))
J_ref, _ = Gint.jk(h2o, D_id)
J_eng    = Gint.jengine(h2o, D_id; thresh=1e-16)
@assert maximum(abs.(J_eng .- J_ref)) < 1e-12

# 2. C2v symmetry space & reduced 1e/2e
sym = Gint.symmetry(h2o, "C2v")
d = Gint.diagnostics(sym)
S_r, H_r, res_h = Gint.reduce_1e(sym; use_skeleton=true)
x2e = Gint.build_2e(sym; mode=0)
@assert res_h < 1e-11 && d.comm_err_S < 1e-11
println("  H2O C2v: res_h=", res_h, " x2e=", length(x2e), " trace=", Gint.trace_diag(x2e))

# 3. Explicit builder (H2 / STO-3G)
b = Gint.builder(g)
e1 = [3.42525091, 0.62391373, 0.16885540]
c1 = [0.15432897, 0.53532814, 0.44463454]
a1 = Gint.add_atom!(b, 1, [0.0, 0.0, 0.0])
Gint.add_shell!(b, a1, 0, e1, c1; is_raw=true)
a2 = Gint.add_atom!(b, 1, [0.0, 0.0, 1.4])
Gint.add_shell!(b, a2, 0, e1, c1; is_raw=true)
h2 = Gint.build!(b)
E_h2 = rhf_energy(h2)
@assert abs(E_h2 - (-1.116714325)) < 1e-6
println("  Explicit H2 RHF  = ", E_h2)

close(x2e); close(sym); close(h2o); close(h2); close(g)
println("  [PASS] Julia FFI all checks passed")
