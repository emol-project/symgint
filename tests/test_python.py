#!/usr/bin/env python3
"""test_python.py -- End-to-end verification of Python ctypes FFI for libgint_c."""
import os
import sys
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(ROOT, "bindings", "python"))
from gint import Gint


def rhf_energy(sys_obj):
    S = sys_obj.ovl()
    H = sys_obj.hcore()
    n = S.shape[0]
    nocc = sys_obj.nelec // 2
    w, V = np.linalg.eigh(S)
    X = (V / np.sqrt(w)) @ V.T
    D = np.zeros((n, n))
    E_prev = 0.0
    for it in range(100):
        J, K = sys_obj.jk(D)
        F = H + 2.0 * J - K
        E = sys_obj.e_nuc + float(np.sum(D * (H + F)))
        _, Cp = np.linalg.eigh(X.T @ F @ X)
        C = X @ Cp
        Dnew = C[:, :nocc] @ C[:, :nocc].T
        if it > 2 and abs(E - E_prev) < 1e-12 and np.max(np.abs(Dnew - D)) < 1e-10:
            return E
        D = 0.6 * Dnew + 0.4 * D
        E_prev = E
    return E


def main():
    print("=== Python (ctypes) FFI Test ===")
    tables = os.path.join(ROOT, "tables")
    with Gint(tables_dir=tables) as g:
        # 1. Named H2O / STO-3G
        xyz = [[0.0, 0.0, 0.0], [0.0, 1.4304, 1.1072], [0.0, -1.4304, 1.1072]]
        h2o = g.system(["O", "H", "H"], xyz, "STO-3G")
        assert h2o.nao() == 7 and h2o.nelec == 10 and not h2o.has_mcp
        E_h2o = rhf_energy(h2o)
        print(f"  H2O / STO-3G RHF  = {E_h2o:.10f} Ha")
        assert abs(E_h2o - (-74.96295)) < 1e-3

        # Compare eri_full vs direct jk
        eri = h2o.eri_full()
        D = np.eye(h2o.nao())
        J, K = h2o.jk(D)
        J_eng = h2o.jengine(D, thresh=1e-16)
        assert np.max(np.abs(J - np.einsum("pqrs,rs->pq", eri, D))) < 1e-12
        assert np.max(np.abs(K - np.einsum("prqs,rs->pq", eri, D))) < 1e-12
        assert np.max(np.abs(J_eng - J)) < 1e-12

        # 2. C2v symmetry space & reduced 1e/2e
        sym = h2o.symmetry("C2v")
        diag = sym.diagnostics()
        S_r, H_r, res_h = sym.reduce_1e(use_skeleton=True)
        x2e = sym.build_2e(mode=0)
        print(f"  H2O C2v: nsh={sym.nsh}, res_h={res_h:.2e}, x2e={len(x2e)}, trace={x2e.trace_diag():.8f}")
        assert res_h < 1e-11 and diag["comm_err_S"] < 1e-11 and diag["ortho_err"] < 1e-11

        # 3. Mixed builder with synthetic DEMO-MCP (CO: C=DEMO-MCP, O=all-electron)
        bm = g.builder()
        bm.add_atom(6, [0.0, 0.0, 0.0], basis="STO-3G", mcp="DEMO-MCP")
        bm.add_atom(8, [0.0, 0.0, 2.132], basis="STO-3G", mcp="none")
        co = bm.build()
        assert co.has_mcp and co.nelec == 12
        E_co = rhf_energy(co)
        print(f"  CO / DEMO-MCP RHF = {E_co:.10f} Ha")
        assert np.isfinite(E_co)

        # 4. Explicit builder (H2 / STO-3G)
        b = g.builder()
        e1 = [3.42525091, 0.62391373, 0.16885540]
        c1 = [0.15432897, 0.53532814, 0.44463454]
        a0 = b.add_atom(1, [0.0, 0.0, 0.0])
        b.add_shell(a0, 0, e1, c1, is_raw=True)
        a1 = b.add_atom(1, [0.0, 0.0, 1.4])
        b.add_shell(a1, 0, e1, c1, is_raw=True)
        h2 = b.build()
        E_h2 = rhf_energy(h2)
        err_h2 = abs(E_h2 - (-1.116714325))
        print(f"  Explicit H2 RHF   = {E_h2:.10f} Ha (err={err_h2:.2e})")
        assert err_h2 < 1e-6

    print("  [PASS] Python FFI all checks passed")


if __name__ == "__main__":
    main()
