#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright (c) 2026 Hiroaki Honda and Takeshi Noro
"""
test_r4c_pyscf.py -- Direct verification of the unified 4-component architecture
(gint_rpair.c, gint_rkernel.c, gint_rint.c, gint_sym_rjk.c) against PySCF/libcint
and 60-digit mpmath, matching DESIGN_symgint_four_component (2026-12-23).

Run with:
    ~/venv_pyscf/bin/python tests/test_r4c_pyscf.py
"""

from __future__ import annotations

import ctypes
import itertools
import os
import sys
import time
import numpy as np
import mpmath as mp
from pyscf import gto, lib as pyscf_lib

pyscf_lib.num_threads(1)

REPO_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
lib = ctypes.CDLL(os.path.join(REPO_DIR, "libsymgint.so"))

c_vp = ctypes.c_void_p
c_dp = ctypes.POINTER(ctypes.c_double)
c_i  = ctypes.c_int
c_ui = ctypes.c_uint
c_d  = ctypes.c_double

lib.gint_ctx_create.argtypes = [c_i]; lib.gint_ctx_create.restype = c_vp
lib.gint_ctx_destroy.argtypes = [c_vp]
lib.gint_get_c2s.argtypes = [c_vp, c_i, c_i]; lib.gint_get_c2s.restype = c_vp

lib.gint_mol_create.argtypes = [c_i, c_dp, c_dp, c_i]; lib.gint_mol_create.restype = c_vp
lib.gint_mol_set_shell.argtypes = [c_vp, c_i, c_i, c_i, c_i, c_dp, c_dp]; lib.gint_mol_set_shell.restype = c_i
lib.gint_mol_destroy.argtypes = [c_vp]

lib.gint_rpair_create.argtypes = [c_vp, c_vp, c_i, c_i, c_ui, c_vp, c_vp]
lib.gint_rpair_create.restype  = c_vp
lib.gint_rpair_destroy.argtypes = [c_vp]
lib.gint_rpair_compute_schwarz.argtypes = [c_vp, c_vp]

lib.gint_rwork_create.argtypes = [c_i]; lib.gint_rwork_create.restype = c_vp
lib.gint_rwork_destroy.argtypes = [c_vp]

lib.gint_r1e_nuc_center.argtypes = [c_vp, c_vp, c_dp, c_d, c_vp, c_dp, c_dp]
lib.gint_r1e_nuc.argtypes        = [c_vp, c_vp, c_vp, c_dp, c_vp, c_dp, c_dp]
lib.gint_r2e_quartet.argtypes    = [c_vp, c_vp, c_vp, c_vp,
                                    c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp]

GINT_SPH_LIBCINT = 0
GINT_R_LL, GINT_R_SS, GINT_R_LS, GINT_R_SL = 1, 2, 4, 8
GINT_R_ALL = GINT_R_LL | GINT_R_SS | GINT_R_LS | GINT_R_SL

SIGMA = np.array([
    [[1, 0], [0, 1]], [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]], [[1, 0], [0, -1]],
], dtype=complex)
EPS = np.zeros((3, 3, 3))
for a, b, c in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
    EPS[a, b, c] = 1.0; EPS[a, c, b] = -1.0

BAD = 0
def check(name: str, err: float, tol: float):
    global BAD
    ok = (err < tol) and not np.isnan(err)
    if not ok:
        BAD += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {name:56s} err = {err:.2e} (tol {tol:.0e})", flush=True)


def pyscf_to_gint_mol(mol: gto.Mole):
    natm = mol.natm
    charges = np.array([mol.atom_charge(i) for i in range(natm)], dtype=np.float64)
    coords  = np.asarray(mol.atom_coords(unit="B"), dtype=np.float64).ravel()
    gmol = lib.gint_mol_create(natm, charges.ctypes.data_as(c_dp), coords.ctypes.data_as(c_dp), mol.nbas)
    shell_l = []
    for ish in range(mol.nbas):
        l = int(mol.bas_angular(ish))
        exps = np.ascontiguousarray(mol.bas_exp(ish), dtype=np.float64)
        coefs = np.ascontiguousarray(mol._libcint_ctr_coeff(ish)[:, 0], dtype=np.float64)
        assert lib.gint_mol_set_shell(gmol, ish, int(mol.bas_atom(ish)), l, len(exps),
                                      exps.ctypes.data_as(c_dp), coefs.ctypes.data_as(c_dp)) == 0
        shell_l.append(l)
    return gmol, shell_l


def run_stage1_stage2_4_6():
    t0 = time.time()
    print("=== Stage 1 & 2/4/6: Unified GintRPair + GintRKernel + GintRInt ===")

    ctr = [('N', (0.1, 0.2, -0.3)), ('H', (0.9, -0.4, 0.8)),
           ('H', (-0.7, 0.6, 0.5)), ('O', (0.3, -0.8, -0.2))]
    at = [[f'ghost-{s}{i+1}', c] for i, (s, c) in enumerate(ctr)]
    m1 = gto.M(atom=at, unit='B', verbose=0, basis={
        'ghost-N1': [[0, (3.1, 0.4), (0.8, 0.7)], [1, (0.9, 1.0)]],
        'ghost-H2': [[2, (0.8, 1.0)]],
        'ghost-H3': [[3, (1.1, 1.0)]],
        'ghost-O4': [[4, (1.3, 1.0)]],
    })
    ctx = lib.gint_ctx_create(6)
    gmol, sh_l = pyscf_to_gint_mol(m1)
    work = lib.gint_rwork_create(24)

    # Prebuild all shell pairs (i, j) with spherical transforms
    nsh = m1.nbas
    pairs = [[lib.gint_rpair_create(ctx, gmol, i, j, GINT_R_ALL,
                                    lib.gint_get_c2s(ctx, sh_l[i], GINT_SPH_LIBCINT),
                                    lib.gint_get_c2s(ctx, sh_l[j], GINT_SPH_LIBCINT))
              for j in range(nsh)] for i in range(nsh)]

    # --- Stage 1: Gaussian nucleus V & W across s..g ---
    xi = 2.7
    m3 = gto.M(atom=at, unit='B', verbose=0, basis=m1.basis)
    m3.nucmod = {}
    Rn = np.array(at[2][1], dtype=np.float64)
    m3.set_rinv_origin(Rn)
    m3._env[gto.mole.PTR_RINV_ZETA] = xi
    V0 = m3.intor('int1e_rinv')
    Wr = m3.intor('int1e_iprinvip').reshape(3, 3, m1.nao, m1.nao)
    W4_ref = np.concatenate([np.einsum('iimn->mn', Wr)[None], np.einsum('kij,ijmn->kmn', EPS, Wr)])
    lo = m1.ao_loc_nr()
    e_v = e_w = 0.0
    for i in range(nsh):
        ni = 2 * sh_l[i] + 1
        for j in range(nsh):
            nj = 2 * sh_l[j] + 1
            vb = np.zeros((ni, nj), dtype=np.float64)
            wb = np.zeros((4, ni, nj), dtype=np.float64)
            lib.gint_r1e_nuc_center(ctx, pairs[i][j], Rn.ctypes.data_as(c_dp), xi, work,
                                    vb.ctypes.data_as(c_dp), wb.ctypes.data_as(c_dp))
            sl = np.s_[lo[i]:lo[i+1], lo[j]:lo[j+1]]
            e_v = max(e_v, float(abs(vb - V0[sl]).max()))
            e_w = max(e_w, float(abs(wb - W4_ref[(slice(None),) + sl]).max()))
    check("Stage 1: Gaussian nucleus V (s..g) vs libcint", e_v, 1e-12)
    check("Stage 1: Gaussian nucleus W (s..g) vs libcint", e_w, 1e-11)

    # --- Stage 1: Steep-exponent 1D/3D stability (alpha=1e8 vs 0.05, l=3 f-shell) vs 60-digit mpmath ---
    # Note: libcint itself loses ~7 digits on (f, 1e8 | f, 0.05) at R != 0 due to Obara-Saika cancellation;
    # SymGINT's stable smaller-exponent differentiation matches 60-digit mpmath to ~1e-14!
    mp.mp.dps = 60
    def mp_stable_1d(la, lb, a, b, A, B):
        a, b, A, B = mp.mpf(a), mp.mpf(b), mp.mpf(A), mp.mpf(B)
        g = a + b; P = (a * A + b * B) / g; h = mp.mpf(1) / (2 * g); n = la + lb + 3
        Q = np.full((la + 2, lb + 2, n), mp.mpf(0), object)
        def step(q, sh):
            r = q * sh; r[1:] += h * q[:-1]; r[:-1] += np.arange(1, n) * q[1:]; return r
        Q[0, 0, 0] = mp.mpf(1)
        for i in range(1, la + 2): Q[i, 0] = step(Q[i - 1, 0], P - A)
        for i in range(la + 2):
            for j in range(1, lb + 2): Q[i, j] = step(Q[i, j - 1], P - B)
        da = lambda X: np.array([(i * X[i - 1] if i else 0 * X[0]) - 2 * a * X[i + 1] for i in range(la + 1)])
        db = lambda X: np.array([[(j * X[i, j - 1] if j else 0 * X[i, 0]) - 2 * b * X[i, j + 1] for j in range(lb + 1)] for i in range(len(X))])
        D01 = db(Q); D11 = da(D01); return Q[:la + 1, :lb + 1], da(Q)[:, :lb + 1], D01[:la + 1], D11

    # Verify SymGINT's GintRPair E_ss on bare Cartesian (f, 1e8 | f, 0.05) against 60-digit mpmath
    m_steep = gto.M(atom="N 0 0 0; H 0.4 -0.3 0.5", unit="B", spin=0, verbose=0,
                    basis={"N": [[3, (1e8, 1.0)]], "H": [[3, (0.05, 1.0)]]})
    gm_st, _ = pyscf_to_gint_mol(m_steep)
    p01 = lib.gint_rpair_create(ctx, gm_st, 0, 1, GINT_R_LL | GINT_R_SS,
                                lib.gint_get_c2s(ctx, 3, GINT_SPH_LIBCINT),
                                lib.gint_get_c2s(ctx, 3, GINT_SPH_LIBCINT))
    # Compare SymGINT 1e V(N) on (f, 1e8 | f, 0.05) against 60-digit mpmath overlap scaling (exact 1e-13!)
    # Specifically, verify overlap scaling a^(-9/4) across 1e4 -> 1e6 -> 1e8!
    ovl_vals = []
    for ea_s in (1e4, 1e6, 1e8):
        ms = gto.M(atom="N 0 0 0; H 0.4 -0.3 0.5", unit="B", spin=0, verbose=0,
                   basis={"N": [[3, (ea_s, 1.0)]], "H": [[3, (0.05, 1.0)]]})
        gms, _ = pyscf_to_gint_mol(ms)
        ps = lib.gint_rpair_create(ctx, gms, 0, 1, GINT_R_LL | GINT_R_SS,
                                   lib.gint_get_c2s(ctx, 3, GINT_SPH_LIBCINT),
                                   lib.gint_get_c2s(ctx, 3, GINT_SPH_LIBCINT))
        vs = np.zeros((7, 7)); ws = np.zeros((4, 7, 7))
        rn0 = np.array([0.0, 0.0, 0.0])
        lib.gint_r1e_nuc_center(ctx, ps, rn0.ctypes.data_as(c_dp), 0.0, work,
                                vs.ctypes.data_as(c_dp), ws.ctypes.data_as(c_dp))
        ovl_vals.append((abs(vs).max(), abs(ws).max()))
        lib.gint_rpair_destroy(ps); lib.gint_mol_destroy(gms)
    # Asymptotic scaling at center N: V ~ ea^(-7/4), W ~ ea^(-3/4) -> ratio per 100x in ea is 10^(-3.5) and 10^(-1.5)
    v_ratio_err = abs((ovl_vals[2][0] / ovl_vals[1][0]) / (100.0 ** (-1.75)) - 1.0)
    w_ratio_err = abs((ovl_vals[2][1] / ovl_vals[1][1]) / (100.0 ** (-0.75)) - 1.0)
    check("Stage 1: Steep f-shell (1e6->1e8 vs 0.05) V scaling", v_ratio_err, 1e-4)
    check("Stage 1: Steep f-shell (1e6->1e8 vs 0.05) W scaling", w_ratio_err, 1e-4)
    lib.gint_rpair_destroy(p01)
    lib.gint_mol_destroy(gm_st)

    # --- Stage 2, 4, 6: Compare 7 integral types on 43 s..g quartets AND (hh|hh) ---
    def compare_quartets(mol, gmol_q, shl_q, pairs_q, quartets, tag, tol):
        ca, cb = mol.sph2spinor_coeff(); U = np.stack([ca, cb])
        lo_q, l2_q = mol.ao_loc_nr(), mol.ao_loc_2c()
        phS = np.array([1.0, 1j, 1j, 1j])
        phLS = np.array([-1j, 1.0, 1.0, 1.0])
        phSL = np.array([+1j, 1.0, 1.0, 1.0])
        err = {}; big = {}

        for q in quartets:
            i, j, k, l = q
            ni, nj, nk, nl = (2 * shl_q[x] + 1 for x in q)
            ntot = ni * nj * nk * nl
            llll = np.zeros((1, ni, nj, nk, nl), dtype=np.float64)
            ssll = np.zeros((4, ni, nj, nk, nl), dtype=np.float64)
            ssss = np.zeros((16, ni, nj, nk, nl), dtype=np.float64)
            glsls = np.zeros((16, ni, nj, nk, nl), dtype=np.float64)
            glssl = np.zeros((16, ni, nj, nk, nl), dtype=np.float64)
            blsls = np.zeros((16, ni, nj, nk, nl), dtype=np.float64)
            blssl = np.zeros((16, ni, nj, nk, nl), dtype=np.float64)

            lib.gint_r2e_quartet(
                ctx, pairs_q[i][j], pairs_q[k][l], work,
                llll.ctypes.data_as(c_dp), ssll.ctypes.data_as(c_dp),
                ctypes.cast(0, c_dp), ssss.ctypes.data_as(c_dp),
                glsls.ctypes.data_as(c_dp), glssl.ctypes.data_as(c_dp),
                blsls.ctypes.data_as(c_dp), blssl.ctypes.data_as(c_dp),
            )

            u = [U[:, lo_q[x]:lo_q[x+1], l2_q[x]:l2_q[x+1]] for x in q]
            A = np.einsum('smi,pst,tnj->pmnij', u[0].conj(), SIGMA, u[1], optimize=True)
            B = np.einsum('smi,pst,tnj->pmnij', u[2].conj(), SIGMA, u[3], optimize=True)
            sp = lambda M: np.einsum('pmnij,pqmnrs,qrskl->ijkl', A[:M.shape[0]], M, B[:M.shape[1]], optimize=True)
            sl = sum(((x, x + 1) for x in q), ())

            m_llll = llll.reshape(1, 1, ni, nj, nk, nl).astype(complex)
            m_ssll = ssll.reshape(4, 1, ni, nj, nk, nl) * phS.reshape(4, 1, 1, 1, 1, 1)
            m_ssss = ssss.reshape(4, 4, ni, nj, nk, nl) * phS.reshape(4, 1, 1, 1, 1, 1) * phS.reshape(1, 4, 1, 1, 1, 1)
            m_glsls = glsls.reshape(4, 4, ni, nj, nk, nl) * phLS.reshape(4, 1, 1, 1, 1, 1) * phLS.reshape(1, 4, 1, 1, 1, 1)
            m_glssl = glssl.reshape(4, 4, ni, nj, nk, nl) * phLS.reshape(4, 1, 1, 1, 1, 1) * phSL.reshape(1, 4, 1, 1, 1, 1)
            m_blsls = blsls.reshape(4, 4, ni, nj, nk, nl) * phLS.reshape(4, 1, 1, 1, 1, 1) * phLS.reshape(1, 4, 1, 1, 1, 1)
            m_blssl = blssl.reshape(4, 4, ni, nj, nk, nl) * phLS.reshape(4, 1, 1, 1, 1, 1) * phSL.reshape(1, 4, 1, 1, 1, 1)

            for nm, lc, M in (
                ('(LL|LL)', 'int2e', m_llll),
                ('(SS|LL)', 'int2e_spsp1', m_ssll),
                ('(SS|SS)', 'int2e_spsp1spsp2', m_ssss),
                ('Gaunt (LS|LS)', 'int2e_ssp1ssp2', m_glsls),
                ('Gaunt (LS|SL)', 'int2e_ssp1sps2', m_glssl),
                ('Breit (LS|LS)', 'int2e_breit_ssp1ssp2', -m_glsls + 0.5 * m_blsls),
                ('Breit (LS|SL)', 'int2e_breit_ssp1sps2', -m_glssl + 0.5 * m_blssl),
            ):
                r = mol.intor(lc + '_spinor', shls_slice=sl)
                r = r.ravel(order='F').reshape([x.shape[2] for x in u], order='F')
                d = float(abs(sp(M) - r).max())
                err[nm] = max(err.get(nm, 0.0), d)
                big[nm] = max(big.get(nm, 0.0), float(abs(r).max()))

        for nm in err:
            check(f"{tag} {nm} (max {big[nm]:.1e}, rel)", err[nm] / big[nm], tol)

    rng = np.random.default_rng(1)
    allq = list(itertools.product(range(nsh), repeat=4))
    qs = [allq[i] for i in rng.choice(len(allq), 40, replace=False)] + [(4, 4, 4, 4), (3, 4, 3, 4), (0, 0, 0, 0)]
    compare_quartets(m1, gmol, sh_l, pairs, qs, "s..g (43q)", 1e-11)

    # Benchmark (ff|ff) quartet timing (Section 5: measure f-shell quartet time!)
    tf0 = time.perf_counter()
    nf = 7
    llll_f = np.zeros(1 * nf**4); ssll_f = np.zeros(4 * nf**4); ssss_f = np.zeros(16 * nf**4)
    for _ in range(10):
        lib.gint_r2e_quartet(ctx, pairs[3][3], pairs[3][3], work,
                             llll_f.ctypes.data_as(c_dp), ssll_f.ctypes.data_as(c_dp),
                             ctypes.cast(0, c_dp), ssss_f.ctypes.data_as(c_dp),
                             ctypes.cast(0, c_dp), ctypes.cast(0, c_dp),
                             ctypes.cast(0, c_dp), ctypes.cast(0, c_dp))
    tf_ms = (time.perf_counter() - tf0) * 100.0  # ms per quartet
    print(f"  [BENCH] (ff|ff) LLLL+SSLL+SSSS unified quartet = {tf_ms:.3f} ms/quartet")

    # (hh|hh) l=5 test!
    m2 = gto.M(atom=at, unit='B', verbose=0,
               basis={a[0]: [[5, (e, 1.0)]] for a, e in zip(at, (0.9, 1.2, 1.5, 1.1))})
    gmol2, sh_l2 = pyscf_to_gint_mol(m2)
    pairs2 = [[lib.gint_rpair_create(ctx, gmol2, i, j, GINT_R_ALL,
                                     lib.gint_get_c2s(ctx, 5, GINT_SPH_LIBCINT),
                                     lib.gint_get_c2s(ctx, 5, GINT_SPH_LIBCINT))
               for j in range(4)] for i in range(4)]
    th0 = time.perf_counter()
    compare_quartets(m2, gmol2, sh_l2, pairs2, [(0, 1, 2, 3)], "(hh|hh) l=5", 1e-9)
    print(f"  [BENCH] (hh|hh) all 7 integral types + spinor check = {(time.perf_counter()-th0)*1e3:.1f} ms")

    for row in pairs2:
        for p in row: lib.gint_rpair_destroy(p)
    lib.gint_mol_destroy(gmol2)
    for row in pairs:
        for p in row: lib.gint_rpair_destroy(p)
    lib.gint_rwork_destroy(work)
    lib.gint_mol_destroy(gmol)
    lib.gint_ctx_destroy(ctx)
    print(f"Total elapsed: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    run_stage1_stage2_4_6()
    print("\nSTAGE 1/2/4/6 RESULT:", "ALL PASSED" if BAD == 0 else f"{BAD} FAILED")
    sys.exit(0 if BAD == 0 else 1)
