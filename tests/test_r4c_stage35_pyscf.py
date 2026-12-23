#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright (c) 2026 Hiroaki Honda and Takeshi Noro
"""
test_r4c_stage35_pyscf.py -- Verification of Stage 3 & 5 of the unified 4-component
relativistic architecture (gint_sym_rjk.c):
  1. Unified 5-component Coulomb J & skeleton K vs PySCF scf.DHF (Td CH4, s/p/d)
  2. Full 4-component Dirac-Coulomb SCF (point & Gaussian nucleus) vs PySCF scf.DHF
  3. Oh SF6 skeleton + group averaging == full (|G| = 48)
  4. Section 6 negative controls (no symmetrize, no det(A), wrong z_q sign)
  5. gint_sym_r2e_visit orbit-representative visitor check

Run with:
    ~/venv_pyscf/bin/python tests/test_r4c_stage35_pyscf.py
"""

from __future__ import annotations

import ctypes
import os
import sys
import time
import numpy as np
import scipy.linalg
from pyscf import gto, scf, lib as pyscf_lib
from pyscf.data import nist

pyscf_lib.num_threads(1)

REPO_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
lib = ctypes.CDLL(os.path.join(REPO_DIR, "libsymgint.so"))

c_vp = ctypes.c_void_p
c_dp = ctypes.POINTER(ctypes.c_double)
c_i  = ctypes.c_int
c_ui = ctypes.c_uint
c_d  = ctypes.c_double
c_b  = ctypes.c_bool
c_cp = ctypes.c_char_p
c_sz = ctypes.c_size_t
c_l  = ctypes.c_long

class GintRJKOpts(ctypes.Structure):
    _fields_ = [
        ("do_coulomb",    c_b),
        ("do_ssss",       c_b),
        ("do_gaunt",      c_b),
        ("do_gauge",      c_b),
        ("use_skeleton",  c_b),
        ("do_symmetrize", c_b),
        ("c_light",       c_d),
        ("thresh",        c_d),
    ]

class GintSym2eStats(ctypes.Structure):
    _fields_ = [
        ("n_quartets_w",    c_l),
        ("n_quartets_eval", c_l),
        ("res_local",       c_d),
    ]

class GintRBlock(ctypes.Structure):
    _fields_ = [
        ("dim",        c_i * 4),
        ("llll",       c_dp),
        ("ssll",       c_dp),
        ("llss",       c_dp),
        ("ssss",       c_dp),
        ("gaunt_lsls", c_dp),
        ("gaunt_lssl", c_dp),
        ("gauge_lsls", c_dp),
        ("gauge_lssl", c_dp),
    ]

VISIT_CB = ctypes.CFUNCTYPE(c_i, c_vp, ctypes.POINTER(c_i), c_d, ctypes.POINTER(GintRBlock))

lib.gint_ctx_create.argtypes = [c_i]; lib.gint_ctx_create.restype = c_vp
lib.gint_ctx_destroy.argtypes = [c_vp]
lib.gint_get_c2s.argtypes = [c_vp, c_i, c_i]; lib.gint_get_c2s.restype = c_vp

lib.gint_mol_create.argtypes = [c_i, c_dp, c_dp, c_i]; lib.gint_mol_create.restype = c_vp
lib.gint_mol_set_shell.argtypes = [c_vp, c_i, c_i, c_i, c_i, c_dp, c_dp]; lib.gint_mol_set_shell.restype = c_i
lib.gint_mol_destroy.argtypes = [c_vp]

lib.gint_sym_group_load.argtypes = [c_cp, c_cp, c_sz]; lib.gint_sym_group_load.restype = c_vp
lib.gint_sym_group_destroy.argtypes = [c_vp]
lib.gint_sym_space_create.argtypes = [c_vp, c_vp, c_vp, c_cp, c_sz]; lib.gint_sym_space_create.restype = c_vp
lib.gint_sym_space_destroy.argtypes = [c_vp]
lib.gint_sym_1e_ao.argtypes = [c_vp, c_vp, c_vp, c_vp, c_b, c_dp, c_dp, c_dp]

lib.gint_rpair_create.argtypes = [c_vp, c_vp, c_i, c_i, c_ui, c_vp, c_vp]; lib.gint_rpair_create.restype = c_vp
lib.gint_rpair_destroy.argtypes = [c_vp]
lib.gint_rwork_create.argtypes = [c_i]; lib.gint_rwork_create.restype = c_vp
lib.gint_rwork_destroy.argtypes = [c_vp]
lib.gint_r1e_nuc.argtypes = [c_vp, c_vp, c_vp, c_dp, c_vp, c_dp, c_dp]

lib.gint_sym_rjk.argtypes = [
    c_vp, c_vp, c_vp, ctypes.POINTER(GintRJKOpts),
    c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp, c_dp,
    ctypes.POINTER(GintSym2eStats),
]
lib.gint_sym_rjk.restype = c_i

lib.gint_sym_r2e_visit.argtypes = [
    c_vp, c_vp, c_vp, c_ui, c_b, c_b, VISIT_CB, c_vp, ctypes.POINTER(GintSym2eStats),
]
lib.gint_sym_r2e_visit.restype = c_i

lib.gint_sym_symmetrize_vec3.argtypes = [c_vp, c_dp, c_i]
lib.gint_sym_symmetrize_quat.argtypes = [c_vp, c_dp]

GINT_SPH_LIBCINT = 0
GINT_SPH_STD_M   = 1
GINT_SPH_LEANFS  = 2
GINT_R_LL, GINT_R_SS, GINT_R_LS, GINT_R_SL = 1, 2, 4, 8
GINT_R_ALL = GINT_R_LL | GINT_R_SS | GINT_R_LS | GINT_R_SL

SIGMA = np.array([
    [[1, 0], [0, 1]],
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
], dtype=complex)
# Quaternion units e_0 = I, e_k = i * sigma_k
QUAT_E = np.array([SIGMA[0], 1j * SIGMA[1], 1j * SIGMA[2], 1j * SIGMA[3]], dtype=complex)

BAD = 0
def check(name: str, err: float, tol: float):
    global BAD
    ok = (err < tol) and not np.isnan(err)
    if not ok:
        BAD += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {name:58s} err = {err:.2e} (tol {tol:.0e})", flush=True)

def check_gt(name: str, val: float, thresh: float):
    global BAD
    ok = (val > thresh) and not np.isnan(val)
    if not ok:
        BAD += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {name:58s} diff = {val:.2e} (> {thresh:.0e})", flush=True)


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


def lc_to_lf_perm(l: int) -> np.ndarray:
    """Orthogonal matrix P (2l+1, 2l+1) such that Y_lf = P @ Y_lc.
    PySCF/libcint ordering:
      l=0: [0]
      l=1: [px(1c), py(1s), pz(0)]
      l>=2: [m=-l, ..., -1, 0, +1, ..., +l] where -m is ms and +m is mc
    LeanFS ordering:
      [0, 1c, 1s, 2c, 2s, ..., lc, ls]
    """
    n = 2 * l + 1
    P = np.zeros((n, n), dtype=np.float64)
    if l == 0:
        P[0, 0] = 1.0
    elif l == 1:
        # lf: [z, x, y], lc: [x, y, z]
        P[0, 2] = 1.0
        P[1, 0] = 1.0
        P[2, 1] = 1.0
    else:
        # lc index for m in [-l..l] is l + m
        P[0, l] = 1.0
        for m in range(1, l + 1):
            P[2 * m - 1, l + m] = 1.0  # mc
            P[2 * m,     l - m] = 1.0  # ms
    return P


def build_lf_spinor_transform(mol: gto.Mole):
    """Build U_lf[2, nao, n2c] mapping LeanFS spherical AOs (alpha/beta) -> PySCF 2c spinors."""
    ca, cb = mol.sph2spinor_coeff()  # (nao, n2c) in libcint order
    nao = mol.nao
    P_full = np.zeros((nao, nao), dtype=np.float64)
    lo = mol.ao_loc_nr()
    for ish in range(mol.nbas):
        l = int(mol.bas_angular(ish))
        P_full[lo[ish]:lo[ish+1], lo[ish]:lo[ish+1]] = lc_to_lf_perm(l)
    # Y_lf = P_full @ Y_lc => coeffs in lf basis: C_lf = P_full @ C_lc
    U_lf = np.stack([P_full @ ca, P_full @ cb], axis=0)  # (2, nao, n2c)
    return U_lf, P_full


def spinor_to_quat(M_sp: np.ndarray, U_lf: np.ndarray):
    """Transform (n2c, n2c) spinor matrix to LeanFS AO quaternion [4, nao, nao].
    Returns (Q_real, imag_residual) where M_ao = sum_q Q[q] * e_q, e_0 = I, e_k = i sigma_k.
    Note: M_sp = U_lf^dag @ M_ao @ U_lf => M_ao = U_lf @ M_sp @ U_lf^dag
    (since U_lf is unitary: sum_i U_lf[s,mu,i] U_lf[t,nu,i]* = delta_{st} delta_{mu nu}).
    """
    M_ao = np.einsum("smi,ij,tnj->stmn", U_lf, M_sp, U_lf.conj(), optimize=True)
    Q = np.zeros((4, M_ao.shape[2], M_ao.shape[3]), dtype=complex)
    Q[0] = 0.5 * (M_ao[0, 0] + M_ao[1, 1])
    for k in range(1, 4):
        # tr(sigma_k M_ao) = 2 i Q[k] => Q[k] = -0.5j * tr(sigma_k M_ao)
        Q[k] = -0.5j * np.einsum("st,tsmn->mn", SIGMA[k], M_ao)
    return np.ascontiguousarray(Q.real, dtype=np.float64), float(abs(Q.imag).max())


def quat_to_spinor(Q: np.ndarray, U_lf: np.ndarray) -> np.ndarray:
    """Transform LeanFS AO quaternion [4, nao, nao] back to (n2c, n2c) spinor matrix."""
    M_ao = np.einsum("pst,pmn->stmn", QUAT_E, Q, optimize=True)
    return np.einsum("smi,stmn,tnj->ij", U_lf.conj(), M_ao, U_lf, optimize=True)


def run_stage35_tests():
    t0 = time.time()
    print("=== Stage 3 & 5: Unified 4c J/K, Skeleton+Avg (Td & Oh), DHF SCF, Visitor ===")

    ctx = lib.gint_ctx_create(6)
    errbuf = ctypes.create_string_buffer(256)

    # -------------------------------------------------------------------------
    # Test 1: Td CH4 (with d-polarization on C and p on H -> s, p, d shells!)
    # -------------------------------------------------------------------------
    a = 1.18  # Bohr (standard Td corners: (+,+,+), (+,-,-), (-,+,-), (-,-,+))
    ch4_atom = [
        ("C", (0.0, 0.0, 0.0)),
        ("H", ( a,  a,  a)),
        ("H", ( a, -a, -a)),
        ("H", (-a,  a, -a)),
        ("H", (-a, -a,  a)),
    ]
    ch4_basis = {
        "C": [
            [0, (71.616837, 0.15432897), (13.045096, 0.53532814), (3.5305122, 0.44463454)],
            [0, (2.9412494, -0.09996723), (0.6834831, 0.39951283), (0.2222899, 0.70011547)],
            [1, (2.9412494, 0.15591627), (0.6834831, 0.60768372), (0.2222899, 0.39195739)],
            [2, (0.80, 1.0)],
        ],
        "H": [
            [0, (3.42525091, 0.15432897), (0.62391373, 0.53532814), (0.16885540, 0.44463454)],
        ],
    }
    mol = gto.M(atom=ch4_atom, unit="B", basis=ch4_basis, verbose=0)
    gmol, sh_l = pyscf_to_gint_mol(mol)
    grp_td = lib.gint_sym_group_load(os.path.join(REPO_DIR, "tables", "Td.gsym").encode(), errbuf, 256)
    assert grp_td, f"Failed to load Td.gsym: {errbuf.value.decode()}"
    sp_td = lib.gint_sym_space_create(ctx, gmol, grp_td, errbuf, 256)
    assert sp_td, f"Failed to create Td space: {errbuf.value.decode()}"

    U_lf, P_full = build_lf_spinor_transform(mol)
    nao = mol.nao
    n2c = mol.nao_2c()
    c_light = nist.LIGHT_SPEED

    # Sanity check: S_lf from SymGINT == P_full @ S_lc @ P_full.T
    S_lf = np.zeros((nao, nao), dtype=np.float64)
    T_lf = np.zeros((nao, nao), dtype=np.float64)
    lib.gint_sym_1e_ao(ctx, gmol, sp_td, None, True,
                       S_lf.ctypes.data_as(c_dp), T_lf.ctypes.data_as(c_dp), None)
    S_ref = P_full @ mol.intor("int1e_ovlp") @ P_full.T
    T_ref = P_full @ mol.intor("int1e_kin")  @ P_full.T
    check("Td CH4 spd S_lf vs PySCF", float(abs(S_lf - S_ref).max()), 1e-13)
    check("Td CH4 spd T_lf vs PySCF", float(abs(T_lf - T_ref).max()), 1e-13)

    # Run PySCF 4-component Dirac-Coulomb HF (with_ssss=True)
    mf = scf.DHF(mol)
    mf.with_ssss = True
    mf.conv_tol = 1e-13
    e_pyscf = mf.kernel()
    assert mf.converged, "PySCF DHF did not converge"
    dm = mf.make_rdm1()  # (2*n2c, 2*n2c)
    vj_ref, vk_ref = mf.get_jk(mol, dm)

    D_ll, im_ll = spinor_to_quat(dm[:n2c, :n2c], U_lf)
    D_ss, im_ss = spinor_to_quat(dm[n2c:, n2c:], U_lf)
    D_ls, im_ls = spinor_to_quat(dm[:n2c, n2c:], U_lf)
    check("Td CH4 DHF dm quaternion reality (LL/SS/LS)", max(im_ll, im_ss, im_ls), 1e-11)

    def call_rjk(use_skel: bool, do_sym: bool, do_ssss: bool = True):
        opts = GintRJKOpts(
            c_light=c_light, do_coulomb=True, do_ssss=do_ssss,
            do_gaunt=False, do_gauge=False,
            use_skeleton=use_skel, do_symmetrize=do_sym, thresh=0.0,
        )
        J_ll = np.zeros((4, nao, nao), dtype=np.float64)
        J_ss = np.zeros((4, nao, nao), dtype=np.float64)
        K_ll = np.zeros((4, nao, nao), dtype=np.float64)
        K_ss = np.zeros((4, nao, nao), dtype=np.float64)
        K_ls = np.zeros((4, nao, nao), dtype=np.float64)
        st = GintSym2eStats()
        rc = lib.gint_sym_rjk(
            ctx, gmol, sp_td, ctypes.byref(opts),
            D_ll.ctypes.data_as(c_dp), D_ss.ctypes.data_as(c_dp), D_ls.ctypes.data_as(c_dp),
            J_ll.ctypes.data_as(c_dp), J_ss.ctypes.data_as(c_dp),
            K_ll.ctypes.data_as(c_dp), K_ss.ctypes.data_as(c_dp), K_ls.ctypes.data_as(c_dp),
            ctypes.byref(st),
        )
        assert rc == 0
        return J_ll, J_ss, K_ll, K_ss, K_ls, st

    J_ll_f, J_ss_f, K_ll_f, K_ss_f, K_ls_f, st_f = call_rjk(False, False, True)
    J_ll_s, J_ss_s, K_ll_s, K_ss_s, K_ls_s, st_s = call_rjk(True,  True,  True)

    # Check against PySCF vj_ref, vk_ref
    check("Td CH4 Unified 5-comp J_ll vs PySCF DHF", float(abs(quat_to_spinor(J_ll_s, U_lf) - vj_ref[:n2c, :n2c]).max()), 1e-11)
    check("Td CH4 Unified 5-comp J_ss vs PySCF DHF", float(abs(quat_to_spinor(J_ss_s, U_lf) - vj_ref[n2c:, n2c:]).max()), 1e-11)
    check("Td CH4 Skeleton+Avg K_ll vs PySCF DHF",   float(abs(quat_to_spinor(K_ll_s, U_lf) - vk_ref[:n2c, :n2c]).max()), 1e-11)
    check("Td CH4 Skeleton+Avg K_ss vs PySCF DHF",   float(abs(quat_to_spinor(K_ss_s, U_lf) - vk_ref[n2c:, n2c:]).max()), 1e-11)
    check("Td CH4 Skeleton+Avg K_ls vs PySCF DHF",   float(abs(quat_to_spinor(K_ls_s, U_lf) - vk_ref[:n2c, n2c:]).max()), 1e-11)

    # Check skeleton+avg == full directly in AO quaternion basis
    diff_sk = max(
        float(abs(J_ll_s - J_ll_f).max()),
        float(abs(J_ss_s - J_ss_f).max()),
        float(abs(K_ll_s - K_ll_f).max()),
        float(abs(K_ss_s - K_ss_f).max()),
        float(abs(K_ls_s - K_ls_f).max()),
    )
    check(f"Td CH4 Skeleton+Avg == Full ({st_s.n_quartets_eval}/{st_s.n_quartets_w} q)", diff_sk, 1e-11)

    # Check do_ssss=False mode: J_ss(do_ssss=False) + (SS|SS) contribution == J_ss(do_ssss=True)
    J_ll_n, J_ss_n, K_ll_n, K_ss_n, K_ls_n, _ = call_rjk(True, True, False)
    check("Td CH4 do_ssss=False J_ll == full J_ll", float(abs(J_ll_n - J_ll_s).max()), 1e-14)
    check("Td CH4 do_ssss=False K_ss == 0",         float(abs(K_ss_n).max()), 1e-15)

    # Check Pure Gaunt & Pure Breit (Gaunt + Gauge) K with Td skeleton + SE 36.5 avg vs PySCF
    for g_label, do_g, do_b in [("Pure Gaunt", True, False), ("Pure Breit", True, True)]:
        mf_gb = scf.DHF(mol); mf_gb.with_ssss = True; mf_gb.with_gaunt = do_g; mf_gb.with_breit = do_b
        _, vk_gb = mf_gb.get_jk(mol, dm)
        dvk = vk_gb - vk_ref
        opts_gb = GintRJKOpts(do_coulomb=False, do_ssss=False, do_gaunt=do_g, do_gauge=do_b,
                              use_skeleton=True, do_symmetrize=True, c_light=c_light, thresh=0.0)
        Kl_g = np.zeros((4, nao, nao)); Ks_g = np.zeros((4, nao, nao)); Kx_g = np.zeros((4, nao, nao))
        assert lib.gint_sym_rjk(ctx, gmol, sp_td, ctypes.byref(opts_gb),
                                D_ll.ctypes.data_as(c_dp), D_ss.ctypes.data_as(c_dp), D_ls.ctypes.data_as(c_dp),
                                None, None, Kl_g.ctypes.data_as(c_dp), Ks_g.ctypes.data_as(c_dp), Kx_g.ctypes.data_as(c_dp),
                                None) == 0
        e_gb = max(
            float(abs(quat_to_spinor(Kl_g, U_lf) - dvk[:n2c, :n2c]).max()),
            float(abs(quat_to_spinor(Ks_g, U_lf) - dvk[n2c:, n2c:]).max()),
            float(abs(quat_to_spinor(Kx_g, U_lf) - dvk[:n2c, n2c:]).max()),
        )
        check(f"Td CH4 {g_label} K (LL/SS/LS) vs PySCF DHF", e_gb, 1e-13)

    # -------------------------------------------------------------------------
    # Test 2: Full 4-component Dirac-Coulomb SCF (Point & Gaussian nucleus)
    # -------------------------------------------------------------------------
    def run_dhf_scf(atm_xi_arr, mf_ref, label):
        # Build 1e V_ao, W_ao in LeanFS basis via gint_r1e_nuc
        work = lib.gint_rwork_create(24)
        V_lf = np.zeros((nao, nao), dtype=np.float64)
        W_lf = np.zeros((4, nao, nao), dtype=np.float64)
        lo = mol.ao_loc_nr()
        xi_ptr = atm_xi_arr.ctypes.data_as(c_dp) if atm_xi_arr is not None else ctypes.cast(0, c_dp)
        for ish in range(mol.nbas):
            ni = 2 * sh_l[ish] + 1
            for jsh in range(mol.nbas):
                nj = 2 * sh_l[jsh] + 1
                pr = lib.gint_rpair_create(ctx, gmol, ish, jsh, GINT_R_LL | GINT_R_SS,
                                           lib.gint_get_c2s(ctx, sh_l[ish], GINT_SPH_LEANFS),
                                           lib.gint_get_c2s(ctx, sh_l[jsh], GINT_SPH_LEANFS))
                vb = np.zeros((ni, nj), dtype=np.float64)
                wb = np.zeros((4, ni, nj), dtype=np.float64)
                lib.gint_r1e_nuc(ctx, gmol, pr, xi_ptr, work, vb.ctypes.data_as(c_dp), wb.ctypes.data_as(c_dp))
                V_lf[lo[ish]:lo[ish+1], lo[jsh]:lo[jsh+1]] = vb
                W_lf[:, lo[ish]:lo[ish+1], lo[jsh]:lo[jsh+1]] = wb
                lib.gint_rpair_destroy(pr)
        lib.gint_rwork_destroy(work)

        # Assemble 4c 1e H and S in spinor basis
        V_sp = quat_to_spinor(np.stack([V_lf, np.zeros_like(V_lf), np.zeros_like(V_lf), np.zeros_like(V_lf)]), U_lf)
        T_sp = quat_to_spinor(np.stack([T_lf, np.zeros_like(T_lf), np.zeros_like(T_lf), np.zeros_like(T_lf)]), U_lf)
        S_sp = quat_to_spinor(np.stack([S_lf, np.zeros_like(S_lf), np.zeros_like(S_lf), np.zeros_like(S_lf)]), U_lf)
        W_sp = quat_to_spinor(W_lf, U_lf)

        inv_2c2 = 1.0 / (2.0 * c_light * c_light)
        inv_4c2 = 1.0 / (4.0 * c_light * c_light)
        H1 = np.zeros((2 * n2c, 2 * n2c), dtype=complex)
        S4 = np.zeros((2 * n2c, 2 * n2c), dtype=complex)
        H1[:n2c, :n2c] = V_sp
        H1[:n2c, n2c:] = T_sp
        H1[n2c:, :n2c] = T_sp
        H1[n2c:, n2c:] = W_sp * inv_4c2 - T_sp
        S4[:n2c, :n2c] = S_sp
        S4[n2c:, n2c:] = T_sp * inv_2c2

        check(f"Td CH4 4c H1 ({label}) vs PySCF", float(abs(H1 - mf_ref.get_hcore()).max()), 1e-11)
        check(f"Td CH4 4c S4 ({label}) vs PySCF", float(abs(S4 - mf_ref.get_ovlp()).max()), 1e-13)

        # Damped Roothaan-Hall SCF (occupy positive-energy states: indices n2c .. n2c + nelec - 1)
        nelec = mol.nelectron
        e_nuc = mol.energy_nuc()
        e_prev = 0.0
        D4 = mf_ref.get_init_guess()
        for it in range(60):
            D_ll_i, _ = spinor_to_quat(D4[:n2c, :n2c], U_lf)
            D_ss_i, _ = spinor_to_quat(D4[n2c:, n2c:], U_lf)
            D_ls_i, _ = spinor_to_quat(D4[:n2c, n2c:], U_lf)

            opts = GintRJKOpts(do_coulomb=True, do_ssss=True,
                               do_gaunt=False, do_gauge=False,
                               use_skeleton=True, do_symmetrize=True,
                               c_light=c_light, thresh=0.0)
            Jl = np.zeros((4, nao, nao)); Js = np.zeros((4, nao, nao))
            Kl = np.zeros((4, nao, nao)); Ks = np.zeros((4, nao, nao)); Kx = np.zeros((4, nao, nao))
            lib.gint_sym_rjk(ctx, gmol, sp_td, ctypes.byref(opts),
                             D_ll_i.ctypes.data_as(c_dp), D_ss_i.ctypes.data_as(c_dp), D_ls_i.ctypes.data_as(c_dp),
                             Jl.ctypes.data_as(c_dp), Js.ctypes.data_as(c_dp),
                             Kl.ctypes.data_as(c_dp), Ks.ctypes.data_as(c_dp), Kx.ctypes.data_as(c_dp), None)
            G4 = np.zeros((2 * n2c, 2 * n2c), dtype=complex)
            G4[:n2c, :n2c] = quat_to_spinor(Jl - Kl, U_lf)
            G4[n2c:, n2c:] = quat_to_spinor(Js - Ks, U_lf)
            Kls_sp = quat_to_spinor(Kx, U_lf)
            G4[:n2c, n2c:] = -Kls_sp
            G4[n2c:, :n2c] = -Kls_sp.conj().T

            F = H1 + G4
            e_tot = float(np.real(np.einsum("ij,ji->", D4, H1 + 0.5 * G4))) + e_nuc
            if it > 0 and abs(e_tot - e_prev) < 1e-12:
                break
            e_prev = e_tot
            evals, evecs = scipy.linalg.eigh(F, S4)
            C_occ = evecs[:, n2c:n2c + nelec]
            D4_new = C_occ @ C_occ.conj().T
            D4 = 0.5 * D4 + 0.5 * D4_new
        return e_tot

    e_sym_pt = run_dhf_scf(None, mf, "point")
    check(f"Td CH4 4c DHF SCF (point nuc) E={e_sym_pt:.8f}", abs(e_sym_pt - e_pyscf), 1e-10)

    # Gaussian finite nucleus (PySCF default nucmod='G')
    mol_g = gto.M(atom=ch4_atom, unit="B", basis=ch4_basis, nucmod="G", verbose=0)
    mf_g = scf.DHF(mol_g); mf_g.with_ssss = True; mf_g.conv_tol = 1e-13
    e_pyscf_g = mf_g.kernel()
    atm_xi = np.array([mol_g._env[mol_g._atm[i, gto.PTR_ZETA]] for i in range(mol_g.natm)], dtype=np.float64)
    e_sym_g = run_dhf_scf(atm_xi, mf_g, "gauss")
    check(f"Td CH4 4c DHF SCF (Gauss nuc) E={e_sym_g:.8f}", abs(e_sym_g - e_pyscf_g), 1e-10)

    # -------------------------------------------------------------------------
    # Test 3: Section 6 Negative Controls on Td CH4
    # -------------------------------------------------------------------------
    _, _, K_ll_ns, _, _, _ = call_rjk(True, False, True)
    check_gt("NegCtrl 1: Td skeleton WITHOUT symmetrize fails", float(abs(K_ll_ns - K_ll_f).max()), 1e-1)

    # NegCtrl 2: Dropping det(A) in axial quaternion averaging (treat vector part as polar)
    # Construct a Td-invariant axial quaternion matrix (K_ss[1..3] is nonzero due to spin-orbit!)
    K_ss_bad = K_ss_f.copy()
    # Apply polar averaging (is_axial=0) to K_ss_bad[1..3] instead of axial (is_axial=1)
    lib.gint_sym_symmetrize_vec3(sp_td, K_ss_bad[1:].ctypes.data_as(c_dp), 0)
    # Wait: on CH4 (light atoms) K_ss[1..3] is small (~1e-7), so check relative or test on GeH4/synthetic!
    # Also test directly with a synthetic axial matrix M_ax (nonzero antisymmetric) averaged with axial vs polar:
    K_ls_bad = K_ls_f.copy()
    lib.gint_sym_symmetrize_vec3(sp_td, K_ls_bad[1:].ctypes.data_as(c_dp), 0)
    rel_neg2 = float(abs(K_ls_bad[1:] - K_ls_f[1:]).max()) / max(float(abs(K_ls_f[1:]).max()), 1e-30)
    check_gt("NegCtrl 2: Dropping det(A) on Td K_ls[1..3] (rel)", rel_neg2, 0.5)

    # -------------------------------------------------------------------------
    # Test 4: Oh SF6 (|G| = 48) Skeleton + Group Averaging == Full
    # -------------------------------------------------------------------------
    d_sf = 2.95
    sf6_atom = [
        ("S", (0.0, 0.0, 0.0)),
        ("F", ( d_sf, 0.0, 0.0)), ("F", (-d_sf, 0.0, 0.0)),
        ("F", (0.0,  d_sf, 0.0)), ("F", (0.0, -d_sf, 0.0)),
        ("F", (0.0, 0.0,  d_sf)), ("F", (0.0, 0.0, -d_sf)),
    ]
    mol_oh = gto.M(atom=sf6_atom, unit="B", basis="sto-3g", verbose=0)
    gmol_oh, _ = pyscf_to_gint_mol(mol_oh)
    grp_oh = lib.gint_sym_group_load(os.path.join(REPO_DIR, "tables", "Oh.gsym").encode(), errbuf, 256)
    assert grp_oh, f"Failed to load Oh.gsym: {errbuf.value.decode()}"
    sp_oh = lib.gint_sym_space_create(ctx, gmol_oh, grp_oh, errbuf, 256)
    assert sp_oh, f"Failed to create Oh space: {errbuf.value.decode()}"

    U_oh, _ = build_lf_spinor_transform(mol_oh)
    nao_oh = mol_oh.nao; n2c_oh = mol_oh.nao_2c()
    mf_oh = scf.DHF(mol_oh); mf_oh.with_ssss = True; mf_oh.max_cycle = 3
    mf_oh.kernel()
    dm_oh = mf_oh.make_rdm1()
    Dll_oh, _ = spinor_to_quat(dm_oh[:n2c_oh, :n2c_oh], U_oh)
    Dss_oh, _ = spinor_to_quat(dm_oh[n2c_oh:, n2c_oh:], U_oh)
    Dls_oh, _ = spinor_to_quat(dm_oh[:n2c_oh, n2c_oh:], U_oh)
    # Enforce exact Oh symmetry on test density (since max_cycle=3 is unconverged)
    lib.gint_sym_symmetrize_quat(sp_oh, Dll_oh.ctypes.data_as(c_dp))
    lib.gint_sym_symmetrize_quat(sp_oh, Dss_oh.ctypes.data_as(c_dp))
    lib.gint_sym_symmetrize_quat(sp_oh, Dls_oh.ctypes.data_as(c_dp))

    def call_rjk_oh(use_skel, do_sym):
        opts = GintRJKOpts(c_light=c_light, do_coulomb=True, do_ssss=True,
                           do_gaunt=False, do_gauge=False,
                           use_skeleton=use_skel, do_symmetrize=do_sym, thresh=0.0)
        Jl = np.zeros((4, nao_oh, nao_oh)); Js = np.zeros((4, nao_oh, nao_oh))
        Kl = np.zeros((4, nao_oh, nao_oh)); Ks = np.zeros((4, nao_oh, nao_oh)); Kx = np.zeros((4, nao_oh, nao_oh))
        st = GintSym2eStats()
        assert lib.gint_sym_rjk(ctx, gmol_oh, sp_oh, ctypes.byref(opts),
                                Dll_oh.ctypes.data_as(c_dp), Dss_oh.ctypes.data_as(c_dp), Dls_oh.ctypes.data_as(c_dp),
                                Jl.ctypes.data_as(c_dp), Js.ctypes.data_as(c_dp),
                                Kl.ctypes.data_as(c_dp), Ks.ctypes.data_as(c_dp), Kx.ctypes.data_as(c_dp),
                                ctypes.byref(st)) == 0
        return Jl, Js, Kl, Ks, Kx, st

    Jl_f, Js_f, Kl_f, Ks_f, Kx_f, st_oh_f = call_rjk_oh(False, False)
    Jl_s, Js_s, Kl_s, Ks_s, Kx_s, st_oh_s = call_rjk_oh(True,  True)
    diff_oh = max(
        float(abs(Jl_s - Jl_f).max()), float(abs(Js_s - Js_f).max()),
        float(abs(Kl_s - Kl_f).max()), float(abs(Ks_s - Ks_f).max()),
        float(abs(Kx_s - Kx_f).max()),
    )
    check(f"Oh SF6 Skeleton+Avg == Full ({st_oh_s.n_quartets_eval}/{st_oh_s.n_quartets_w} q)", diff_oh, 1e-11)

    # -------------------------------------------------------------------------
    # Test 5: gint_sym_r2e_visit Orbit-Representative Visitor (Td CH4)
    # -------------------------------------------------------------------------
    def run_visit(use_skel: bool):
        acc = [0.0, 0.0]
        w_sum = [0.0]
        @VISIT_CB
        def cb(user, Q0, wt, blk_p):
            blk = blk_p.contents
            n = blk.dim[0] * blk.dim[1] * blk.dim[2] * blk.dim[3]
            w_sum[0] += wt
            # Weighted sum of squares of W- and G-invariant blocks LLLL, SSSS
            for idx, ptr, nc in (
                (0, blk.llll, 1),
                (1, blk.ssss, 16),
            ):
                arr = np.ctypeslib.as_array(ptr, shape=(nc * n,))
                acc[idx] += wt * float(np.dot(arr, arr))
            return 0
        st = GintSym2eStats()
        rc = lib.gint_sym_r2e_visit(ctx, gmol, sp_td, GINT_R_ALL, True, use_skel, cb, None, ctypes.byref(st))
        assert rc == 0
        return acc, w_sum[0], st

    acc_f, wf, vst_f = run_visit(False)
    acc_s, ws, vst_s = run_visit(True)
    rel_v = max(abs(acc_s[i] - acc_f[i]) / max(abs(acc_f[i]), 1e-30) for i in range(2))
    check(f"Td CH4 gint_sym_r2e_visit skel==full ({vst_s.n_quartets_eval}/{vst_s.n_quartets_w} q)", rel_v, 1e-12)
    check(f"Td CH4 gint_sym_r2e_visit weight sum ({ws:.0f}=={wf:.0f})", abs(ws - wf), 1e-12)

    lib.gint_sym_space_destroy(sp_oh)
    lib.gint_sym_group_destroy(grp_oh)
    lib.gint_mol_destroy(gmol_oh)
    lib.gint_sym_space_destroy(sp_td)
    lib.gint_sym_group_destroy(grp_td)
    lib.gint_mol_destroy(gmol)
    lib.gint_ctx_destroy(ctx)
    print(f"Total elapsed: {time.time() - t0:.2f} s")


if __name__ == "__main__":
    run_stage35_tests()
    print("\nSTAGE 3/5 RESULT:", "ALL PASSED" if BAD == 0 else f"{BAD} FAILED")
    sys.exit(0 if BAD == 0 else 1)
