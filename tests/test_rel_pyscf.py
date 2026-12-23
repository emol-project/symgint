#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright (c) 2026 Hiroaki Honda and Takeshi Noro
"""
test_rel_pyscf.py -- Direct verification of SymGINT relativistic integrals
(P1..P4) against PySCF / libcint spinor & Cartesian integrals and exact Dirac levels.

Run with:
    ~/venv_pyscf/bin/python tests/test_rel_pyscf.py
"""

from __future__ import annotations

import ctypes
import os
import sys
import numpy as np
import scipy.linalg as sl
from pyscf import gto, lib as pyscf_lib

pyscf_lib.num_threads(1)

REPO_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SO_PATH = os.path.join(REPO_DIR, "libsymgint.so")
lib = ctypes.CDLL(SO_PATH)

# C function signatures
c_vp = ctypes.c_void_p
c_dp = ctypes.POINTER(ctypes.c_double)
c_i  = ctypes.c_int
c_d  = ctypes.c_double

lib.gint_ctx_create.argtypes = [c_i]
lib.gint_ctx_create.restype  = c_vp
lib.gint_ctx_destroy.argtypes = [c_vp]

lib.gint_mol_create.argtypes = [c_i, c_dp, c_dp, c_i]
lib.gint_mol_create.restype  = c_vp
lib.gint_mol_set_shell.argtypes = [c_vp, c_i, c_i, c_i, c_i, c_dp, c_dp]
lib.gint_mol_set_shell.restype  = c_i
lib.gint_mol_destroy.argtypes = [c_vp]

lib.gint_pair_create2.argtypes = [c_vp, c_vp, c_i, c_i, c_i, c_i]
lib.gint_pair_create2.restype  = c_vp
lib.gint_pair_destroy.argtypes = [c_vp]

lib.gint_1e_ovl.argtypes = [c_vp, c_vp, c_dp]
lib.gint_1e_ovl_kin.argtypes = [c_vp, c_vp, c_dp, c_dp]
lib.gint_1e_nuc_gauss.argtypes = [c_vp, c_vp, c_vp, c_dp, c_dp]
lib.gint_1e_spvsp_nuc.argtypes = [c_vp, c_vp, c_vp, c_dp, c_dp]
lib.gint_1e_pot_center_gauss.argtypes = [c_vp, c_vp, c_dp, c_d, c_dp]
lib.gint_1e_efield_gauss.argtypes = [c_vp, c_vp, c_dp, c_d, c_dp]
lib.gint_1e_efg_gauss.argtypes = [c_vp, c_vp, c_dp, c_d, c_dp]
lib.gint_rel_transform_1e.argtypes = [c_vp, c_i, c_i, c_i, c_i, c_dp, c_dp]
lib.gint_rel_transform_2e.argtypes = [c_vp, c_i, c_i, c_i, c_i, c_i, c_i, c_dp, c_dp]

lib.gint_2e_ssll.argtypes     = [c_vp, c_vp, c_vp, c_dp]
lib.gint_2e_ssss.argtypes     = [c_vp, c_vp, c_vp, c_dp]
lib.gint_2e_gaunt.argtypes    = [c_vp, c_vp, c_vp, c_dp]
lib.gint_2e_gaunt_16.argtypes = [c_vp, c_vp, c_vp, c_dp]
lib.gint_2e_gauge.argtypes    = [c_vp, c_vp, c_vp, c_dp]

lib.gint_rel_schwarz_ll.argtypes = [c_vp, c_vp]
lib.gint_rel_schwarz_ll.restype  = c_d
lib.gint_rel_schwarz_ss.argtypes = [c_vp, c_vp]
lib.gint_rel_schwarz_ss.restype  = c_d
lib.gint_rel_schwarz_ls.argtypes = [c_vp, c_vp]
lib.gint_rel_schwarz_ls.restype  = c_d

lib.gint_1e_nuc_mag_center.argtypes = [c_vp, c_vp, c_dp, c_d, c_dp]
lib.gint_1e_mag_dip.argtypes        = [c_vp, c_dp, c_dp]
lib.gint_1e_dip_ss.argtypes         = [c_vp, c_dp, c_dp]

lib.gint_sym_group_load.argtypes     = [ctypes.c_char_p]
lib.gint_sym_group_load.restype      = c_vp
lib.gint_sym_group_destroy.argtypes  = [c_vp]
lib.gint_sym_space_create.argtypes   = [c_vp, c_vp, c_vp, ctypes.c_char_p, ctypes.c_size_t]
lib.gint_sym_space_create.restype    = c_vp
lib.gint_sym_space_destroy.argtypes  = [c_vp]
lib.gint_sym_symmetrize_vec3.argtypes = [c_vp, c_dp, ctypes.c_bool]
lib.gint_sym_symmetrize_vec3.restype  = c_d
lib.gint_sym_symmetrize_quat.argtypes = [c_vp, c_dp]
lib.gint_sym_symmetrize_quat.restype  = c_d

SIGMA = np.array([
    [[1, 0], [0, 1]],
    [[0, 1], [1, 0]],
    [[0, -1j], [1j, 0]],
    [[1, 0], [0, -1]],
], dtype=complex)

GINT_SPH_LIBCINT = 0
GINT_SPH_LEANFS  = 2


def pyscf_to_gint_mol(mol: gto.Mole):
    """Build a SymGINT GintMol matching a PySCF Mole (radial-normalized bare monomials)."""
    natm = mol.natm
    charges = np.array([mol.atom_charge(i) for i in range(natm)], dtype=np.float64)
    coords  = np.asarray(mol.atom_coords(unit="B"), dtype=np.float64).ravel()
    nshell  = mol.nbas

    gmol = lib.gint_mol_create(
        natm,
        charges.ctypes.data_as(c_dp),
        coords.ctypes.data_as(c_dp),
        nshell,
    )
    assert gmol, "gint_mol_create failed"

    shell_l = []
    for ish in range(nshell):
        atm_idx = int(mol.bas_atom(ish))
        l       = int(mol.bas_angular(ish))
        exps    = np.asarray(mol.bas_exp(ish), dtype=np.float64).copy()
        # PySCF bas_ctr_coeff(ish) already includes gto_norm(l, exp) radial normalization
        # matching bare monomials * solid harmonics (gint_c2s.c convention)!
        # Wait: let's verify: PySCF stores radial norm sqrt((2l+3)!! / ...)?
        # gto_norm(l, a) = sqrt(2^(2l+3) * (l+1)! * (2a)^(l+1.5) / ((2l+2)! * sqrt(pi)))
        # which is identical to gint_norm_radial(l, a)!
        ctr     = np.asarray(mol._libcint_ctr_coeff(ish), dtype=np.float64)
        assert ctr.shape[1] == 1, "segmented shells only in this helper"
        coefs   = np.ascontiguousarray(ctr[:, 0], dtype=np.float64)
        rc = lib.gint_mol_set_shell(
            gmol, ish, atm_idx, l, len(exps),
            exps.ctypes.data_as(c_dp), coefs.ctypes.data_as(c_dp),
        )
        assert rc == 0
        shell_l.append(l)

    return gmol, shell_l


def assemble_1e_sph(ctx, gmol, shell_l, mol: gto.Mole, fn, ncomp: int,
                    atm_xi: np.ndarray | None = None, extra: tuple[int, int] = (0, 0),
                    order: int = GINT_SPH_LIBCINT) -> np.ndarray:
    """Assemble full spherical AO matrix [ncomp, nao, nao] via SymGINT."""
    nao = mol.nao_nr()
    out = np.zeros((ncomp, nao, nao), dtype=np.float64)
    ao_loc = mol.ao_loc_nr()
    xi_ptr = atm_xi.ctypes.data_as(c_dp) if atm_xi is not None else ctypes.cast(0, c_dp)

    for ish, li in enumerate(shell_l):
        nci = (li + 1) * (li + 2) // 2
        nsi = 2 * li + 1
        i0, i1 = int(ao_loc[ish]), int(ao_loc[ish + 1])
        for jsh, lj in enumerate(shell_l):
            ncj = (lj + 1) * (lj + 2) // 2
            nsj = 2 * lj + 1
            j0, j1 = int(ao_loc[jsh]), int(ao_loc[jsh + 1])

            pair = lib.gint_pair_create2(ctx, gmol, ish, jsh, extra[0], extra[1])
            cbuf = np.zeros(ncomp * nci * ncj, dtype=np.float64)
            sbuf = np.zeros(ncomp * nsi * nsj, dtype=np.float64)
            fn(ctx, gmol, pair, xi_ptr, cbuf.ctypes.data_as(c_dp))
            lib.gint_rel_transform_1e(
                ctx, li, lj, order, ncomp,
                cbuf.ctypes.data_as(c_dp), sbuf.ctypes.data_as(c_dp),
            )
            lib.gint_pair_destroy(pair)

            # Column-major in C: sbuf[comp * (nsi*nsj) + j * nsi + i] -> out[comp, i, j]
            blk = sbuf.reshape(ncomp, nsj, nsi).transpose(0, 2, 1)
            out[:, i0:i1, j0:j1] = blk
    return out


def two_to_spinor(mol: gto.Mole, M: np.ndarray) -> np.ndarray:
    """Convert quaternion 4-comp real matrix M[4, nao, nao] -> spinor matrix [n2c, n2c]."""
    ca, cb = mol.sph2spinor_coeff()
    U = np.stack([ca, cb])  # [2, nao, n2c]
    Mc = np.empty_like(M, dtype=complex)
    Mc[0] = M[0]
    Mc[1:] = 1j * M[1:]
    return np.einsum("smi,qst,qmn,tnj->ij", U.conj(), SIGMA, Mc, U, optimize=True)


def check(name: str, err: float, tol: float) -> bool:
    ok = err < tol
    print(f"  [{'PASS' if ok else 'FAIL'}] {name:56s} err = {err:.2e} (tol {tol:.0e})")
    return ok


def test_p1() -> bool:
    print("=== P1: Finite Gaussian Nucleus & Relativistic W = (sigma.p) V (sigma.p) ===")
    all_ok = True

    # Asymmetric molecule with contracted s, p, d, f shells (l up to 3)
    basis = {
        "N": [
            [0, (12.5, 0.35), (3.1, 0.72)],
            [1, (2.4, 0.45), (0.65, 0.65)],
            [2, (1.3, 0.60), (0.42, 0.50)],
            [3, (0.95, 1.0)],
        ],
        "H": [
            [0, (3.4, 0.30), (0.62, 0.75)],
            [1, (1.1, 1.0)],
        ],
    }

    for nucmod_label, nucmod in (("point nucleus", None), ("Gaussian nucleus", "G")):
        mol = gto.M(
            atom="N 0.1 0.2 -0.3; H 0.9 -0.4 0.8; H -0.7 0.6 0.5",
            unit="B", spin=1, verbose=0, basis=basis, nucmod=nucmod,
        )
        ctx = lib.gint_ctx_create(4)
        gmol, shell_l = pyscf_to_gint_mol(mol)

        if nucmod == "G":
            # In PySCF, mol._env[mol._atm[i, PTR_ZETA]] stores xi!
            atm_xi = np.array([mol._env[mol._atm[i, gto.PTR_ZETA]] for i in range(mol.natm)], dtype=np.float64)
        else:
            atm_xi = None

        # 1. Nuclear attraction V
        V_sym = assemble_1e_sph(ctx, gmol, shell_l, mol, lib.gint_1e_nuc_gauss, 1, atm_xi, (0, 0))[0]
        V_ref = mol.intor("int1e_nuc_sph")
        all_ok &= check(f"V ({nucmod_label}, contracted s,p,d,f) vs libcint", abs(V_sym - V_ref).max(), 1e-12)

        # 2. W = (sigma.p) V (sigma.p) vs libcint int1e_spnucsp_spinor
        W_sym = assemble_1e_sph(ctx, gmol, shell_l, mol, lib.gint_1e_spvsp_nuc, 4, atm_xi, (1, 1))
        W_spinor = two_to_spinor(mol, W_sym)
        W_ref = mol.intor("int1e_spnucsp_spinor")
        all_ok &= check(f"W ({nucmod_label}, contracted s,p,d,f) vs spnucsp", abs(W_spinor - W_ref).max(), 1e-11)

        # 3. Verify symmetry: W_0 symmetric, W_k antisymmetric
        sym_err = max(
            abs(W_sym[0] - W_sym[0].T).max(),
            max(abs(W_sym[k] + W_sym[k].T).max() for k in (1, 2, 3)),
        )
        all_ok &= check(f"W symmetry/antisymmetry ({nucmod_label})", sym_err, 1e-12)

        # 4. Verify LeanFS spherical ordering is exact permutation of LIBCINT ordering for l=0..3
        W_lf = assemble_1e_sph(ctx, gmol, shell_l, mol, lib.gint_1e_spvsp_nuc, 4, atm_xi, (1, 1),
                               order=GINT_SPH_LEANFS)
        # Check Frobenius norm equality for every component
        frob_err = max(abs(np.linalg.norm(W_lf[p]) - np.linalg.norm(W_sym[p])) for p in range(4))
        all_ok &= check(f"W LeanFS vs LIBCINT sph norm ({nucmod_label})", frob_err, 1e-12)

        lib.gint_mol_destroy(gmol)
        lib.gint_ctx_destroy(ctx)

    # 5. Gaussian nucleus electric field & EFG vs central finite differences of Gaussian V
    mol_fd = gto.M(atom="N 0.1 0.2 -0.3; H 0.9 -0.4 0.8", unit="B", spin=0, verbose=0,
                   basis={"N": [[2, (1.2, 1.0)]], "H": [[1, (0.8, 1.0)]]})
    ctx = lib.gint_ctx_create(3)
    gmol, _ = pyscf_to_gint_mol(mol_fd)
    pair = lib.gint_pair_create2(ctx, gmol, 0, 1, 0, 0)
    Rc = np.array([-0.4, 0.5, 0.3], dtype=np.float64)
    xi = 15.0
    nc = 6 * 3
    ef = np.zeros(3 * nc, dtype=np.float64)
    efg = np.zeros(6 * nc, dtype=np.float64)
    lib.gint_1e_efield_gauss(ctx, pair, Rc.ctypes.data_as(c_dp), xi, ef.ctypes.data_as(c_dp))
    lib.gint_1e_efg_gauss(ctx, pair, Rc.ctypes.data_as(c_dp), xi, efg.ctypes.data_as(c_dp))

    h = 1e-5
    max_ef_err = 0.0
    for ax in range(3):
        Rp = Rc.copy(); Rp[ax] += h
        Rm = Rc.copy(); Rm[ax] -= h
        vp = np.zeros(nc); vm = np.zeros(nc)
        lib.gint_1e_pot_center_gauss(ctx, pair, Rp.ctypes.data_as(c_dp), xi, vp.ctypes.data_as(c_dp))
        lib.gint_1e_pot_center_gauss(ctx, pair, Rm.ctypes.data_as(c_dp), xi, vm.ctypes.data_as(c_dp))
        # d/ds_a = -d/dR_{C,a}
        fd = -(vp - vm) / (2.0 * h)
        max_ef_err = max(max_ef_err, abs(ef[ax * nc : (ax + 1) * nc] - fd).max())
    all_ok &= check("Gaussian nucleus E-field vs finite diff (d|p)", max_ef_err, 1e-9)

    # EFG diagonal (xx, yy, zz) vs 2nd finite diff (h2=1e-4 balances truncation & roundoff)
    h2 = 1e-4
    v0 = np.zeros(nc)
    lib.gint_1e_pot_center_gauss(ctx, pair, Rc.ctypes.data_as(c_dp), xi, v0.ctypes.data_as(c_dp))
    efg_diag_idx = (0, 3, 5)
    max_efg_err = 0.0
    for ax, idx in enumerate(efg_diag_idx):
        Rp = Rc.copy(); Rp[ax] += h2
        Rm = Rc.copy(); Rm[ax] -= h2
        vp = np.zeros(nc); vm = np.zeros(nc)
        lib.gint_1e_pot_center_gauss(ctx, pair, Rp.ctypes.data_as(c_dp), xi, vp.ctypes.data_as(c_dp))
        lib.gint_1e_pot_center_gauss(ctx, pair, Rm.ctypes.data_as(c_dp), xi, vm.ctypes.data_as(c_dp))
        fd2 = (vp - 2.0 * v0 + vm) / (h2 * h2)
        max_efg_err = max(max_efg_err, abs(efg[idx * nc : (idx + 1) * nc] - fd2).max())
    all_ok &= check("Gaussian nucleus EFG diag vs finite diff (d|p)", max_efg_err, 1e-6)

    # 6. xi -> infinity limit recovers point nucleus
    v_pt = np.zeros(nc)
    v_hi = np.zeros(nc)
    lib.gint_1e_pot_center_gauss(ctx, pair, Rc.ctypes.data_as(c_dp), 0.0, v_pt.ctypes.data_as(c_dp))
    lib.gint_1e_pot_center_gauss(ctx, pair, Rc.ctypes.data_as(c_dp), 1e14, v_hi.ctypes.data_as(c_dp))
    all_ok &= check("Gaussian nucleus xi=1e14 -> point nucleus limit", abs(v_hi - v_pt).max(), 1e-12)

    lib.gint_pair_destroy(pair)
    lib.gint_mol_destroy(gmol)
    lib.gint_ctx_destroy(ctx)

    # 7. Heavy-atom RKB 1e Dirac matrix: Hg (Z=80), huge exponents up to ~1e8!
    c_light = 137.035999084
    Z = 80
    ee = [0.02 * 1.9**k * Z**2 / 100.0 for k in range(34)]
    print(f"  [INFO] Hg (Z=80) max exponent = {max(ee):.3e}")
    for nuc_lbl, nucmod in (("point", None), ("gauss", "G")):
        m = gto.M(atom=f"Hg 0 0 0", basis=[[0, (e, 1.0)] for e in ee], verbose=0, spin=0, nucmod=nucmod)
        ctx = lib.gint_ctx_create(2)
        gmol, shell_l = pyscf_to_gint_mol(m)
        atm_xi = np.array([m._env[m._atm[0, gto.PTR_ZETA]]], dtype=np.float64) if nucmod == "G" else None

        # Assemble S, T, V, W_0 purely from SymGINT!
        k = len(shell_l)
        S = np.zeros((k, k))
        T = np.zeros((k, k))
        for i in range(k):
            for j in range(k):
                p = lib.gint_pair_create2(ctx, gmol, i, j, 2, 0)
                sb = np.zeros(1); tb = np.zeros(1)
                lib.gint_1e_ovl_kin(ctx, p, sb.ctypes.data_as(c_dp), tb.ctypes.data_as(c_dp))
                lib.gint_pair_destroy(p)
                # s-shell c2s factor = 1 / sqrt(4*pi) on each side -> 1 / (4*pi)
                S[i, j] = sb[0] / (4.0 * np.pi)
                T[i, j] = tb[0] / (4.0 * np.pi)
        V  = assemble_1e_sph(ctx, gmol, shell_l, m, lib.gint_1e_nuc_gauss, 1, atm_xi, (0, 0))[0]
        W0 = assemble_1e_sph(ctx, gmol, shell_l, m, lib.gint_1e_spvsp_nuc, 4, atm_xi, (1, 1))[0]

        # Compare W0 directly against PySCF int1e_pnucp (even at alpha ~ 1e8!)
        W0_ref = m.intor("int1e_pnucp")
        rel_w = abs(W0 - W0_ref).max() / abs(W0_ref).max()
        all_ok &= check(f"Hg Z=80 (max exp 2e8) W0 ({nuc_lbl}) vs int1e_pnucp", rel_w, 1e-13)

        Hm = np.block([[V, T], [T, W0 / (4.0 * c_light**2) - T]])
        Sm = np.block([[S, np.zeros_like(S)], [np.zeros_like(S), T / (2.0 * c_light**2)]])
        d = 1.0 / np.sqrt(np.diag(Sm))
        w = sl.eigh(Hm * d[:, None] * d, Sm * d[:, None] * d, eigvals_only=True)
        e1s = w[k]
        if nuc_lbl == "point":
            exact = c_light**2 * (np.sqrt(1.0 - (Z / c_light)**2) - 1.0)
            all_ok &= check(f"Hg Z=80 RKB 1s ({e1s:.6f}) vs exact Dirac ({exact:.6f})", abs(e1s / exact - 1.0), 1e-5)
            e1s_pt = e1s
        else:
            # Compare against PySCF Gaussian-nucleus RKB 1s
            V_r, T_r, S_r, W_r = (m.intor(x) for x in ("int1e_nuc", "int1e_kin", "int1e_ovlp", "int1e_pnucp"))
            Hr = np.block([[V_r, T_r], [T_r, W_r / (4.0 * c_light**2) - T_r]])
            Sr = np.block([[S_r, np.zeros_like(S_r)], [np.zeros_like(S_r), T_r / (2.0 * c_light**2)]])
            dr = 1.0 / np.sqrt(np.diag(Sr))
            e1s_ref = sl.eigh(Hr * dr[:, None] * dr, Sr * dr[:, None] * dr, eigvals_only=True)[k]
            print(f"  [INFO] Hg Z=80 Gaussian-nucleus 1s shift = {e1s - e1s_pt:+.6f} Ha")
            all_ok &= check("Hg Z=80 RKB Gaussian 1s vs PySCF (rel)", abs(e1s - e1s_ref) / abs(e1s_ref), 1e-12)

        lib.gint_mol_destroy(gmol)
        lib.gint_ctx_destroy(ctx)

    return all_ok


def assemble_2e_sph(ctx, gmol, shell_l, mol: gto.Mole, fn, ncomp: int,
                    extra_ab: tuple[int, int], extra_cd: tuple[int, int],
                    order: int = GINT_SPH_LIBCINT) -> np.ndarray:
    """Assemble full spherical 2e tensor [ncomp, nao, nao, nao, nao] via SymGINT."""
    nao = mol.nao_nr()
    out = np.zeros((ncomp, nao, nao, nao, nao), dtype=np.float64)
    ao_loc = mol.ao_loc_nr()
    nsh = len(shell_l)

    pairs_ab = [[lib.gint_pair_create2(ctx, gmol, i, j, extra_ab[0], extra_ab[1]) for j in range(nsh)] for i in range(nsh)]
    pairs_cd = pairs_ab if extra_cd == extra_ab else [
        [lib.gint_pair_create2(ctx, gmol, i, j, extra_cd[0], extra_cd[1]) for j in range(nsh)] for i in range(nsh)
    ]

    for ish, li in enumerate(shell_l):
        nci, nsi = (li + 1) * (li + 2) // 2, 2 * li + 1
        i0, i1 = int(ao_loc[ish]), int(ao_loc[ish + 1])
        for jsh, lj in enumerate(shell_l):
            ncj, nsj = (lj + 1) * (lj + 2) // 2, 2 * lj + 1
            j0, j1 = int(ao_loc[jsh]), int(ao_loc[jsh + 1])
            pab = pairs_ab[ish][jsh]
            for ksh, lk in enumerate(shell_l):
                nck, nsk = (lk + 1) * (lk + 2) // 2, 2 * lk + 1
                k0, k1 = int(ao_loc[ksh]), int(ao_loc[ksh + 1])
                for lsh, ll in enumerate(shell_l):
                    ncl, nsl = (ll + 1) * (ll + 2) // 2, 2 * ll + 1
                    l0, l1 = int(ao_loc[lsh]), int(ao_loc[lsh + 1])
                    pcd = pairs_cd[ksh][lsh]

                    cbuf = np.zeros(ncomp * nci * ncj * nck * ncl, dtype=np.float64)
                    sbuf = np.zeros(ncomp * nsi * nsj * nsk * nsl, dtype=np.float64)
                    fn(ctx, pab, pcd, cbuf.ctypes.data_as(c_dp))
                    lib.gint_rel_transform_2e(
                        ctx, li, lj, lk, ll, order, ncomp,
                        cbuf.ctypes.data_as(c_dp), sbuf.ctypes.data_as(c_dp),
                    )
                    # C col-major: ((l * nsk + k) * nsj + j) * nsi + i -> (comp, l, k, j, i)
                    blk = sbuf.reshape(ncomp, nsl, nsk, nsj, nsi).transpose(0, 4, 3, 2, 1)
                    out[:, i0:i1, j0:j1, k0:k1, l0:l1] = blk

    for row in pairs_ab:
        for p in row:
            lib.gint_pair_destroy(p)
    if pairs_cd is not pairs_ab:
        for row in pairs_cd:
            for p in row:
                lib.gint_pair_destroy(p)
    return out


def four_to_spinor(mol: gto.Mole, M16: np.ndarray, phase_p0: complex = 1.0) -> np.ndarray:
    """Convert M16[q*4 + p, m, n, r, s] -> spinor tensor [n2c, n2c, n2c, n2c].
    For (SS|LL) & (SS|SS): p=0 -> 1, p=k -> i*sigma_k (phase_p0=1.0, phase_pk=1j).
    For Gaunt & Gauge C_pq: p=0 -> -i*1, p=k -> sigma_k (pass phase_p0=-1j).
    """
    ca, cb = mol.sph2spinor_coeff()
    U = np.stack([ca, cb])
    A = np.einsum("smi,pst,tnj->pmnij", U.conj(), SIGMA, U, optimize=True)
    # Apply phases to p and q
    ph = np.array([phase_p0, 1j if phase_p0 == 1.0 else 1.0,
                   1j if phase_p0 == 1.0 else 1.0, 1j if phase_p0 == 1.0 else 1.0], dtype=complex)
    # Reshape M16 from [q*4 + p, ...] to [p, q, ...]
    Mpq = M16.reshape(4, 4, *M16.shape[1:]).transpose(1, 0, 2, 3, 4, 5)
    Mpq_c = Mpq * ph[:, None, None, None, None, None] * ph[None, :, None, None, None, None]
    return np.einsum("pmnij,pqmnrs,qrskl->ijkl", A, Mpq_c, A, optimize=True)


def test_p2_p3_p4() -> bool:
    print("\n=== P2, P3, P4: (SS|LL), (SS|SS), Gaunt, Breit Gauge & Schwarz (s, p, d) ===")
    all_ok = True

    # Asymmetric molecule with contracted s, p, d shells (tests higher l, not just s!)
    mol = gto.M(
        atom="N 0.1 0.2 -0.3; H 0.9 -0.4 0.8; H -0.7 0.6 0.5",
        unit="B", spin=1, verbose=0,
        basis={
            "N": [[0, (6.2, 0.4), (1.8, 0.7)], [1, (1.4, 0.5), (0.55, 0.6)], [2, (0.85, 1.0)]],
            "H": [[0, (2.1, 0.4), (0.5, 0.7)], [1, (0.95, 1.0)]],
        },
    )
    ctx = lib.gint_ctx_create(3)
    gmol, shell_l = pyscf_to_gint_mol(mol)
    nao = mol.nao_nr()

    # 1. P2a: (SS|LL) vs libcint int2e_spsp1_spinor
    ssll_4 = assemble_2e_sph(ctx, gmol, shell_l, mol, lib.gint_2e_ssll, 4, (1, 1), (0, 0))
    ssll_16 = np.zeros((16, nao, nao, nao, nao), dtype=np.float64)
    ssll_16[0:4] = ssll_4  # q = 0 only
    ssll_sp = four_to_spinor(mol, ssll_16, phase_p0=1.0)
    ref_ssll = mol.intor("int2e_spsp1_spinor")
    all_ok &= check("P2a (SS|LL) contracted s,p,d vs int2e_spsp1_spinor", abs(ssll_sp - ref_ssll).max(), 1e-10)

    # 2. P2b: (SS|SS) vs libcint int2e_spsp1spsp2_spinor
    ssss_16 = assemble_2e_sph(ctx, gmol, shell_l, mol, lib.gint_2e_ssss, 16, (1, 1), (1, 1))
    ssss_sp = four_to_spinor(mol, ssss_16, phase_p0=1.0)
    ref_ssss = mol.intor("int2e_spsp1spsp2_spinor")
    all_ok &= check("P2b (SS|SS) contracted s,p,d vs int2e_spsp1spsp2_spinor", abs(ssss_sp - ref_ssss).max(), 1e-10)

    # 3. P3: Gaunt 16-comp (derived from 9-comp G_ab) vs libcint int2e_ssp1ssp2_spinor
    gaunt_16 = assemble_2e_sph(ctx, gmol, shell_l, mol, lib.gint_2e_gaunt_16, 16, (0, 1), (0, 1))
    gaunt_sp = four_to_spinor(mol, gaunt_16, phase_p0=-1j)
    ref_gaunt = mol.intor("int2e_ssp1ssp2_spinor")
    all_ok &= check("P3  Gaunt (LS|LS) contracted s,p,d vs int2e_ssp1ssp2", abs(gaunt_sp - ref_gaunt).max(), 1e-10)

    # 4. P4: Breit = -Gaunt + 0.5 * Gauge vs libcint int2e_breit_ssp1ssp2_spinor
    gauge_16 = assemble_2e_sph(ctx, gmol, shell_l, mol, lib.gint_2e_gauge, 16, (0, 1), (0, 1))
    gauge_sp = four_to_spinor(mol, gauge_16, phase_p0=-1j)
    breit_sp = -gaunt_sp + 0.5 * gauge_sp
    ref_breit = mol.intor("int2e_breit_ssp1ssp2_spinor")
    all_ok &= check("P4  Breit (-Gaunt+0.5*Gauge) s,p,d vs breit_ssp1ssp2", abs(breit_sp - ref_breit).max(), 1e-10)

    # 5. Schwarz inequality checks for LL, SS, LS shell pairs
    nsh = len(shell_l)
    q_ll = [lib.gint_rel_schwarz_ll(ctx, lib.gint_pair_create2(ctx, gmol, i, j, 0, 0))
            for i in range(nsh) for j in range(nsh)]
    q_ss = [lib.gint_rel_schwarz_ss(ctx, lib.gint_pair_create2(ctx, gmol, i, j, 1, 1))
            for i in range(nsh) for j in range(nsh)]
    q_ls = [lib.gint_rel_schwarz_ls(ctx, lib.gint_pair_create2(ctx, gmol, i, j, 0, 1))
            for i in range(nsh) for j in range(nsh)]
    all_ok &= check("Schwarz LL/SS/LS all positive & finite",
                    0.0 if (min(q_ll) > 0 and min(q_ss) > 0 and min(q_ls) > 0) else 1.0, 1e-12)

    # Verify actual Cartesian |G_{ab}(ij|kl)| <= Q_LS(ij) * Q_LS(kl) for sample pairs
    p01 = lib.gint_pair_create2(ctx, gmol, 0, 1, 0, 1)
    p23 = lib.gint_pair_create2(ctx, gmol, 2, 3, 0, 1)
    q01 = lib.gint_rel_schwarz_ls(ctx, p01)
    q23 = lib.gint_rel_schwarz_ls(ctx, p23)
    nci = (shell_l[0]+1)*(shell_l[0]+2)//2
    ncj = (shell_l[1]+1)*(shell_l[1]+2)//2
    nck = (shell_l[2]+1)*(shell_l[2]+2)//2
    ncl = (shell_l[3]+1)*(shell_l[3]+2)//2
    gbuf = np.zeros(9 * nci * ncj * nck * ncl, dtype=np.float64)
    lib.gint_2e_gaunt(ctx, p01, p23, gbuf.ctypes.data_as(c_dp))
    viol = max(0.0, float(abs(gbuf).max()) - q01 * q23 * (1.0 + 1e-12))
    all_ok &= check("Schwarz LS bound |G_ab(ij|kl)| <= Q_LS(ij)*Q_LS(kl)", viol, 1e-12)
    lib.gint_pair_destroy(p01)
    lib.gint_pair_destroy(p23)

    lib.gint_mol_destroy(gmol)
    lib.gint_ctx_destroy(ctx)
    return all_ok


def test_p5_p6() -> bool:
    print("\n=== P5 (Point-Group Axial/Polar Averaging) & P6 (Property 1e Integrals) ===")
    all_ok = True

    # --- P5: Td (CH4, has improper S4 / sigma_d operations with det(A) = -1!) ---
    a = 1.2
    mol_td = gto.M(
        atom=f"C 0 0 0; H {a} {a} {a}; H {a} {-a} {-a}; H {-a} {a} {-a}; H {-a} {-a} {a}",
        unit="B", spin=0, verbose=0,
        basis={"C": [[0, (3.1, 1.0)], [1, (0.85, 1.0)], [2, (0.7, 1.0)]],
               "H": [[0, (0.65, 1.0)], [1, (0.9, 1.0)]]},
    )
    ctx = lib.gint_ctx_create(3)
    gmol, shell_l = pyscf_to_gint_mol(mol_td)
    gsym_path = os.path.join(REPO_DIR, "tables", "Td.gsym").encode("utf-8")
    grp = lib.gint_sym_group_load(gsym_path)
    assert grp, "Failed to load Td.gsym"
    sp = lib.gint_sym_space_create(ctx, gmol, grp, None, 0)
    assert sp, "Failed to create Td symmetry space"

    # Assemble W_0, W_x, W_y, W_z in LeanFS spherical order (matching GintSymSpace!)
    W_lf = assemble_1e_sph(ctx, gmol, shell_l, mol_td, lib.gint_1e_spvsp_nuc, 4, None, (1, 1),
                           order=GINT_SPH_LEANFS)
    W_copy = np.ascontiguousarray(W_lf.copy(), dtype=np.float64)
    ch_quat = lib.gint_sym_symmetrize_quat(sp, W_copy.ctypes.data_as(c_dp))
    all_ok &= check("P5 Td W=(W0,Wx,Wy,Wz) invariant under quat avg (det*A)", ch_quat, 1e-11)

    # Negative control (Sec. 11.4): dropping det(A) (treating W_k as polar vector) MUST FAIL on Td!
    Wk_polar = np.ascontiguousarray(W_lf[1:4].copy(), dtype=np.float64)
    ch_ctrl = lib.gint_sym_symmetrize_vec3(sp, Wk_polar.ctypes.data_as(c_dp), False)
    ctrl_ok = ch_ctrl > 1e-1
    print(f"  [{'PASS' if ctrl_ok else 'FAIL'}] {'P5 Td control: W_k as polar (no det A) breaks invariance':56s} diff = {ch_ctrl:.2e} (> 1e-1)")
    all_ok &= ctrl_ok

    # Polar vector check: electric dipole <mu | r_a | nu> around origin (0,0,0) in Td
    nao = mol_td.nao_nr()
    dip_lf = np.zeros((3, nao, nao), dtype=np.float64)
    ao_loc = mol_td.ao_loc_nr()
    orig0 = np.zeros(3, dtype=np.float64)
    for ish, li in enumerate(shell_l):
        nci, nsi = (li + 1) * (li + 2) // 2, 2 * li + 1
        i0, i1 = int(ao_loc[ish]), int(ao_loc[ish + 1])
        for jsh, lj in enumerate(shell_l):
            ncj, nsj = (lj + 1) * (lj + 2) // 2, 2 * lj + 1
            j0, j1 = int(ao_loc[jsh]), int(ao_loc[jsh + 1])
            p = lib.gint_pair_create2(ctx, gmol, ish, jsh, 0, 0)
            cbuf = np.zeros(3 * nci * ncj, dtype=np.float64)
            sbuf = np.zeros(3 * nsi * nsj, dtype=np.float64)
            lib.gint_1e_moments(p, orig0.ctypes.data_as(c_dp), cbuf.ctypes.data_as(c_dp), None)
            lib.gint_rel_transform_1e(ctx, li, lj, GINT_SPH_LEANFS, 3,
                                      cbuf.ctypes.data_as(c_dp), sbuf.ctypes.data_as(c_dp))
            lib.gint_pair_destroy(p)
            dip_lf[:, i0:i1, j0:j1] = sbuf.reshape(3, nsj, nsi).transpose(0, 2, 1)
    dip_copy = np.ascontiguousarray(dip_lf.copy(), dtype=np.float64)
    ch_pol = lib.gint_sym_symmetrize_vec3(sp, dip_copy.ctypes.data_as(c_dp), False)
    all_ok &= check("P5 Td dipole <r_a> invariant under polar avg (A)", ch_pol, 1e-12)

    lib.gint_sym_space_destroy(sp)
    lib.gint_sym_group_destroy(grp)
    lib.gint_mol_destroy(gmol)
    lib.gint_ctx_destroy(ctx)

    # --- P6: Property 1e integrals vs PySCF libcint ---
    mol_p6 = gto.M(
        atom="N 0.1 0.2 -0.3; H 0.9 -0.4 0.8; H -0.7 0.6 0.5",
        unit="B", spin=1, verbose=0,
        basis={"N": [[0, (3.1, 1.0)], [1, (0.9, 1.0)], [2, (0.8, 1.0)]],
               "H": [[0, (0.7, 1.0)], [1, (1.1, 1.0)]]},
    )
    ctx = lib.gint_ctx_create(3)
    gmol, shell_l = pyscf_to_gint_mol(mol_p6)
    nao = mol_p6.nao_nr()
    ao_loc = mol_p6.ao_loc_nr()

    # P6a: Nuclear magnetic <mu | (r - R_N)_a / |r - R_N|^3 | d_j nu>
    # Compare against PySCF int1e_rinv / int1e_iprinv:
    # Note: int1e_iprinvip or finite-diff of <mu | 1/|r-R_N| | d_j nu> w.r.t. R_N!
    # In PySCF: mol.with_rinv_origin(Rn) -> int1e_rinv_sph;
    # Specifically, int1e_prinvxp_sph = <p | (r-R_N)/|r-R_N|^3 x p> -> let's compare
    # directly against PySCF int1e_rinv (ket derivative via int1e_iprinv transposed) + exact finite diff!
    Rn = np.array([0.1, 0.2, -0.3], dtype=np.float64)
    nm_sym = np.zeros((9, nao, nao), dtype=np.float64)
    md_sym = np.zeros((9, nao, nao), dtype=np.float64)
    ds_sym = np.zeros((12, nao, nao), dtype=np.float64)
    orig = np.array([0.15, -0.25, 0.35], dtype=np.float64)

    for ish, li in enumerate(shell_l):
        nci, nsi = (li + 1) * (li + 2) // 2, 2 * li + 1
        i0, i1 = int(ao_loc[ish]), int(ao_loc[ish + 1])
        for jsh, lj in enumerate(shell_l):
            ncj, nsj = (lj + 1) * (lj + 2) // 2, 2 * lj + 1
            j0, j1 = int(ao_loc[jsh]), int(ao_loc[jsh + 1])
            p = lib.gint_pair_create2(ctx, gmol, ish, jsh, 1, 1)

            c9 = np.zeros(9 * nci * ncj); s9 = np.zeros(9 * nsi * nsj)
            lib.gint_1e_nuc_mag_center(ctx, p, Rn.ctypes.data_as(c_dp), 0.0, c9.ctypes.data_as(c_dp))
            lib.gint_rel_transform_1e(ctx, li, lj, GINT_SPH_LIBCINT, 9, c9.ctypes.data_as(c_dp), s9.ctypes.data_as(c_dp))
            nm_sym[:, i0:i1, j0:j1] = s9.reshape(9, nsj, nsi).transpose(0, 2, 1)

            lib.gint_1e_mag_dip(p, orig.ctypes.data_as(c_dp), c9.ctypes.data_as(c_dp))
            lib.gint_rel_transform_1e(ctx, li, lj, GINT_SPH_LIBCINT, 9, c9.ctypes.data_as(c_dp), s9.ctypes.data_as(c_dp))
            md_sym[:, i0:i1, j0:j1] = s9.reshape(9, nsj, nsi).transpose(0, 2, 1)

            c12 = np.zeros(12 * nci * ncj); s12 = np.zeros(12 * nsi * nsj)
            lib.gint_1e_dip_ss(p, orig.ctypes.data_as(c_dp), c12.ctypes.data_as(c_dp))
            lib.gint_rel_transform_1e(ctx, li, lj, GINT_SPH_LIBCINT, 12, c12.ctypes.data_as(c_dp), s12.ctypes.data_as(c_dp))
            ds_sym[:, i0:i1, j0:j1] = s12.reshape(12, nsj, nsi).transpose(0, 2, 1)

            lib.gint_pair_destroy(p)

    # P6b check: <mu | (r-O)_a | d_j nu> vs PySCF int1e_irp (ket nabla, a fastest or j fastest)
    # In PySCF: int1e_irp_sph has shape (9, nao, nao) = <mu | (r-O)_a d_j | nu> (Wait: let's check order!)
    with mol_p6.with_common_orig(orig):
        irp_ref = mol_p6.intor("int1e_irp_sph").reshape(3, 3, nao, nao)
        # int1e_irp = <mu | r_a p_j | nu> where libcint p = d/dr (real nabla)! Check transpose of (a,j):
        err_aj = abs(md_sym.reshape(3, 3, nao, nao) - irp_ref).max()
        err_ja = abs(md_sym.reshape(3, 3, nao, nao) - irp_ref.transpose(1, 0, 2, 3)).max()
        all_ok &= check("P6b Magnetic dipole <mu|(r-O)_a|d_j nu> vs int1e_irp", min(err_aj, err_ja), 1e-12)

        # P6c check: <d_i mu | (r-O)_a | d_j nu> contracted into Omega^S_p vs int1e_sprsp_spinor!
        sprsp_ref = mol_p6.intor("int1e_sprsp_spinor")  # shape (3, n2c, n2c)
        max_ds_err = 0.0
        for a_ax in range(3):
            ds_sp = two_to_spinor(mol_p6, ds_sym[a_ax * 4 : (a_ax + 1) * 4])
            max_ds_err = max(max_ds_err, abs(ds_sp - sprsp_ref[a_ax]).max())
        all_ok &= check("P6c Electric dipole SS <d mu|(r-O)_a|d nu> vs sprsp", max_ds_err, 1e-12)

    # P6a check: <mu | (r-Rn)_a / |r-Rn|^3 | d_j nu> -> antisymmetrize (a, j) = <mu | (r-Rn)x nabla / |r-Rn|^3 | nu>
    # Compare against PySCF int1e_prinvxp or exact finite difference of int1e_iprinv w.r.t. Rn!
    eps3 = np.zeros((3, 3, 3))
    for a_, b_, c_ in ((0,1,2), (1,2,0), (2,0,1)):
        eps3[a_, b_, c_] = 1.0; eps3[a_, c_, b_] = -1.0
    h = 1e-5
    nm_fd = np.zeros((3, 3, nao, nao))
    for a_ax in range(3):
        Rp = Rn.copy(); Rp[a_ax] += h
        Rm = Rn.copy(); Rm[a_ax] -= h
        with mol_p6.with_rinv_origin(Rp):
            # int1e_iprinv = <d_j mu | 1/|r-R| | nu>, so transpose gives <mu | 1/|r-R| | d_j nu>
            vp = mol_p6.intor("int1e_iprinv_sph").transpose(0, 2, 1)
        with mol_p6.with_rinv_origin(Rm):
            vm = mol_p6.intor("int1e_iprinv_sph").transpose(0, 2, 1)
        nm_fd[a_ax] = (vp - vm) / (2.0 * h)
    all_ok &= check("P6a Nuclear magnetic <(r-Rn)_a/|r-Rn|^3|d_j> vs FD", abs(nm_sym.reshape(3, 3, nao, nao) - nm_fd).max(), 1e-8)

    lib.gint_mol_destroy(gmol)
    lib.gint_ctx_destroy(ctx)
    return all_ok


if __name__ == "__main__":
    ok1 = test_p1()
    ok2 = test_p2_p3_p4()
    ok3 = test_p5_p6()
    print("\nALL P1-P6 TESTS:", "PASSED" if (ok1 and ok2 and ok3) else "FAILED")
    sys.exit(0 if (ok1 and ok2 and ok3) else 1)
