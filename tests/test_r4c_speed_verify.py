#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
# Copyright (c) 2026 Hiroaki Honda and Takeshi Noro
"""
test_r4c_speed_verify.py -- Comprehensive verification of all acceptance criteria
from REQUEST_to_symgint_r4c_speed (2026-12-23):
  1. Td and Oh with s, p, d, f shells: J/K skeleton+avg == full (< 1e-12 rel)
     for Coulomb, Gaunt, and Breit
  2. Schwarz screening thresh sweep (1e-13, 1e-10, 1e-8, 1e-6, 1e30):
     monotonic error and monotonic quartet count reduction
  3. GintRJKPlan reuse + lock-free parallel partitioning (part=0,1 of nparts=2)
     matches single-part run to < 1e-14
  4. GintRBlock Schwarz upper bounds in gint_sym_r2e_visit hold for every
     representative (including Breit <= Gaunt bound)
  5. Negative control: dropping z_p permutation sign breaks (SS|SS)

Run with:
    python3 tests/test_r4c_speed_verify.py
"""

from __future__ import annotations

import ctypes as C
import os
import sys
import time
import numpy as np

REPO_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
lib = C.CDLL(os.path.join(REPO_DIR, "libsymgint.so"))

vp, dp, ci, cd, cb, cl, cui, cp, csz = (
    C.c_void_p, C.POINTER(C.c_double), C.c_int, C.c_double,
    C.c_bool, C.c_long, C.c_uint, C.c_char_p, C.c_size_t
)

class GintRJKOpts(C.Structure):
    _fields_ = [
        ("do_coulomb",    cb),
        ("do_ssss",       cb),
        ("do_gaunt",      cb),
        ("do_gauge",      cb),
        ("use_skeleton",  cb),
        ("do_symmetrize", cb),
        ("c_light",       cd),
        ("thresh",        cd),
    ]

class GintSym2eStats(C.Structure):
    _fields_ = [("n_quartets_w", cl), ("n_quartets_eval", cl), ("res_local", cd)]

class GintRBlock(C.Structure):
    _fields_ = [
        ("dim",           ci * 4),
        ("llll",          dp),
        ("ssll",          dp),
        ("llss",          dp),
        ("ssss",          dp),
        ("gaunt_lsls",    dp),
        ("gaunt_lssl",    dp),
        ("gauge_lsls",    dp),
        ("gauge_lssl",    dp),
        ("schwarz_llll",  cd),
        ("schwarz_ssll",  cd),
        ("schwarz_llss",  cd),
        ("schwarz_ssss",  cd),
        ("schwarz_gaunt", cd),
    ]

VISIT_CB = C.CFUNCTYPE(ci, vp, C.POINTER(ci), cd, C.POINTER(GintRBlock))

def sig(n, r, *a):
    f = getattr(lib, n); f.restype = r; f.argtypes = list(a); return f

ctxc  = sig("gint_ctx_create", vp, ci)
ctxd  = sig("gint_ctx_destroy", None, vp)
molc  = sig("gint_mol_create", vp, ci, dp, dp, ci)
setsh = sig("gint_mol_set_shell", ci, vp, ci, ci, ci, ci, dp, dp)
mold  = sig("gint_mol_destroy", None, vp)
gl    = sig("gint_sym_group_load", vp, cp, cp, csz)
gd    = sig("gint_sym_group_destroy", None, vp)
spc   = sig("gint_sym_space_create", vp, vp, vp, vp, cp, csz)
spd   = sig("gint_sym_space_destroy", None, vp)
symq  = sig("gint_sym_symmetrize_quat", None, vp, dp)
planc = sig("gint_rjk_plan_create", vp, vp, vp, vp, cui, cb)
pland = sig("gint_rjk_plan_destroy", None, vp)
prun  = sig("gint_sym_rjk_plan_run", ci, vp, C.POINTER(GintRJKOpts), ci, ci, *[dp]*8, C.POINTER(GintSym2eStats))
rjk   = sig("gint_sym_rjk", ci, vp, vp, vp, C.POINTER(GintRJKOpts), *[dp]*8, C.POINTER(GintSym2eStats))
visit = sig("gint_sym_r2e_visit", ci, vp, vp, vp, cui, cb, cb, VISIT_CB, vp, C.POINTER(GintSym2eStats))
c2s   = sig("gint_get_c2s", vp, vp, ci, ci)
pairc = sig("gint_rpair_create", vp, vp, vp, ci, ci, cui, vp, vp)
paird = sig("gint_rpair_destroy", None, vp)
workc = sig("gint_rwork_create", vp, ci)
workd = sig("gint_rwork_destroy", None, vp)
quart = sig("gint_r2e_quartet", None, vp, vp, vp, vp, *[dp]*8)

P = lambda a: a.ctypes.data_as(dp)

BAD = 0
def check(name: str, ok: bool, msg: str = ""):
    global BAD
    if not ok:
        BAD += 1
    print(f"  [{'PASS' if ok else 'FAIL'}] {name:56s} {msg}", flush=True)

def build_mol(at, sh):
    x = np.array(at, float).ravel()
    z = np.ones(len(at), float)
    m = molc(len(at), P(z), P(x), len(sh))
    for i, (a, l, e) in enumerate(sh):
        assert setsh(m, i, a, l, 1, P(np.array([float(e)])), P(np.array([1.0]))) == 0
    return m

def make_sym_densities(sp, nao, seed=42):
    """Create Td/Oh-invariant real quaternion densities D_ll, D_ss, D_ls."""
    rng = np.random.default_rng(seed)
    D = []
    for _ in range(3):
        A = rng.normal(size=(4, nao, nao))
        # Make D[0] symmetric, D[1..3] antisymmetric (like real closed-shell DHF densities)
        A[0] = 0.5 * (A[0] + A[0].T)
        for k in range(1, 4):
            A[k] = 0.5 * (A[k] - A[k].T)
        A = np.ascontiguousarray(A, dtype=np.float64)
        symq(sp, P(A))
        D.append(A)
    return D

def run_all():
    ctx = ctxc(6)
    err = C.create_string_buffer(256)
    c_light = 137.035999084

    print("=== Verification of REQUEST_to_symgint_r4c_speed (Items 1-4 & Sec 6) ===")

    # -------------------------------------------------------------------------
    # 1. Td & Oh with ALL of s, p, d, f shells: skeleton+avg == full (< 1e-12)
    # -------------------------------------------------------------------------
    a_td = 1.2
    td_at = [(0,0,0), (a_td,a_td,a_td), (a_td,-a_td,-a_td), (-a_td,a_td,-a_td), (-a_td,-a_td,a_td)]
    td_sh = [(0,0,1.5), (0,1,1.1), (0,2,0.9), (0,3,0.7)] + [(i,0,0.8) for i in range(1,5)] + [(i,1,0.6) for i in range(1,5)]

    d_oh = 2.8
    oh_at = [(0,0,0), (d_oh,0,0), (-d_oh,0,0), (0,d_oh,0), (0,-d_oh,0), (0,0,d_oh), (0,0,-d_oh)]
    oh_sh = [(0,0,2.1), (0,1,1.3), (0,2,0.85), (0,3,0.65)] + [(i,0,1.1) for i in range(1,7)] + [(i,1,0.7) for i in range(1,7)]

    for grp_name, at, sh in [("Td", td_at, td_sh), ("Oh", oh_at, oh_sh)]:
        m = build_mol(at, sh)
        g = gl(os.path.join(REPO_DIR, "tables", f"{grp_name}.gsym").encode(), err, 256)
        assert g, err.value.decode()
        sp = spc(ctx, m, g, err, 256)
        assert sp, err.value.decode()
        nao = sum(2 * l + 1 for _, l, _ in sh)
        D = make_sym_densities(sp, nao, seed=10 if grp_name == "Td" else 20)

        for tag, do_g, do_b in [("Coulomb", False, False), ("Coulomb+Breit", True, True)]:
            outs = {}
            stats = {}
            for mode, skel in [("full", False), ("skel", True)]:
                o = [np.zeros((4, nao, nao)) for _ in range(5)]
                st = GintSym2eStats()
                op = GintRJKOpts(True, True, do_g, do_b, skel, True, c_light, 0.0)
                assert rjk(ctx, m, sp, C.byref(op), P(D[0]), P(D[1]), P(D[2]),
                           P(o[0]), P(o[1]), P(o[2]), P(o[3]), P(o[4]), C.byref(st)) == 0
                outs[mode] = o
                stats[mode] = st
            rel = max(
                abs(outs["skel"][i] - outs["full"][i]).max() / max(abs(outs["full"][i]).max(), 1e-30)
                for i in range(5)
            )
            check(f"{grp_name} (s,p,d,f) {tag} skel+avg == full", rel < 1e-12,
                  f"rel={rel:.2e} ({stats['skel'].n_quartets_eval}/{stats['skel'].n_quartets_w} q)")

        # ---------------------------------------------------------------------
        # 2. Plan reuse + 2-part parallel partitioning == 1-part exact
        # ---------------------------------------------------------------------
        if grp_name == "Td":
            pl = planc(ctx, m, sp, 15, True)
            assert pl
            op1 = GintRJKOpts(True, True, True, True, True, True, c_light, 0.0)
            ref = [np.zeros((4, nao, nao)) for _ in range(5)]
            assert prun(pl, C.byref(op1), 0, 1, P(D[0]), P(D[1]), P(D[2]),
                        P(ref[0]), P(ref[1]), P(ref[2]), P(ref[3]), P(ref[4]), None) == 0
            p0 = [np.zeros((4, nao, nao)) for _ in range(5)]
            p1 = [np.zeros((4, nao, nao)) for _ in range(5)]
            assert prun(pl, C.byref(op1), 0, 2, P(D[0]), P(D[1]), P(D[2]),
                        P(p0[0]), P(p0[1]), P(p0[2]), P(p0[3]), P(p0[4]), None) == 0
            assert prun(pl, C.byref(op1), 1, 2, P(D[0]), P(D[1]), P(D[2]),
                        P(p1[0]), P(p1[1]), P(p1[2]), P(p1[3]), P(p1[4]), None) == 0
            comb = [np.ascontiguousarray(p0[i] + p1[i]) for i in range(5)]
            for i in range(5):
                symq(sp, P(comb[i]))
            rel_p = max(abs(comb[i] - ref[i]).max() / max(abs(ref[i]).max(), 1e-30) for i in range(5))
            check("Td GintRJKPlan 2-part split + avg == 1-part", rel_p < 1e-14, f"rel={rel_p:.2e}")

            # -----------------------------------------------------------------
            # 3. Schwarz screening thresh sweep (monotonic error & quartet count)
            # -----------------------------------------------------------------
            # Use a well-separated pair of distant shells so screening actively skips quartets
            far_at = [(0,0,0), (6.0,6.0,6.0), (6.0,-6.0,-6.0), (-6.0,6.0,-6.0), (-6.0,-6.0,6.0)]
            far_sh = [(0,0,3.0), (0,1,2.0), (0,2,1.5)] + [(i,0,2.5) for i in range(1,5)] + [(i,1,1.8) for i in range(1,5)]
            mf = build_mol(far_at, far_sh)
            spf = spc(ctx, mf, g, err, 256)
            naof = sum(2 * l + 1 for _, l, _ in far_sh)
            Df = make_sym_densities(spf, naof, seed=99)
            plf = planc(ctx, mf, spf, 15, True)

            def eval_th(th):
                o = [np.zeros((4, naof, naof)) for _ in range(5)]
                st = GintSym2eStats()
                op = GintRJKOpts(True, True, True, True, True, True, c_light, th)
                assert prun(plf, C.byref(op), 0, 1, P(Df[0]), P(Df[1]), P(Df[2]),
                            P(o[0]), P(o[1]), P(o[2]), P(o[3]), P(o[4]), C.byref(st)) == 0
                return o, st.n_quartets_eval

            ref_f, n_ref = eval_th(0.0)
            ths = [1e-13, 1e-10, 1e-8, 1e-6, 1e30]
            errs = []
            cnts = []
            for th in ths:
                o, ne = eval_th(th)
                e_max = max(abs(o[i] - ref_f[i]).max() for i in range(5))
                errs.append(e_max)
                cnts.append(ne)
            mono_cnt = all(cnts[i] >= cnts[i+1] for i in range(len(cnts)-1)) and cnts[-1] == 0 and cnts[0] < n_ref
            ref_mag = max(abs(ref_f[i]).max() for i in range(5))
            mono_err = (errs[0] < 1e-11) and (errs[1] < 1e-8) and (errs[2] < 1e-6) and (errs[-1] > 0.5 * ref_mag)
            check("Schwarz thresh sweep: monotonic counts & 1e30->0", mono_cnt,
                  f"evals={cnts} (unscreened={n_ref})")
            check("Schwarz thresh sweep: error tracks thresh", mono_err,
                  f"errs={[f'{x:.1e}' for x in errs]}")
            pland(plf); spd(spf); mold(mf)

            # -----------------------------------------------------------------
            # 4. GintRBlock Schwarz bounds in gint_sym_r2e_visit
            # -----------------------------------------------------------------
            viol = [0.0, 0.0, 0.0, 0.0, 0.0]
            @VISIT_CB
            def vcb(user, Q0, wt, bp):
                b = bp.contents
                n = b.dim[0] * b.dim[1] * b.dim[2] * b.dim[3]
                llll = np.ctypeslib.as_array(b.llll, shape=(n,))
                ssll = np.ctypeslib.as_array(b.ssll, shape=(4*n,))
                ssss = np.ctypeslib.as_array(b.ssss, shape=(16*n,))
                glsls = np.ctypeslib.as_array(b.gaunt_lsls, shape=(16*n,))
                blsls = np.ctypeslib.as_array(b.gauge_lsls, shape=(16*n,))
                breit = -glsls + 0.5 * blsls
                viol[0] = max(viol[0], float(abs(llll).max())  - b.schwarz_llll)
                viol[1] = max(viol[1], float(abs(ssll).max())  - b.schwarz_ssll)
                viol[2] = max(viol[2], float(abs(ssss).max())  - b.schwarz_ssss)
                viol[3] = max(viol[3], float(abs(glsls).max()) - b.schwarz_gaunt)
                viol[4] = max(viol[4], float(abs(breit).max()) - b.schwarz_gaunt)
                return 0
            st_v = GintSym2eStats()
            assert visit(ctx, m, sp, 15, True, True, vcb, None, C.byref(st_v)) == 0
            check("GintRBlock Schwarz bounds (LL/SS/Gaunt/Breit)", max(viol) <= 1e-12,
                  f"max_viol={[f'{x:.1e}' for x in viol]}")
            pland(pl)

        spd(sp); gd(g); mold(m)

    # -------------------------------------------------------------------------
    # 5. Negative control: dropping z_p permutation sign breaks (SS|SS)
    # -------------------------------------------------------------------------
    at4 = ((0,0,0), (1.1,0.2,-0.3), (-0.4,0.9,0.6), (0.3,-0.8,1.0))
    ls4 = (2, 1, 3, 1)
    m4 = build_mol(at4, [(i, l, 0.8 + 0.2*i) for i, l in enumerate(ls4)])
    T4 = [c2s(ctx, l, 2) for l in ls4]
    d4 = [2*l + 1 for l in ls4]
    n4 = int(np.prod(d4))
    w4 = workc(24)
    p01, p10, p23 = pairc(ctx, m4, 0, 1, 3, T4[0], T4[1]), pairc(ctx, m4, 1, 0, 3, T4[1], T4[0]), pairc(ctx, m4, 2, 3, 3, T4[2], T4[3])
    s01 = np.zeros(16 * n4); s10 = np.zeros(16 * n4)
    quart(ctx, p01, p23, w4, None, None, None, P(s01), None, None, None, None)
    quart(ctx, p10, p23, w4, None, None, None, P(s10), None, None, None, None)
    s01 = s01.reshape((4, 4, d4[0], d4[1], d4[2], d4[3]))
    s10 = s10.reshape((4, 4, d4[1], d4[0], d4[2], d4[3]))
    err_no_z = float(abs(s01.swapaxes(2, 3) - s10).max() / abs(s10).max())
    check("NegCtrl: dropping z_p sign on SS|SS swap fails", err_no_z > 0.1, f"rel_diff={err_no_z:.2e}")
    paird(p01); paird(p10); paird(p23); workd(w4); mold(m4)
    ctxd(ctx)

if __name__ == "__main__":
    run_all()
    print("\nSPEED/VERIFY RESULT:", "ALL PASSED" if BAD == 0 else f"{BAD} FAILED")
    sys.exit(0 if BAD == 0 else 1)
