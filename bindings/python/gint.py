"""
gint.py  --  Python ctypes FFI binding for SymGINT (libsymgint.so).

Requires only Python stdlib (ctypes) + NumPy.

Quick start:
    from gint import Gint
    with Gint(tables_dir="tables") as g:
        sys = g.system(["O", "H", "H"], [[0,0,0], [0,1.4304,1.1072], [0,-1.4304,1.1072]], "MCP-DZP")
        S, H = sys.ovl(), sys.hcore()
        eri  = sys.eri_full()
        J, K = sys.jk(D)
        sym  = sys.symmetry("C2v")
"""

import ctypes as ct
import os
import numpy as np

_P = ct.c_void_p
_I = ct.c_int
_L = ct.c_long
_D = ct.c_double
_S = ct.c_char_p
_PI = ct.POINTER(ct.c_int)
_PL = ct.POINTER(ct.c_long)
_PD = ct.POINTER(ct.c_double)


def _find_lib(lib_path=None):
    if lib_path:
        return lib_path
    env = os.environ.get("LIBSYMGINT_PATH") or os.environ.get("LIBGINT_C_PATH")
    if env and os.path.isfile(env):
        return env
    here = os.path.dirname(os.path.abspath(__file__))
    for cand in (
        os.path.join(here, "..", "..", "libsymgint.so"),
        os.path.join(here, "libsymgint.so"),
        "libsymgint.so",
        os.path.join(here, "..", "..", "libgint_c.so"),
    ):
        if os.path.isfile(cand):
            return os.path.abspath(cand)
    return "libsymgint.so"


def _load_cdll(lib_path=None):
    lib = ct.CDLL(_find_lib(lib_path))
    sigs = [
        ("gint_ffi_open",                 _P,  [_S, _I]),
        ("gint_ffi_close",                None,[_P]),
        ("gint_ffi_last_error",           _S,  [_P]),
        ("gint_ffi_load_gbas",            _I,  [_P, _S]),
        ("gint_ffi_load_gmcp",            _I,  [_P, _S]),
        ("gint_ffi_sys_create",           _P,  [_P, _I, _PI, _PD, _S]),
        ("gint_ffi_sys_create_sym",       _P,  [_P, _I, ct.POINTER(_S), _PD, _S]),
        ("gint_ffi_builder_new",          _P,  [_P]),
        ("gint_ffi_builder_free",         None,[_P]),
        ("gint_ffi_builder_add_atom",     _I,  [_P, _I, _D, _D, _D, _S, _S]),
        ("gint_ffi_builder_add_shell",    _I,  [_P, _I, _I, _I, _PD, _PD, _I]),
        ("gint_ffi_builder_set_mcp_local",_I,  [_P, _I, _D, _I, _PI, _PD, _PD]),
        ("gint_ffi_builder_add_mcp_core", _I,  [_P, _I, _I, _D, _I, _PD, _PD]),
        ("gint_ffi_builder_finish",       _P,  [_P]),
        ("gint_ffi_sys_destroy",          None,[_P]),
        ("gint_ffi_sys_natm",             _I,  [_P]),
        ("gint_ffi_sys_nshell",           _I,  [_P]),
        ("gint_ffi_sys_nao",              _I,  [_P, _I]),
        ("gint_ffi_sys_nelec",            _I,  [_P]),
        ("gint_ffi_sys_enuc",             _D,  [_P]),
        ("gint_ffi_sys_has_mcp",          _I,  [_P]),
        ("gint_ffi_sys_use_sph",          _I,  [_P]),
        ("gint_ffi_sys_shell_info",       _I,  [_P, _I, _PI, _PI, _PI]),
        ("gint_ffi_1e_ovl",               _I,  [_P, _P, _I, _PD]),
        ("gint_ffi_1e_kin",               _I,  [_P, _P, _I, _PD]),
        ("gint_ffi_1e_nuc",               _I,  [_P, _P, _I, _PD]),
        ("gint_ffi_1e_hcore",             _I,  [_P, _P, _I, _PD]),
        ("gint_ffi_1e_dipole",            _I,  [_P, _P, _I, _PD, _PD]),
        ("gint_ffi_2e_full",              _I,  [_P, _P, _I, _PD]),
        ("gint_ffi_2e_shell",             _I,  [_P, _P, _I, _I, _I, _I, _I, _PD]),
        ("gint_ffi_jk",                   _I,  [_P, _P, _I, _PD, _PD, _PD]),
        ("gint_ffi_jengine",              _I,  [_P, _P, _I, _D, _PD, _PD]),
        ("gint_ffi_sym_create",           _P,  [_P, _P, _S]),
        ("gint_ffi_sym_destroy",          None,[_P]),
        ("gint_ffi_sym_nao",              _I,  [_P]),
        ("gint_ffi_sym_nsh",              _I,  [_P]),
        ("gint_ffi_sym_nirr",             _I,  [_P]),
        ("gint_ffi_sym_sh_info",          _I,  [_P, _I, _PI, _PI, _PI]),
        ("gint_ffi_sym_find_irrep",       _I,  [_P, _S]),
        ("gint_ffi_sym_F",                _I,  [_P, _PD]),
        ("gint_ffi_sym_diagnostics",      _I,  [_P, _PD, _PD, _PD]),
        ("gint_ffi_sym_1e_reduce",        _I,  [_P, _P, _I, _PD, _PD, _PD]),
        ("gint_ffi_sym_2e_build",         _P,  [_P, _P, _I, _PL, _PL]),
        ("gint_ffi_x2e_destroy",          None,[_P]),
        ("gint_ffi_x2e_get",              _D,  [_P, _I, _I, _I, _I, _I]),
        ("gint_ffi_x2e_count",            _L,  [_P]),
        ("gint_ffi_x2e_trace_diag",       _D,  [_P]),
        ("gint_ffi_sym_jk",               _I,  [_P, _P, _PD, _I, _PD, _PD]),
    ]
    for name, res, args in sigs:
        fn = getattr(lib, name)
        fn.restype = res
        fn.argtypes = args
    return lib


class GintError(RuntimeError):
    pass


class SymX2e:
    """Reduced 2E integral table X^kappa(ab; cd)."""

    def __init__(self, lib, ptr, n_quartets_w, n_quartets_eval):
        self._lib = lib
        self._ptr = ptr
        self.n_quartets_w = n_quartets_w
        self.n_quartets_eval = n_quartets_eval

    def close(self):
        if self._ptr:
            self._lib.gint_ffi_x2e_destroy(self._ptr)
            self._ptr = None

    def __del__(self):
        self.close()

    def __len__(self):
        return int(self._lib.gint_ffi_x2e_count(self._ptr))

    def get(self, a, b, c, d, kappa):
        return float(self._lib.gint_ffi_x2e_get(self._ptr, a, b, c, d, kappa))

    def trace_diag(self):
        return float(self._lib.gint_ffi_x2e_trace_diag(self._ptr))


class SymSpace:
    """Symmetry-adapted orbital space for a molecule (LeanFS SHELL_ENGINE)."""

    def __init__(self, sess, sys_obj, ptr):
        self._sess = sess
        self._sys = sys_obj  # keep parent alive
        self._lib = sess._lib
        self._ptr = ptr

    def close(self):
        if self._ptr:
            self._lib.gint_ffi_sym_destroy(self._ptr)
            self._ptr = None

    def __del__(self):
        self.close()

    @property
    def nao(self):
        return int(self._lib.gint_ffi_sym_nao(self._ptr))

    @property
    def nsh(self):
        return int(self._lib.gint_ffi_sym_nsh(self._ptr))

    @property
    def nirr(self):
        return int(self._lib.gint_ffi_sym_nirr(self._ptr))

    def find_irrep(self, label):
        return int(self._lib.gint_ffi_sym_find_irrep(self._ptr, label.encode("utf-8")))

    def diagnostics(self):
        c, i, o = _D(), _D(), _D()
        self._lib.gint_ffi_sym_diagnostics(self._ptr, ct.byref(c), ct.byref(i), ct.byref(o))
        return {"comm_err_S": c.value, "inter_err": i.value, "ortho_err": o.value}

    def F_matrix(self):
        n = self.nao
        arr = np.empty((n, n), dtype=np.float64, order="F")
        self._lib.gint_ffi_sym_F(self._ptr, arr.ctypes.data_as(_PD))
        return arr

    def reduce_1e(self, use_skeleton=True):
        nsh = self.nsh
        S_r = np.zeros((nsh, nsh), dtype=np.float64)
        H_r = np.zeros((nsh, nsh), dtype=np.float64)
        res = _D()
        rc = self._lib.gint_ffi_sym_1e_reduce(
            self._sess._ptr, self._ptr, 1 if use_skeleton else 0,
            S_r.ctypes.data_as(_PD), H_r.ctypes.data_as(_PD), ct.byref(res)
        )
        if rc != 0:
            raise GintError(self._sess.last_error())
        return S_r, H_r, res.value

    def build_2e(self, mode=0):
        nw, ne = _L(), _L()
        p = self._lib.gint_ffi_sym_2e_build(
            self._sess._ptr, self._ptr, int(mode), ct.byref(nw), ct.byref(ne)
        )
        if not p:
            raise GintError(self._sess.last_error())
        return SymX2e(self._lib, p, nw.value, ne.value)

    def jk(self, D_ao, use_skeleton=True):
        D = np.ascontiguousarray(D_ao, dtype=np.float64)
        n = self.nao
        J = np.zeros((n, n), dtype=np.float64)
        K = np.zeros((n, n), dtype=np.float64)
        rc = self._lib.gint_ffi_sym_jk(
            self._sess._ptr, self._ptr, D.ctypes.data_as(_PD),
            1 if use_skeleton else 0,
            J.ctypes.data_as(_PD), K.ctypes.data_as(_PD)
        )
        if rc != 0:
            raise GintError(self._sess.last_error())
        return J, K


class System:
    """Assembled molecule + basis set (+ optional MCP)."""

    def __init__(self, sess, ptr):
        self._sess = sess
        self._lib = sess._lib
        self._ptr = ptr

    def close(self):
        if self._ptr:
            self._lib.gint_ffi_sys_destroy(self._ptr)
            self._ptr = None

    def __del__(self):
        self.close()

    @property
    def natm(self):
        return int(self._lib.gint_ffi_sys_natm(self._ptr))

    @property
    def nshell(self):
        return int(self._lib.gint_ffi_sys_nshell(self._ptr))

    @property
    def nelec(self):
        return int(self._lib.gint_ffi_sys_nelec(self._ptr))

    @property
    def e_nuc(self):
        return float(self._lib.gint_ffi_sys_enuc(self._ptr))

    @property
    def has_mcp(self):
        return bool(self._lib.gint_ffi_sys_has_mcp(self._ptr))

    @property
    def use_sph(self):
        return bool(self._lib.gint_ffi_sys_use_sph(self._ptr))

    def nao(self, sph=True):
        return int(self._lib.gint_ffi_sys_nao(self._ptr, 1 if sph else 0))

    def _mat1e(self, fn, sph=True):
        n = self.nao(sph)
        out = np.zeros((n, n), dtype=np.float64)
        rc = fn(self._sess._ptr, self._ptr, 1 if sph else 0, out.ctypes.data_as(_PD))
        if rc != 0:
            raise GintError(self._sess.last_error())
        return out

    def ovl(self, sph=True):   return self._mat1e(self._lib.gint_ffi_1e_ovl, sph)
    def kin(self, sph=True):   return self._mat1e(self._lib.gint_ffi_1e_kin, sph)
    def nuc(self, sph=True):   return self._mat1e(self._lib.gint_ffi_1e_nuc, sph)
    def hcore(self, sph=True): return self._mat1e(self._lib.gint_ffi_1e_hcore, sph)

    def dipole(self, origin=(0.0, 0.0, 0.0), sph=True):
        n = self.nao(sph)
        orig = np.ascontiguousarray(origin, dtype=np.float64)
        out = np.zeros((3, n, n), dtype=np.float64)
        rc = self._lib.gint_ffi_1e_dipole(
            self._sess._ptr, self._ptr, 1 if sph else 0,
            orig.ctypes.data_as(_PD), out.ctypes.data_as(_PD)
        )
        if rc != 0:
            raise GintError(self._sess.last_error())
        return out

    def eri_full(self, sph=True):
        n = self.nao(sph)
        out = np.zeros((n, n, n, n), dtype=np.float64)
        rc = self._lib.gint_ffi_2e_full(
            self._sess._ptr, self._ptr, 1 if sph else 0, out.ctypes.data_as(_PD)
        )
        if rc != 0:
            raise GintError(self._sess.last_error())
        return out

    def eri_shell(self, P, Q, R, S, sph=True):
        dims = []
        for idx in (P, Q, R, S):
            a, l, np_ = _I(), _I(), _I()
            self._lib.gint_ffi_sys_shell_info(self._ptr, idx, ct.byref(a), ct.byref(l), ct.byref(np_))
            lv = l.value
            dims.append(2 * lv + 1 if sph else (lv + 1) * (lv + 2) // 2)
        out = np.empty(dims, dtype=np.float64, order="F")
        nval = self._lib.gint_ffi_2e_shell(
            self._sess._ptr, self._ptr, P, Q, R, S, 1 if sph else 0, out.ctypes.data_as(_PD)
        )
        if nval < 0:
            raise GintError("gint_ffi_2e_shell failed")
        return out

    def jk(self, D, sph=True):
        D_arr = np.ascontiguousarray(D, dtype=np.float64)
        n = self.nao(sph)
        J = np.zeros((n, n), dtype=np.float64)
        K = np.zeros((n, n), dtype=np.float64)
        rc = self._lib.gint_ffi_jk(
            self._sess._ptr, self._ptr, 1 if sph else 0,
            D_arr.ctypes.data_as(_PD), J.ctypes.data_as(_PD), K.ctypes.data_as(_PD)
        )
        if rc != 0:
            raise GintError(self._sess.last_error())
        return J, K

    def jengine(self, D, sph: bool = True, thresh: float = 1e-14):
        D_arr = np.ascontiguousarray(D, dtype=np.float64)
        n = self.nao(sph)
        J = np.zeros((n, n), dtype=np.float64)
        rc = self._lib.gint_ffi_jengine(
            self._sess._ptr, self._ptr, 1 if sph else 0, float(thresh),
            D_arr.ctypes.data_as(_PD), J.ctypes.data_as(_PD)
        )
        if rc != 0:
            raise GintError(self._sess.last_error())
        return J

    def symmetry(self, group_name):
        p = self._lib.gint_ffi_sym_create(
            self._sess._ptr, self._ptr, group_name.encode("utf-8")
        )
        if not p:
            raise GintError(self._sess.last_error())
        return SymSpace(self._sess, self, p)


class Builder:
    """Explicit / mixed per-atom molecular builder."""

    def __init__(self, sess):
        self._sess = sess
        self._lib = sess._lib
        self._ptr = self._lib.gint_ffi_builder_new(sess._ptr)

    def __del__(self):
        if getattr(self, "_ptr", None):
            self._lib.gint_ffi_builder_free(self._ptr)
            self._ptr = None

    def add_atom(self, z, xyz, basis=None, mcp=None):
        b = basis.encode("utf-8") if basis else None
        m = mcp.encode("utf-8") if mcp else None
        idx = self._lib.gint_ffi_builder_add_atom(
            self._ptr, int(z), float(xyz[0]), float(xyz[1]), float(xyz[2]), b, m
        )
        if idx < 0:
            raise GintError("add_atom failed")
        return int(idx)

    def add_shell(self, atm_idx, l, exp, coef, is_raw=True):
        ex = np.ascontiguousarray(exp, dtype=np.float64)
        co = np.ascontiguousarray(coef, dtype=np.float64)
        rc = self._lib.gint_ffi_builder_add_shell(
            self._ptr, int(atm_idx), int(l), len(ex),
            ex.ctypes.data_as(_PD), co.ctypes.data_as(_PD), 1 if is_raw else 0
        )
        if rc != 0:
            raise GintError("add_shell failed")

    def set_mcp_local(self, atm_idx, z_eff, n_power, coeff, alpha):
        np_a = np.ascontiguousarray(n_power, dtype=np.int32)
        co_a = np.ascontiguousarray(coeff, dtype=np.float64)
        al_a = np.ascontiguousarray(alpha, dtype=np.float64)
        rc = self._lib.gint_ffi_builder_set_mcp_local(
            self._ptr, int(atm_idx), float(z_eff), len(np_a),
            np_a.ctypes.data_as(_PI), co_a.ctypes.data_as(_PD), al_a.ctypes.data_as(_PD)
        )
        if rc != 0:
            raise GintError("set_mcp_local failed")

    def add_mcp_core(self, atm_idx, l, b_shift, exp, coef):
        ex = np.ascontiguousarray(exp, dtype=np.float64)
        co = np.ascontiguousarray(coef, dtype=np.float64)
        rc = self._lib.gint_ffi_builder_add_mcp_core(
            self._ptr, int(atm_idx), int(l), float(b_shift), len(ex),
            ex.ctypes.data_as(_PD), co.ctypes.data_as(_PD)
        )
        if rc != 0:
            raise GintError("add_mcp_core failed")

    def build(self):
        p = self._lib.gint_ffi_builder_finish(self._ptr)
        self._ptr = None
        if not p:
            raise GintError(self._sess.last_error())
        return System(self._sess, p)


class Gint:
    """Top-level SymGINT session (context + basis/MCP file-table database)."""

    def __init__(self, tables_dir=None, max_l=6, lib_path=None):
        self._lib = _load_cdll(lib_path)
        tdir = tables_dir.encode("utf-8") if tables_dir else None
        self._ptr = self._lib.gint_ffi_open(tdir, int(max_l))
        if not self._ptr:
            raise GintError("gint_ffi_open failed")

    def close(self):
        if getattr(self, "_ptr", None):
            self._lib.gint_ffi_close(self._ptr)
            self._ptr = None

    def __enter__(self):
        return self

    def __exit__(self, *_):
        self.close()

    def __del__(self):
        self.close()

    def last_error(self):
        msg = self._lib.gint_ffi_last_error(self._ptr)
        return msg.decode("utf-8", errors="replace") if msg else ""

    def load_gbas(self, path):
        if self._lib.gint_ffi_load_gbas(self._ptr, path.encode("utf-8")) != 0:
            raise GintError(self.last_error())

    def load_gmcp(self, path):
        if self._lib.gint_ffi_load_gmcp(self._ptr, path.encode("utf-8")) != 0:
            raise GintError(self.last_error())

    def system(self, atoms, coords_bohr, basis_name):
        """Create System from element symbols (['O','H','H']) or atomic numbers ([8,1,1])."""
        xyz = np.ascontiguousarray(coords_bohr, dtype=np.float64).reshape(-1, 3)
        natm = len(atoms)
        bname = basis_name.encode("utf-8")
        if all(isinstance(a, str) for a in atoms):
            c_syms = (_S * natm)(*[a.encode("utf-8") for a in atoms])
            p = self._lib.gint_ffi_sys_create_sym(
                self._ptr, natm, c_syms, xyz.ctypes.data_as(_PD), bname
            )
        else:
            zs = np.ascontiguousarray(atoms, dtype=np.int32)
            p = self._lib.gint_ffi_sys_create(
                self._ptr, natm, zs.ctypes.data_as(_PI), xyz.ctypes.data_as(_PD), bname
            )
        if not p:
            raise GintError(self.last_error())
        return System(self, p)

    def builder(self):
        return Builder(self)
