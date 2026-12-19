/*
 * ============================================================================
 * gint_f77.c  --  Fortran 77 (trailing underscore) wrappers for libgint_c
 * ============================================================================
 * Allows standard Fortran 77 (fixed-form .f) programs to link directly against
 * libgint_c (-lgint_c -lm) using integer handles and standard CALL statements:
 *
 *   CALL GINT_OPEN('tables', 5, IH, IERR)
 *   CALL GINT_SYS_CREATE(IH, NATM, IZ, XYZ, 'MCP-DZP', ISYS, IERR)
 *   CALL GINT_1E_HCORE(IH, ISYS, 1, H, IERR)
 *   CALL GINT_2E_SHELL(IH, ISYS, P, Q, R, S, 1, BUF, NVAL)
 *   CALL GINT_JK(IH, ISYS, 1, D, FJ, FK, IERR)
 *   CALL GINT_SYM_CREATE(IH, ISYS, 'Oh', ISYM, IERR)
 *   ...
 *
 * Conventions:
 *   - All atom / shell / irrep indices in Fortran 77 calls are 1-based.
 *   - XYZ(3, NATM) in Fortran column-major matches C [natm * 3] contiguously.
 *   - Character strings follow standard gfortran/ifort hidden trailing size_t
 *     length arguments; trailing blanks are automatically stripped.
 * ============================================================================
 */
#include "gint_ffi.h"
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define F77_MAX_HANDLES 256

static GintFFI    *g_f77_h[F77_MAX_HANDLES];
static GintFFISys *g_f77_sys[F77_MAX_HANDLES];
static GintFFIBld *g_f77_bld[F77_MAX_HANDLES];
static GintFFISym *g_f77_sym[F77_MAX_HANDLES];
static GintFFIX2e *g_f77_x2e[F77_MAX_HANDLES];

static int alloc_slot(void **tab, void *ptr) {
    if (!ptr) return 0;
    for (int i = 1; i < F77_MAX_HANDLES; i++) {
        if (!tab[i]) { tab[i] = ptr; return i; }
    }
    return 0;
}

static void *get_slot(void **tab, int id) {
    if (id <= 0 || id >= F77_MAX_HANDLES) return NULL;
    return tab[id];
}

static void f77_str_to_c(const char *fstr, size_t flen, char *cbuf, size_t csz) {
    if (!cbuf || csz == 0) return;
    if (!fstr || flen == 0) { cbuf[0] = '\0'; return; }
    while (flen > 0 && (fstr[flen - 1] == ' ' || fstr[flen - 1] == '\0')) flen--;
    if (flen >= csz) flen = csz - 1;
    memcpy(cbuf, fstr, flen);
    cbuf[flen] = '\0';
}

/* ============================================================================
 * 1. Session
 * ============================================================================ */

void gint_open_(const char *tdir, const int *max_l, int *ih, int *ierr,
                size_t tdir_len) {
    char cdir[1024];
    f77_str_to_c(tdir, tdir_len, cdir, sizeof(cdir));
    GintFFI *h = gint_ffi_open(cdir[0] ? cdir : NULL, max_l ? *max_l : 6);
    *ih = alloc_slot((void **)g_f77_h, h);
    if (*ih == 0 && h) gint_ffi_close(h);
    *ierr = (*ih > 0) ? 0 : -1;
}

void gint_close_(const int *ih) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    if (h) {
        gint_ffi_close(h);
        g_f77_h[*ih] = NULL;
    }
}

void gint_load_gbas_(const int *ih, const char *path, int *ierr, size_t path_len) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    char cpath[1024];
    f77_str_to_c(path, path_len, cpath, sizeof(cpath));
    *ierr = h ? gint_ffi_load_gbas(h, cpath) : -1;
}

void gint_load_gmcp_(const int *ih, const char *path, int *ierr, size_t path_len) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    char cpath[1024];
    f77_str_to_c(path, path_len, cpath, sizeof(cpath));
    *ierr = h ? gint_ffi_load_gmcp(h, cpath) : -1;
}

/* ============================================================================
 * 2. System Creation (Named & Explicit Builder)
 * ============================================================================ */

void gint_sys_create_(const int *ih, const int *natm, const int *atm_z,
                      const double *atm_xyz, const char *basis,
                      int *isys, int *ierr, size_t basis_len) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    char cbas[128];
    f77_str_to_c(basis, basis_len, cbas, sizeof(cbas));
    GintFFISys *s = h ? gint_ffi_sys_create(h, *natm, atm_z, atm_xyz, cbas) : NULL;
    *isys = alloc_slot((void **)g_f77_sys, s);
    if (*isys == 0 && s) gint_ffi_sys_destroy(s);
    *ierr = (*isys > 0) ? 0 : -1;
}

void gint_sys_destroy_(const int *isys) {
    GintFFISys *s = (GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    if (s) {
        gint_ffi_sys_destroy(s);
        g_f77_sys[*isys] = NULL;
    }
}

void gint_sys_info_(const int *isys, const int *sph,
                    int *natm, int *nshell, int *nao, int *nelec,
                    double *enuc, int *has_mcp) {
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    if (!s) {
        *natm = *nshell = *nao = *nelec = *has_mcp = 0;
        *enuc = 0.0;
        return;
    }
    *natm    = gint_ffi_sys_natm(s);
    *nshell  = gint_ffi_sys_nshell(s);
    *nao     = gint_ffi_sys_nao(s, sph ? *sph : 1);
    *nelec   = gint_ffi_sys_nelec(s);
    *enuc    = gint_ffi_sys_enuc(s);
    *has_mcp = gint_ffi_sys_has_mcp(s);
}

void gint_builder_new_(const int *ih, int *ibld, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    GintFFIBld *b = h ? gint_ffi_builder_new(h) : NULL;
    *ibld = alloc_slot((void **)g_f77_bld, b);
    if (*ibld == 0 && b) gint_ffi_builder_free(b);
    *ierr = (*ibld > 0) ? 0 : -1;
}

void gint_builder_add_atom_(const int *ibld, const int *z,
                            const double *x, const double *y, const double *zc,
                            const char *basis, const char *mcp,
                            int *iatm_1based, int *ierr,
                            size_t basis_len, size_t mcp_len) {
    GintFFIBld *b = (GintFFIBld *)get_slot((void **)g_f77_bld, ibld ? *ibld : 0);
    char cbas[128], cmcp[128];
    f77_str_to_c(basis, basis_len, cbas, sizeof(cbas));
    f77_str_to_c(mcp,   mcp_len,   cmcp, sizeof(cmcp));
    int idx = b ? gint_ffi_builder_add_atom(b, *z, *x, *y, *zc,
                                            cbas[0] ? cbas : NULL,
                                            cmcp[0] ? cmcp : NULL) : -1;
    *iatm_1based = (idx >= 0) ? (idx + 1) : 0;
    *ierr = (idx >= 0) ? 0 : -1;
}

void gint_builder_add_shell_(const int *ibld, const int *iatm_1based,
                             const int *l, const int *nprim,
                             const double *exp, const double *coef,
                             const int *is_raw, int *ierr) {
    GintFFIBld *b = (GintFFIBld *)get_slot((void **)g_f77_bld, ibld ? *ibld : 0);
    *ierr = b ? gint_ffi_builder_add_shell(b, *iatm_1based - 1, *l, *nprim,
                                           exp, coef, *is_raw) : -1;
}

void gint_builder_set_mcp_local_(const int *ibld, const int *iatm_1based,
                                 const double *zeff, const int *nloc,
                                 const int *npow, const double *coeff,
                                 const double *alpha, int *ierr) {
    GintFFIBld *b = (GintFFIBld *)get_slot((void **)g_f77_bld, ibld ? *ibld : 0);
    *ierr = b ? gint_ffi_builder_set_mcp_local(b, *iatm_1based - 1, *zeff,
                                               *nloc, npow, coeff, alpha) : -1;
}

void gint_builder_add_mcp_core_(const int *ibld, const int *iatm_1based,
                                const int *l, const double *bshift,
                                const int *nprim, const double *exp,
                                const double *coef, int *ierr) {
    GintFFIBld *b = (GintFFIBld *)get_slot((void **)g_f77_bld, ibld ? *ibld : 0);
    *ierr = b ? gint_ffi_builder_add_mcp_core(b, *iatm_1based - 1, *l, *bshift,
                                              *nprim, exp, coef) : -1;
}

void gint_builder_finish_(const int *ibld, int *isys, int *ierr) {
    GintFFIBld *b = (GintFFIBld *)get_slot((void **)g_f77_bld, ibld ? *ibld : 0);
    if (!b) { *isys = 0; *ierr = -1; return; }
    g_f77_bld[*ibld] = NULL; /* builder is consumed */
    GintFFISys *s = gint_ffi_builder_finish(b);
    *isys = alloc_slot((void **)g_f77_sys, s);
    if (*isys == 0 && s) gint_ffi_sys_destroy(s);
    *ierr = (*isys > 0) ? 0 : -1;
}

/* ============================================================================
 * 3. Integrals (1E, 2E, J/K)
 * ============================================================================ */

void gint_1e_ovl_(const int *ih, const int *isys, const int *sph, double *S, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    *ierr = (h && s) ? gint_ffi_1e_ovl(h, s, *sph, S) : -1;
}

void gint_1e_kin_(const int *ih, const int *isys, const int *sph, double *T, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    *ierr = (h && s) ? gint_ffi_1e_kin(h, s, *sph, T) : -1;
}

void gint_1e_nuc_(const int *ih, const int *isys, const int *sph, double *V, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    *ierr = (h && s) ? gint_ffi_1e_nuc(h, s, *sph, V) : -1;
}

void gint_1e_hcore_(const int *ih, const int *isys, const int *sph, double *H, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    *ierr = (h && s) ? gint_ffi_1e_hcore(h, s, *sph, H) : -1;
}

void gint_2e_full_(const int *ih, const int *isys, const int *sph, double *eri, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    *ierr = (h && s) ? gint_ffi_2e_full(h, s, *sph, eri) : -1;
}

void gint_2e_shell_(const int *ih, const int *isys,
                    const int *P, const int *Q, const int *R, const int *S,
                    const int *sph, double *buf, int *nval) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    *nval = (h && s) ? gint_ffi_2e_shell(h, s, *P - 1, *Q - 1, *R - 1, *S - 1, *sph, buf) : -1;
}

void gint_jk_(const int *ih, const int *isys, const int *sph,
              const double *D, double *J, double *K, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    *ierr = (h && s) ? gint_ffi_jk(h, s, *sph, D, J, K) : -1;
}

void gint_jengine_(const int *ih, const int *isys, const int *sph,
                   const double *thresh, const double *D, double *J, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    *ierr = (h && s) ? gint_ffi_jengine(h, s, *sph, thresh ? *thresh : 0.0, D, J) : -1;
}

/* ============================================================================
 * 4. High-Symmetry & Linear Layer
 * ============================================================================ */

void gint_sym_create_(const int *ih, const int *isys, const char *gname,
                      int *isym, int *ierr, size_t gname_len) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISys *s = (const GintFFISys *)get_slot((void **)g_f77_sys, isys ? *isys : 0);
    char cg[64];
    f77_str_to_c(gname, gname_len, cg, sizeof(cg));
    GintFFISym *sym = (h && s) ? gint_ffi_sym_create(h, s, cg) : NULL;
    *isym = alloc_slot((void **)g_f77_sym, sym);
    if (*isym == 0 && sym) gint_ffi_sym_destroy(sym);
    *ierr = (*isym > 0) ? 0 : -1;
}

void gint_sym_destroy_(const int *isym) {
    GintFFISym *sym = (GintFFISym *)get_slot((void **)g_f77_sym, isym ? *isym : 0);
    if (sym) {
        gint_ffi_sym_destroy(sym);
        g_f77_sym[*isym] = NULL;
    }
}

void gint_sym_info_(const int *isym, int *nao, int *nsh, int *nirr,
                    double *comm_err, double *inter_err, double *ortho_err) {
    const GintFFISym *sym = (const GintFFISym *)get_slot((void **)g_f77_sym, isym ? *isym : 0);
    if (!sym) { *nao = *nsh = *nirr = 0; return; }
    *nao  = gint_ffi_sym_nao(sym);
    *nsh  = gint_ffi_sym_nsh(sym);
    *nirr = gint_ffi_sym_nirr(sym);
    gint_ffi_sym_diagnostics(sym, comm_err, inter_err, ortho_err);
}

void gint_sym_1e_(const int *ih, const int *isym, const int *use_skel,
                  double *S_red, double *H_red, double *res_h, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISym *sym = (const GintFFISym *)get_slot((void **)g_f77_sym, isym ? *isym : 0);
    *ierr = (h && sym) ? gint_ffi_sym_1e_reduce(h, sym, *use_skel, S_red, H_red, res_h) : -1;
}

void gint_sym_2e_(const int *ih, const int *isym, const int *mode,
                  int *ix2e, int *nq_w, int *nq_eval, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISym *sym = (const GintFFISym *)get_slot((void **)g_f77_sym, isym ? *isym : 0);
    long nw = 0, ne = 0;
    GintFFIX2e *x = (h && sym) ? gint_ffi_sym_2e_build(h, sym, *mode, &nw, &ne) : NULL;
    *ix2e = alloc_slot((void **)g_f77_x2e, x);
    if (*ix2e == 0 && x) gint_ffi_x2e_destroy(x);
    *nq_w    = (int)nw;
    *nq_eval = (int)ne;
    *ierr    = (*ix2e > 0) ? 0 : -1;
}

void gint_x2e_destroy_(const int *ix2e) {
    GintFFIX2e *x = (GintFFIX2e *)get_slot((void **)g_f77_x2e, ix2e ? *ix2e : 0);
    if (x) {
        gint_ffi_x2e_destroy(x);
        g_f77_x2e[*ix2e] = NULL;
    }
}

void gint_x2e_stats_(const int *ix2e, int *count_out, double *trace_out) {
    const GintFFIX2e *x = (const GintFFIX2e *)get_slot((void **)g_f77_x2e, ix2e ? *ix2e : 0);
    *count_out = x ? (int)gint_ffi_x2e_count(x) : 0;
    *trace_out = x ? gint_ffi_x2e_trace_diag(x) : 0.0;
}

void gint_sym_jk_(const int *ih, const int *isym, const double *D_ao,
                  const int *use_skel, double *J_ao, double *K_ao, int *ierr) {
    GintFFI *h = (GintFFI *)get_slot((void **)g_f77_h, ih ? *ih : 0);
    const GintFFISym *sym = (const GintFFISym *)get_slot((void **)g_f77_sym, isym ? *isym : 0);
    *ierr = (h && sym) ? gint_ffi_sym_jk(h, sym, D_ao, *use_skel, J_ao, K_ao) : -1;
}
