/*
 * ============================================================================
 * gint_ffi.h  --  Flat opaque-handle C ABI for cross-language FFI bindings
 * ============================================================================
 * Designed as a clean, struct-layout-free ABI layer over libgint_c for:
 *   - C / C++
 *   - Fortran 90/95/99/2003 (ISO_C_BINDING: bindings/fortran/gint_mod.f90)
 *   - Fortran 77 (trailing underscore wrappers: src/gint_f77.c)
 *   - Python (ctypes: bindings/python/gint.py)
 *   - Ruby   (Fiddle: bindings/ruby/gint.rb)
 *   - Julia  (ccall:  bindings/julia/Gint.jl)
 *
 * All matrices are dense contiguous double arrays; 1e matrices S, T, V, H, D,
 * J, K are symmetric so C row-major and Fortran column-major layouts coincide.
 * ============================================================================
 */
#ifndef GINT_FFI_H
#define GINT_FFI_H

#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef struct GintFFI     GintFFI;
typedef struct GintFFISys  GintFFISys;
typedef struct GintFFIBld  GintFFIBld;
typedef struct GintFFISym  GintFFISym;
typedef struct GintFFIX2e  GintFFIX2e;

/* ============================================================================
 * 1. Session (Context + Basis/MCP File-Table DB)
 * ============================================================================ */

/* Open a libgint_c session. tables_dir may be NULL (uses $GINT_DATA_DIR or
 * "tables"). max_l <= 0 defaults to 6 (up to i-functions). */
GintFFI    *gint_ffi_open(const char *tables_dir, int max_l);
void        gint_ffi_close(GintFFI *h);
const char *gint_ffi_last_error(const GintFFI *h);

/* Explicitly register custom .gbas / .gmcp files (returns 0 on success) */
int         gint_ffi_load_gbas(GintFFI *h, const char *gbas_path);
int         gint_ffi_load_gmcp(GintFFI *h, const char *gmcp_path);

/* ============================================================================
 * 2. Molecular System Creation (Named One-Line, Mixed, or Explicit Builder)
 * ============================================================================ */

/* One-line creation with a single basis name (e.g. "6-31G*", "cc-pVDZ",
 * "SPK-TZP", "MCP-TZP", "ZFK3-DK3"). atm_xyz is [natm * 3] in bohr. */
GintFFISys *gint_ffi_sys_create(GintFFI *h, int natm, const int *atm_z,
                                const double *atm_xyz, const char *basis_name);

/* Same as gint_ffi_sys_create, accepting element symbol strings */
GintFFISys *gint_ffi_sys_create_sym(GintFFI *h, int natm,
                                    const char *const *atm_sym,
                                    const double *atm_xyz,
                                    const char *basis_name);

/* Builder API for mixed basis sets and/or fully explicit shells & MCPs */
GintFFIBld *gint_ffi_builder_new(GintFFI *h);
void        gint_ffi_builder_free(GintFFIBld *b);

/* Add an atom (returns 0-based atom index, or -1 on error).
 * basis_name == NULL or "" means shells will be added explicitly.
 * mcp_name == NULL or "" means auto from basis_name; "none" forces all-electron. */
int         gint_ffi_builder_add_atom(GintFFIBld *b, int z_atomic,
                                      double x, double y, double z,
                                      const char *basis_name,
                                      const char *mcp_name);

/* Add an explicit shell to atom atm_idx (0-based).
 * is_raw != 0: GAMESS/BSE raw contraction coefs (auto-normalized).
 * is_raw == 0: bare-monomial coefs passed directly. */
int         gint_ffi_builder_add_shell(GintFFIBld *b, int atm_idx, int l,
                                       int nprim, const double *exp,
                                       const double *coef, int is_raw);

/* Attach explicit MCP local terms to atom atm_idx (0-based). */
int         gint_ffi_builder_set_mcp_local(GintFFIBld *b, int atm_idx,
                                           double z_eff, int n_local,
                                           const int *n_power,
                                           const double *coeff,
                                           const double *alpha);

/* Append one explicit MCP core orbital projector to atom atm_idx (0-based). */
int         gint_ffi_builder_add_mcp_core(GintFFIBld *b, int atm_idx,
                                          int l, double b_shift, int nprim,
                                          const double *exp,
                                          const double *coef);

/* Finalize builder into a GintFFISys (consumes builder even on failure). */
GintFFISys *gint_ffi_builder_finish(GintFFIBld *b);

void        gint_ffi_sys_destroy(GintFFISys *sys);

/* System metadata queries */
int         gint_ffi_sys_natm(const GintFFISys *sys);
int         gint_ffi_sys_nshell(const GintFFISys *sys);
int         gint_ffi_sys_nao(const GintFFISys *sys, int sph);
int         gint_ffi_sys_nelec(const GintFFISys *sys);
double      gint_ffi_sys_enuc(const GintFFISys *sys);
int         gint_ffi_sys_has_mcp(const GintFFISys *sys);
int         gint_ffi_sys_use_sph(const GintFFISys *sys);
int         gint_ffi_sys_shell_info(const GintFFISys *sys, int ish,
                                    int *atm_out, int *l_out, int *nprim_out);

/* ============================================================================
 * 3. One-Electron, Two-Electron & J/K Integrals
 *    sph: 1 = real spherical harmonics (GINT_SPH_STD_M), 0 = bare Cartesian
 * ============================================================================ */

int gint_ffi_1e_ovl(GintFFI *h, const GintFFISys *sys, int sph, double *S);
int gint_ffi_1e_kin(GintFFI *h, const GintFFISys *sys, int sph, double *T);
int gint_ffi_1e_nuc(GintFFI *h, const GintFFISys *sys, int sph, double *V);
int gint_ffi_1e_hcore(GintFFI *h, const GintFFISys *sys, int sph, double *H);

/* Dipole matrices [3 * nao * nao]: D[comp * nao * nao + i * nao + j], comp=0,1,2 */
int gint_ffi_1e_dipole(GintFFI *h, const GintFFISys *sys, int sph,
                       const double origin[3], double *D);

/* Full 4-index ERI tensor [nao^4]: eri[(((p*nao+q)*nao+r)*nao+s)] = (pq|rs) */
int gint_ffi_2e_full(GintFFI *h, const GintFFISys *sys, int sph, double *eri);

/* Single shell quartet (P Q | R S) into buf[i + di*(j + dj*(k + dk*l))]
 * (column-major in (i,j,k,l), matching Fortran & libcint). Returns element count. */
int gint_ffi_2e_shell(GintFFI *h, const GintFFISys *sys,
                      int P, int Q, int R, int S, int sph, double *buf);

/* Direct AO Coulomb J & Exchange K from symmetric density D[nao*nao]:
 *   J_pq = sum_{rs} (pq|rs) D_rs,   K_pq = sum_{rs} (pr|qs) D_rs */
int gint_ffi_jk(GintFFI *h, const GintFFISys *sys, int sph,
                const double *D, double *J, double *K);

/* Pure-Sasaki 1D GINTA sum-factorization Coulomb J-engine with Schwarz screening:
 *   J_pq = sum_{rs} (pq|rs) D_rs  (thresh <= 0 defaults to 1e-14). */
int gint_ffi_jengine(GintFFI *h, const GintFFISys *sys, int sph, double thresh,
                     const double *D, double *J);

/* ============================================================================
 * 4. High-Symmetry & Linear-Molecule Layer (LeanFS SHELL_ENGINE)
 * ============================================================================ */

/* Create symmetry space for group_name ("Cinfv", "Dinfh", "Td", "Oh", "C2v", ...) */
GintFFISym *gint_ffi_sym_create(GintFFI *h, const GintFFISys *sys,
                                const char *group_name);
void        gint_ffi_sym_destroy(GintFFISym *sym);

int         gint_ffi_sym_nao(const GintFFISym *sym);
int         gint_ffi_sym_nsh(const GintFFISym *sym);
int         gint_ffi_sym_nirr(const GintFFISym *sym);
int         gint_ffi_sym_sh_info(const GintFFISym *sym, int a,
                                 int *irrep_out, int *dim_out, int *off_out);
int         gint_ffi_sym_find_irrep(const GintFFISym *sym, const char *label);
int         gint_ffi_sym_F(const GintFFISym *sym, double *F_colmajor);
int         gint_ffi_sym_diagnostics(const GintFFISym *sym,
                                     double *comm_err_S, double *inter_err,
                                     double *ortho_err);

/* Compute reduced 1e matrices S_red[nsh*nsh], H_red[nsh*nsh] (either may be NULL).
 * Writes max Schur residual of H into *res_h_out (if non-NULL). */
int         gint_ffi_sym_1e_reduce(GintFFI *h, const GintFFISym *sym,
                                   int use_skeleton, double *S_red,
                                   double *H_red, double *res_h_out);

/* Build reduced 2e integrals X^kappa(ab;cd).
 * mode: 0 = AUTO, 1 = ALL_QUARTETS, 2 = LINEAR_ONE_COMP */
GintFFIX2e *gint_ffi_sym_2e_build(GintFFI *h, const GintFFISym *sym, int mode,
                                  long *n_quartets_w, long *n_quartets_eval);
void        gint_ffi_x2e_destroy(GintFFIX2e *x);
double      gint_ffi_x2e_get(const GintFFIX2e *x, int a, int b, int c, int d,
                             int kappa);
long        gint_ffi_x2e_count(const GintFFIX2e *x);
double      gint_ffi_x2e_trace_diag(const GintFFIX2e *x);

/* Symmetry-skeleton J & K matrices with group averaging [LeanFS SE 17.3] */
int         gint_ffi_sym_jk(GintFFI *h, const GintFFISym *sym,
                            const double *D_ao, int use_skeleton,
                            double *J_ao, double *K_ao);

#ifdef __cplusplus
}
#endif

#endif /* GINT_FFI_H */
