/*
 * ============================================================================
 * gint_sym.h  --  High-symmetry & linear-molecule layer for libgint_c
 * ============================================================================
 * Implements Schur-reduced 1e and 2e molecular integrals using LeanFS
 * SHELL_ENGINE.md (SE) conventions and group tables (shell-contract 1.x):
 *   - [LeanFS SE 1, 5]     Reduced 1e h(a,d) and 2e X^kappa(ab;cd), swap sign
 *   - [LeanFS SE 11]       Closed-form linear groups Cinfv and Dinfh (any Lambda)
 *   - [LeanFS SE 16.1-16.5] Shells as intertwiners rho(s) F = F tau(s),
 *                          symmetry orbitals, label-only MO transformation
 *   - [LeanFS SE 17.1-17.4] Orbit representatives (skeleton) & weights, J/K
 *                          group averaging (symmetrize)
 *   - [LeanFS SE 17.6-17.7] Linear basis shells (Cinfv / Dinfh), 1-component X^kappa
 *   - [LeanFS SE 24.1]     Real spherical harmonics in LeanFS order (0, 1c, 1s, ...)
 *
 * Scope (real irreps, multiplicity-free couplings):
 *   Linear: Cinfv, Dinfh (closed form, arbitrary Lambda)
 *   Point groups (35): C1, Cs, Ci, C2, C2v, C2h, D2, D2h, C3v, D3, D3h, D3d,
 *     C4v, D4, D2d, D4h, D4d, C5v, D5, D5h, D5d, C6v, D6, D6h, D6d,
 *     C7v, D7, D7h, D7d, C8v, D8, D8h, O, Oh, Td.
 *
 * Core integral routines (gint_poly.c, gint_1e.c, gint_2e.c, gint_mcp.c)
 * are untouched; this layer sits purely above gint.h (spherical basis).
 * ============================================================================
 */
#ifndef GINT_SYM_H
#define GINT_SYM_H

#include "gint.h"
#include "gint_mcp.h"

#ifdef __cplusplus
extern "C" {
#endif

#define GINT_SYM_MAX_DIM   3   /* max irrep dimension for supported real groups */
#define GINT_SYM_MAX_SLOTS 6   /* max irreps kappa in gamma_a (x) gamma_b */

/* ============================================================================
 * 1. Spatial Symmetry Group (gint_sym_group.c)
 * ============================================================================ */

typedef struct GintSymGroup GintSymGroup;

/* Closed-form linear group [LeanFS SE 11]:
 *   inversion = false -> Cinfv (0=Sigma+, 1=Sigma-, Lambda+1 for Lambda>=1)
 *   inversion = true  -> Dinfh (2*base + (u ? 1 : 0)) */
GintSymGroup *gint_sym_group_linear(bool inversion);

/* Load a point-group .gsym table converted from LeanFS by tools/lf2gintsym.py.
 * Checks shell-contract major version == 1. Returns NULL on error. */
GintSymGroup *gint_sym_group_load(const char *gsym_path);

void          gint_sym_group_destroy(GintSymGroup *grp);

/* Group metadata */
const char   *gint_sym_group_name(const GintSymGroup *grp);
bool          gint_sym_is_linear(const GintSymGroup *grp);
bool          gint_sym_has_inversion(const GintSymGroup *grp);
int           gint_sym_nops(const GintSymGroup *grp); /* 1 for Cinfv, 2 for Dinfh, |G| for PG */
int           gint_sym_nirr(const GintSymGroup *grp); /* -1 for linear groups */
const double *gint_sym_op3x3(const GintSymGroup *grp, int s); /* row-major 3x3 A */

/* Irrep queries [LeanFS SE 1, 11] */
int           gint_sym_dim(const GintSymGroup *grp, int irrep);
int           gint_sym_parity(const GintSymGroup *grp, int irrep); /* +1 g, -1 u, 0 none */
const char   *gint_sym_label(const GintSymGroup *grp, int irrep, char *buf, size_t n);
int           gint_sym_find(const GintSymGroup *grp, const char *label);
const double *gint_sym_tau(const GintSymGroup *grp, int irrep, int s); /* row-major d x d */

/* Linear group label helper: kind '+' (Sigma+), '-' (Sigma-), 'E' (Lambda >= 1);
 * parity: +1 (g) or -1 (u) for Dinfh (ignored for Cinfv). */
int           gint_sym_linear_irrep(const GintSymGroup *grp, char kind, int lambda, int parity);

/* Couplings B^(x y -> z)[(i * dy + j) * dz + q] [LeanFS SE 1, 11].
 * Returns 1 if z is in x (x) y (writes B), else 0. */
int           gint_sym_coupling(const GintSymGroup *grp, int x, int y, int z, double *B);

/* Irreps z in x (x) y (at most max_z); returns count. */
int           gint_sym_products(const GintSymGroup *grp, int x, int y, int *z, int max_z);

/* Exchange sign s(x, y, z) = +/- 1: B^(y x -> z)[(j,i),q] = s B^(x y -> z)[(i,j),q] [SE 1, 5] */
int           gint_sym_swap_sign(const GintSymGroup *grp, int x, int y, int z);

/* ============================================================================
 * 2. Symmetry-Adapted Orbital Space (gint_sym_orb.c)
 * ============================================================================ */

/* Per-basis-shell sparse link to symmetry shells that have nonzero weight on it */
typedef struct {
    int     n_sh;       /* number of symmetry shells touching this basis shell */
    int     n_cols;     /* total columns (sum of dims) */
    int    *sh_idx;     /* [n_sh] symmetry shell index mu */
    int    *col_off;    /* [n_sh] starting column in U */
    double *U;          /* [dim_bsh * n_cols] col-major: U[i + dim_bsh * col] */
} GintSymBshMap;

/* Forward declaration for pluggable backend callbacks */
typedef struct GintSymSpace GintSymSpace;

/*
 * Pluggable shell-block integral backend (gint_sym_backend.c):
 *   Allows substituting the default Sasaki GINT engine with any other GTO
 *   integral implementation (e.g., Obara-Saika, Dupuis-Rys-King / Rys
 *   quadrature, HGP, or libcint) without altering the symmetry layer.
 *   All outputs use LeanFS real solid harmonics (m = 0, 1c, 1s, 2c, 2s, ...),
 *   column-major in shell indices. Leaving eval_1e_sph or eval_2e_sph NULL
 *   automatically falls back to the built-in Sasaki GINT implementation.
 */
typedef struct GintSymBackend {
    const char *name;      /* human-readable backend tag (e.g. "obara-saika") */
    void       *userdata;  /* opaque backend state passed to callbacks */

    void (*eval_1e_sph)(void *userdata, const GintContext *ctx,
                        const GintMol *mol, const GintSymSpace *sp,
                        const GintMcpMol *mcp_mol, int P, int Q,
                        double *S_blk, double *T_blk, double *V_blk);

    void *(*prepare_2e)(void *userdata, const GintContext *ctx,
                        const GintMol *mol, const GintSymSpace *sp);
    void  (*finish_2e)(void *userdata, void *sweep_ctx);

    void (*eval_2e_sph)(void *userdata, void *sweep_ctx,
                        const GintContext *ctx, const GintMol *mol,
                        const GintSymSpace *sp,
                        int P, int Q, int R, int S, double *sbuf);
} GintSymBackend;

/* Default built-in Sasaki GINT + MCP backend (immutable, zero global state) */
const GintSymBackend *gint_sym_backend_sasaki(void);

/* Complete symmetry-adapted shell basis of a molecule [LeanFS SE 16, 17] */
struct GintSymSpace {
    const GintSymGroup *grp;
    GintSymBackend      backend; /* shell-block integral backend (default: Sasaki GINT) */
    int     n_bsh;      /* number of atomic basis shells (one atom, one radial, one l) */
    int     nao;        /* total spherical AOs = sum_P (2*l_P + 1) */
    int    *bsh_off;    /* [n_bsh + 1] AO offset per basis shell */
    int    *bsh_dim;    /* [n_bsh] 2*l_P + 1 */
    int    *bsh_l;      /* [n_bsh] l_P */

    int     n_sh;       /* number of symmetry shells (each an irrep multiplet) */
    int    *sh_irrep;   /* [n_sh] irrep id of each symmetry shell */
    int    *sh_dim;     /* [n_sh] dimension [gamma_a] */
    int    *sh_off;     /* [n_sh + 1] offset in symmetry-orbital index */
    double *F;          /* [nao * nao] col-major: F[p + nao * (sh_off[a] + i)] = F_a,pi */

    GintSymBshMap *bmap; /* [n_bsh] sparse basis-shell -> symmetry-shell map */

    /* Group action on basis functions (allocated for nops > 1, i.e., PG & Dinfh) */
    int     nops;
    int    *perm;       /* [nops * n_bsh] block permutation s(P) */
    double **rho;       /* [nops] each [nao * nao] row-major: rho[s][r * nao + q] */

    /* LeanFS-ordered real spherical harmonic C2S transforms [0..max_l] [SE 24.1] */
    int               max_l;
    GintAngTransform *c2s_lf;

    /* Diagnostics computed at construction [LeanFS SE 16.1, 16.4] */
    double  comm_err_S; /* max_s ||rho(s)^T S rho(s) - S||_inf */
    double  inter_err;  /* max_{s,a} ||rho(s) F_a - F_a tau(s)||_inf */
    double  ortho_err;  /* max Schur residual of F^T S F (+ |s(a,a)-1| for PG) */
    bool    is_local_linear; /* true for Cinfv where every shell lives on 1 basis shell */
};

/* Build LeanFS-ordered real spherical harmonic transform (m = 0, 1c, 1s, ...) [SE 24.1] */
int  gint_sym_c2s_build(const GintContext *ctx, int l, GintAngTransform *out);

/* Compute (2l+1) x (2l+1) real spherical harmonic rotation matrix R (row-major)
 * satisfying Y_l(A^T r) = Y_l(r) R for any orthogonal 3x3 matrix A [SE 16.4]. */
int  gint_sym_yl_rot(const GintAngTransform *T, const double A[9], double *R);

/* Build symmetry-adapted shell space using a custom integral backend
 * (e.g. Obara-Saika or DRK/Rys quadrature). If backend == NULL, uses the
 * default Sasaki GINT backend; NULL callbacks individually fall back to Sasaki. */
GintSymSpace *gint_sym_space_create_with_backend(const GintContext *ctx,
                                                 const GintMol *mol,
                                                 const GintSymGroup *grp,
                                                 const GintSymBackend *backend,
                                                 char *err_buf, size_t err_len);

/* Build symmetry-adapted shell space with the default Sasaki GINT backend.
 * Verifies molecular orientation against table operations (point groups) or
 * z-axis alignment (linear groups). On failure returns NULL and writes a clear
 * diagnostic message to err_buf (if non-NULL). */
GintSymSpace *gint_sym_space_create(const GintContext *ctx, const GintMol *mol,
                                    const GintSymGroup *grp,
                                    char *err_buf, size_t err_len);

void gint_sym_space_destroy(GintSymSpace *sp);

/* ============================================================================
 * 3. Reduced Integrals & Orbit Skeletons (gint_sym_int.c)
 * ============================================================================ */

/* Container for reduced 2E integrals X^kappa(ab; cd) [LeanFS SE 5, 16.5] */
typedef struct {
    const GintSymGroup *grp;
    int     n_sh;
    int    *sh_irrep;   /* [n_sh] copy of shell irreps */
    double *data;       /* [n_sh^4 * GINT_SYM_MAX_SLOTS] */
} GintSymX2e;

typedef enum {
    GINT_SYM_2E_AUTO = 0,         /* Cinfv: local basis-shell; PG/Dinfh: orbit skeleton */
    GINT_SYM_2E_ALL_QUARTETS = 1, /* all W-unique quartets (no G skeleton; reference) */
    GINT_SYM_2E_LINEAR_ONE_COMP = 2 /* Cinfv only: 1 component of first shell [SE 17.7] */
} GintSym2eMode;

typedef struct {
    long   n_quartets_w;        /* total W-unique basis-shell quartets */
    long   n_quartets_eval;     /* actually evaluated quartets */
    double res_local;           /* max local block residual (when applicable) */
} GintSym2eStats;

/* Orbit skeleton weights [LeanFS SE 17.1]:
 *   0 if not canonical representative of its G x W orbit, else |orbit| / |W Q0|. */
int gint_sym_skel_weight4(const GintSymSpace *sp, int P, int Q, int R, int S);
int gint_sym_skel_weight2(const GintSymSpace *sp, int P, int Q);

/* Compute AO-basis 1E matrices in LeanFS spherical order (S, T, V or V_MCP).
 * Any of S_ao, T_ao, V_ao may be NULL. If mcp_mol != NULL, V_ao receives V_MCP.
 * If use_skeleton is true (nops > 1), evaluates only pair orbit representatives
 * and symmetrizes via [SE 17.1, 17.3]. */
void gint_sym_1e_ao(const GintContext *ctx, const GintMol *mol,
                    const GintSymSpace *sp, const GintMcpMol *mcp_mol,
                    bool use_skeleton,
                    double *S_ao, double *T_ao, double *V_ao);

/* Reduce an invariant 1E AO matrix M_ao[nao*nao] (row-major) to shell matrix
 * M_red[n_sh*n_sh]: M(a,d) = (1/[gamma_a]) tr(F_a^T M_ao F_d) if gamma_a==gamma_d,
 * else 0 [LeanFS SE 5, 16.3]. Returns max residual of M_so - M(a,d) delta_il. */
double gint_sym_1e_reduce(const GintSymSpace *sp, const double *M_ao,
                          double *M_red);

/* Reduce one 4-shell integral block v[((i*db+j)*dc+k)*dd+l] -> x_slots[0..MAX_SLOTS-1].
 * Returns max reconstruction residual [LeanFS SE 5, 16.5]. */
double gint_sym_reduce_block(const GintSymGroup *grp,
                             int la, int lb, int lc, int ld,
                             const double *v, double *x_slots);

/* Build reduced 2E integrals X^kappa(ab; cd) over symmetry shells [SE 5, 16.5, 17]. */
GintSymX2e *gint_sym_2e_build(const GintContext *ctx, const GintMol *mol,
                              const GintSymSpace *sp, GintSym2eMode mode,
                              GintSym2eStats *stats);

void   gint_sym_x2e_destroy(GintSymX2e *X);

/* Lookup X^kappa(a, b; c, d); returns 0.0 if kappa not in gamma_a (x) gamma_b. */
double gint_sym_x2e_get(const GintSymX2e *X, int a, int b, int c, int d, int kappa);

/* Count valid (a,b,c,d,kappa) entries where kappa in (ga x gb) cap (gc x gd). */
long   gint_sym_x2e_count(const GintSymX2e *X);

/* Invariant check sum: sum_{kappa, a, b} [kappa] * X^kappa(ab; ab). */
double gint_sym_x2e_trace_diag(const GintSymX2e *X);

/* Compute full reconstruction residual of X against exact AO->SO ERIs [SE 5, 15.4].
 * WARNING: allocates nao^4; intended for validation/small-to-medium systems. */
double gint_sym_2e_full_residual(const GintContext *ctx, const GintMol *mol,
                                 const GintSymSpace *sp, const GintSymX2e *X);

/* Label-only shell transformation (symmetry orbitals -> MOs) [LeanFS SE 16.5]:
 *   F'_a = sum_mu C[mu * n_mo + a] F_mu  (C is zero between different irreps) */
void gint_sym_1e_to_mo(int n_so, int n_mo, const double *C,
                       const double *h_so, double *h_mo);

GintSymX2e *gint_sym_2e_to_mo(const GintSymX2e *X_so, int n_mo,
                              const int *mo_irrep, const double *C);

/* ============================================================================
 * 4. Group Averaging & Skeleton J, K Matrices (gint_sym_jk.c) [LeanFS SE 17.3]
 * ============================================================================ */

/* In-place group average: M <- (1/|G|) sum_s rho(s)^T M rho(s) [SE 17.3].
 * Returns max elementwise change. */
double gint_sym_symmetrize_mat(const GintSymSpace *sp, double *M_ao);

/* In-place group average for a 3-component vector operator M3_ao[3][nao*nao]:
 *   axial == false (polar vector, e.g. g_a, dipole): mixes with A_s
 *   axial == true  (axial vector, e.g. W_k, L_k)   : mixes with det(A_s) * A_s
 * Returns max elementwise change across all 3 components. */
double gint_sym_symmetrize_vec3(const GintSymSpace *sp, double *M3_ao, bool axial);

/* In-place group average for a 4-component relativistic quaternion matrix
 * M4_ao[4][nao*nao]: p = 0 averaged as scalar, p = 1..3 (x,y,z) as axial vector
 * (det(A_s) * A_s). Returns max elementwise change across all 4 components. */
double gint_sym_symmetrize_quat(const GintSymSpace *sp, double *M4_ao);

/* Build Coulomb J and Exchange K matrices from invariant AO density D_ao:
 *   J_pq = sum (pq|rt) D_rt,   K_pq = sum (pr|qt) D_rt
 * When use_skeleton=true, computes only orbit representatives; do_symmetrize=true
 * applies [SE 17.3] group average (set false only for negative control tests). */
void gint_sym_build_jk(const GintContext *ctx, const GintMol *mol,
                       const GintSymSpace *sp, const double *D_ao,
                       bool use_skeleton, bool do_symmetrize,
                       double *J_ao, double *K_ao,
                       GintSym2eStats *stats);

/* ============================================================================
 * 5. Small Linear Algebra Helpers (gint_sym_linalg.c)
 *    Uses self-contained C11 Jacobi by default, or LAPACK dsyev_/dgesv_ when
 *    compiled with -DGINT_USE_LAPACK.
 * ============================================================================ */

/* Symmetric eigendecomposition: A (n x n, row-major) -> eigenvalues w[n] ascending,
 * eigenvectors in columns of V (n x n, row-major: V[row * n + col]).
 * Returns 0 on success. */
int gint_sym_eigh(int n, const double *A, double *w, double *V);

/* Solve linear system A X = B where A is n x n, B is n x nrhs (both row-major).
 * Overwrites X (n x nrhs, row-major). Returns 0 on success. */
int gint_sym_solve(int n, int nrhs, const double *A, const double *B, double *X);

#ifdef __cplusplus
}
#endif

#endif /* GINT_SYM_H */
