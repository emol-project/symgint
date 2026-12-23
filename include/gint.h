/*
 * ============================================================================
 * gint.h  --  Core C11 API for the GINT molecular integral library
 * ============================================================================
 *
 * Formulation: F. Sasaki's GINT method (1973)
 *   1. Gaussian Product Theorem -> overlap charge distribution rho_ab(r)
 *   2. GLAD recurrence (1D per Cartesian axis) -> Q_{a,ab}(d/dX_ab)
 *   3. Relative coordinate convolution -> Q_a(d/ds_a) = Q_{a,ab}(d/ds_a) Q_{a,cd}(-d/ds_a)
 *   4. GINTA A_{n,p} transform (1D per axis) -> H_a((1/s) d/ds)
 *   5. 1D polynomial product H = H_x H_y H_z and inner product with (-2*mu)^k F_k(mu s^2)
 *
 * Design principles:
 *   - Pure C11, zero global mutable state, fully thread-safe.
 *   - Arbitrary angular momentum L (tables dynamically sized by GintContext).
 *   - Bare Cartesian monomial convention in the core:
 *       chi_{nx,ny,nz}(r) = (x-Xa)^nx (y-Ya)^ny (z-Za)^nz * sum_p c_p exp(-alpha_p |r-Ra|^2)
 *     so all Cartesian components in a shell share contraction coefficients and
 *     1D GLAD tables. Component-specific or spherical normalizations are applied
 *     cleanly in the angular transform / adapter layer.
 *   - Symmetry-ready: GintPair caches axis-alignment flags (for linear molecules
 *     C_infv / D_infh and symmetry planes), and GintAngTransform abstracts
 *     Cart -> Real/Complex Spherical or SALC basis transformations.
 * ============================================================================
 */
#ifndef GINT_H
#define GINT_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * 1. Constants & Axis Flags
 * ============================================================================ */

/* Bitmask for GintPair::axis_flags (useful for linear/planar symmetry) */
enum {
    GINT_AXIS_X_ZERO = 1u << 0,  /* Xa == Xb == 0 */
    GINT_AXIS_Y_ZERO = 1u << 1,  /* Ya == Yb == 0 */
    GINT_AXIS_Z_ZERO = 1u << 2,  /* Za == Zb == 0 */
    GINT_AXIS_X_EQ   = 1u << 3,  /* Xa == Xb */
    GINT_AXIS_Y_EQ   = 1u << 4,  /* Ya == Yb */
    GINT_AXIS_Z_EQ   = 1u << 5   /* Za == Zb */
};

/* Spherical ordering conventions */
typedef enum {
    GINT_SPH_LIBCINT = 0,  /* l=1: px,py,pz; l>=2: m=-l..+l (libcint/PySCF/EMOL) */
    GINT_SPH_STD_M   = 1,  /* all l>=0: strictly m=-l..+l (l=1: py,pz,px) */
    GINT_SPH_LEANFS  = 2   /* all l>=0: m = 0, +1(1c), -1(1s), +2(2c), -2(2s), ... (LeanFS SE 24.1) */
} GintSphOrder;

/* 2-electron operator selection (preserves Sasaki's IUX / WOCI capability) */
typedef enum {
    GINT_2E_COULOMB = 0,   /* 1 / r_12 */
    GINT_2E_CONTACT = 1,   /* delta(r_1 - r_2), original GINT WOCI */
    GINT_2E_R12     = 2    /* r_12 (used for Breit gauge term d_a d_b r_12) */
} Gint2eOp;

/* ============================================================================
 * 2. Core Data Structures
 * ============================================================================ */

/* Cartesian angular momentum tuple (nx, ny, nz) with nx + ny + nz = l */
typedef struct {
    int nx;
    int ny;
    int nz;
} GintCartPow;

/* Precomputed Boys function table for F_0(T)..F_{max_m}(T) */
typedef struct {
    int     max_m;        /* maximum Boys order stored in table */
    int     m_stride;     /* max_m + 6 (includes Taylor guard terms) */
    int     steps_per_u;  /* grid steps per unit T (e.g. 64) */
    double  step_size;    /* 1.0 / steps_per_u */
    double  t_cut;        /* upper bound of table; asymptotic/upward used above */
    int     n_grid;       /* number of grid points */
    double *f_table;      /* [n_grid * m_stride] */
    double *exp_table;    /* [n_grid] exp(-T_k) */
} GintBoysTable;

/* Generic angular transformation matrix: Cartesian -> Spherical / SALC / Cylindrical */
typedef struct {
    int     l;            /* angular momentum */
    int     n_cart;       /* (l+1)*(l+2)/2 */
    int     n_out;        /* number of output functions (2l+1 for sph) */
    double *mat;          /* [n_out * n_cart] row-major: out[m] = sum_c mat[m*n_cart + c] * cart[c] */
    int    *m_label;      /* [n_out] magnetic quantum number m (for linear symmetry selection rules) */
} GintAngTransform;

/* Immutable, thread-safe context holding precomputed tables up to max_l */
typedef struct {
    int               max_l;
    int               max_n;        /* max polynomial degree = 4*max_l + 4 */
    double           *dfac;         /* [max_n + 2] dfac[k] = (2k-1)!!, dfac[0] = 1 */
    double           *fact;         /* [2*max_n + 2] fact[k] = k! */
    double           *anp;          /* packed Sasaki A_{n,p} table for n = 0..max_n */
    int              *anp_offset;   /* [max_n + 1] start index of row n in anp */
    GintBoysTable     boys;
    GintAngTransform *c2s_libcint;  /* [max_l + 1] bare-cart -> unit real sph (libcint order) */
    GintAngTransform *c2s_std_m;    /* [max_l + 1] bare-cart -> unit real sph (strict m=-l..+l) */
    GintAngTransform *c2s_leanfs;   /* [max_l + 1] bare-cart -> unit real sph (LeanFS 0,1c,1s,...) */
    double            pair_thresh;  /* exponent screening threshold (default 100.0, same as GINT) */
} GintContext;

/* Single contracted GTO shell (bare monomial convention) */
typedef struct {
    int     atm_idx;      /* 0-based atom/center index */
    int     l;            /* angular momentum quantum number >= 0 */
    int     nprim;        /* number of primitives >= 1 */
    double *exp;          /* [nprim] Gaussian exponents alpha_p > 0 */
    double *coef;         /* [nprim] contraction coefficients for bare monomials */
} GintShell;

/* Molecular geometry and basis set */
typedef struct {
    int        natm;
    double    *atm_charge; /* [natm] nuclear charges Z_A */
    double    *atm_xyz;    /* [natm * 3] coordinates in Bohr */
    int        nshell;
    GintShell *shells;     /* [nshell] */
    int        max_l;      /* maximum l among shells */
} GintMol;

/*
 * Overlap charge distribution rho_ab(r) = psi_a(r) * psi_b(r) for a shell pair.
 * Corresponds directly to Stage 1 of Sasaki's GINT algorithm.
 *
 * 1D GLAD polynomials Q_{axis}^{(a, b)}(d/dP_axis) are built once per primitive
 * pair for all 0 <= a <= la_max (default la; la+2 if built with kinetic support)
 * and 0 <= b <= lb, and shared across all Cartesian components of the shell pair.
 */
typedef struct {
    int          ish, jsh;
    int          la, lb;
    int          la_q;        /* max bra degree in Q1d (la + extra_la) */
    int          lb_q;        /* max ket degree in Q1d (lb + extra_lb) */
    int          q_stride;    /* la_q + lb_q + 1 */
    int          npair;       /* number of surviving primitive pairs */
    double       Ra[3];
    double       Rb[3];
    double      *gamma;       /* [npair] gamma_ab = alpha_a + alpha_b */
    double      *inv_2gamma;  /* [npair] 1 / (2 * gamma_ab) */
    double      *P;           /* [npair * 3] composite center R_ab */
    double      *K;           /* [npair] c_a * c_b * exp(-mu_ab * |Ra - Rb|^2) */
    double      *alpha_a;     /* [npair] alpha_a (for kinetic energy & bra derivatives) */
    double      *alpha_b;     /* [npair] alpha_b (for ket derivatives) */
    double      *Q1d;         /* [npair * 3 * (la_q+1) * (lb_q+1) * q_stride] */
    unsigned int axis_flags;  /* GINT_AXIS_* bitmask */
} GintPair;

/* ============================================================================
 * 3. Context & Tables API (gint_tables.c, gint_boys.c, gint_c2s.c)
 * ============================================================================ */

GintContext *gint_ctx_create(int max_l);
void         gint_ctx_destroy(GintContext *ctx);

/* Lookup Sasaki's A_{n,p} coefficient (0 <= p <= n/2) */
static inline double gint_anp(const GintContext *ctx, int n, int p) {
    return ctx->anp[ctx->anp_offset[n] + p];
}

/* Boys function F_0(T)..F_m(T) -> out[0..m] */
void gint_boys_eval(const GintContext *ctx, int m, double T, double *out);

/* Exact series/recurrence Boys evaluator (reference / overflow fallback) */
double gint_boys_exact_single(int m, double T);

/* Cartesian component count and canonical GINT/libcint lexicographic ordering */
static inline int gint_ncart(int l) { return (l + 1) * (l + 2) / 2; }
static inline int gint_nsph(int l)  { return 2 * l + 1; }
void gint_cart_powers(int l, GintCartPow *out);

/* Primitive normalization helpers */
double gint_norm_radial(int l, double alpha);
double gint_norm_cart(int nx, int ny, int nz, double alpha);
double gint_norm_axial(int l, double alpha);

/* ============================================================================
 * 4. Sasaki Algebraic Kernels (gint_poly.c)
 * ============================================================================ */

/* Single GLAD step (original FIAD): multiply polynomial q[0..deg] by (x - C)
 * where shift = P - C, inv_2gamma = 1/(2*gamma). Writes q[0..deg+1]. */
void gint_glad_step(double *q, int deg, double shift, double inv_2gamma);

/* Build complete 1D GLAD table Q[(a*(lb+1) + b)*stride + k] for 0<=a<=la, 0<=b<=lb */
void gint_glad_table_1d(double *Q, int la, int lb,
                        double PA, double PB, double inv_2gamma);

/* 1D polynomial multiplication (original FIAB): out[0..da+db] = a * b */
void gint_poly_mul(const double *a, int da,
                   const double *b, int db, double *out);

/* 1D polynomial multiplication with alternating sign on b: out(t) = a(t) * b(-t) */
void gint_poly_mul_neg(const double *a, int da,
                       const double *b, int db, double *out);

/*
 * Sasaki GINTA 1D transform (original FFNTA):
 *   Q(d/ds_a) = sum_{n=0}^{deg} q[n] (d/ds_a)^n
 *   -> H(D_s) = sum_{k=0}^{eff_deg} h[k] D_s^k,   D_s = (1/s) d/ds
 *
 * Exploits s_comp == 0.0 (linear molecules & symmetry planes):
 *   returns effective degree of H, or -1 if H is identically zero.
 */
int gint_ginta_to_H(const GintContext *ctx,
                    const double *q, int deg, double s_comp, double *h);

/*
 * Build Sasaki's 1D GINTA matrix G[n * stride + k] for 0 <= n <= nmax,
 * mapping (d/ds_a)^n -> sum_{k=kmin[n]}^{kmax[n]} G[n, k] * D_s^k
 * (corresponds directly to GintFormal.JEngine.gintaMat).
 * Exploits s_comp == 0.0 for exact single-term even parity pruning.
 */
void gint_ginta_matrix_1d(const GintContext *ctx, int nmax, double s_comp,
                          int stride, double *G, int *kmin, int *kmax);

/* ============================================================================
 * 5. Molecule & Shell-Pair API (gint_basis.c, gint_pair.c)
 * ============================================================================ */

GintMol *gint_mol_create(int natm, const double *atm_charge, const double *atm_xyz,
                         int nshell);
int      gint_mol_set_shell(GintMol *mol, int ish, int atm_idx, int l,
                            int nprim, const double *exp, const double *coef);
void     gint_mol_destroy(GintMol *mol);

/* Build overlap charge distribution rho_ab for shell pair (ish, jsh).
 * extra_la: set 0 for standard (S, V, 2E), 1 for bra 1st deriv, 2 for kinetic T.
 * extra_lb: set 0 for standard, 1 for ket 1st deriv (relativistic S/LS pairs). */
GintPair *gint_pair_create2(const GintContext *ctx, const GintMol *mol,
                            int ish, int jsh, int extra_la, int extra_lb);
GintPair *gint_pair_create(const GintContext *ctx, const GintMol *mol,
                           int ish, int jsh, int extra_la);
void      gint_pair_destroy(GintPair *pair);

/* Accessor for 1D GLAD polynomial Q_{axis}^{(na, nb)} of primitive pair ip */
static inline const double *gint_pair_q1d(const GintPair *pair, int ip,
                                          int axis, int na, int nb) {
    size_t per_axis = (size_t)(pair->la_q + 1) * (size_t)(pair->lb_q + 1) * (size_t)pair->q_stride;
    size_t idx = ((size_t)ip * 3u + (size_t)axis) * per_axis
               + ((size_t)na * (size_t)(pair->lb_q + 1) + (size_t)nb) * (size_t)pair->q_stride;
    return pair->Q1d + idx;
}

/* ============================================================================
 * 6. One-Electron Integrals (gint_1e.c) -- Bare Cartesian Layout
 *
 * Output layout (column-major, bra index i fastest):
 *   scalar: buf[j * nci + i]
 *   multi-component (comp = 0..ncomp-1): buf[comp * (nci * ncj) + j * nci + i]
 * ============================================================================ */

/* Overlap <a|b> */
void gint_1e_ovl(const GintContext *ctx, const GintPair *pair, double *sbuf);

/* Overlap <a|b> and Kinetic <a|-1/2 nabla^2|b> together (requires pair->la_q >= la+2) */
void gint_1e_ovl_kin(const GintContext *ctx, const GintPair *pair,
                     double *sbuf, double *tbuf);

/* Bare nuclear potential <a| 1/|r - R_C| |b> for a single center R_C[3] */
void gint_1e_pot_center(const GintContext *ctx, const GintPair *pair,
                        const double Rc[3], double *vbuf);

/* Total nuclear attraction sum_A (-Z_A) <a| 1/|r - R_A| |b> */
void gint_1e_nuc(const GintContext *ctx, const GintMol *mol,
                 const GintPair *pair, double *vbuf);

/* Per-atom bare potential <a| 1/|r - R_A| |b> -> buf[iatm * nci*ncj + j*nci + i] */
void gint_1e_nuc_raw(const GintContext *ctx, const GintMol *mol,
                     const GintPair *pair, double *vbuf);

/* Arbitrary-order Cartesian multipole moment around origin O[3]:
 *   <a| (x-Ox)^mx (y-Oy)^my (z-Oz)^mz |b> */
void gint_1e_moment_single(const GintPair *pair, const double origin[3],
                           int mx, int my, int mz, double *buf);

/* Dipole (3 comps: x,y,z) and optionally Quadrupole (6 comps: xx,xy,xz,yy,yz,zz)
 * around origin O[3]. Either dbuf or qbuf may be NULL. */
void gint_1e_moments(const GintPair *pair, const double origin[3],
                     double *dbuf, double *qbuf);

/*
 * Potential derivatives at a center R_C[3] via exact delta_2 -> infinity limit:
 *   dx, dy, dz >= 0: computes (d/ds_x)^dx (d/ds_y)^dy (d/ds_z)^dz V(R_C)
 *   where s = R_ab - R_C, so d/ds_a = -d/dR_{C,a}.
 *   - (0,0,0): potential V(R_C)
 *   - order 1: electric field E_a(R_C) = -dV/dR_{C,a} (matches original GINT ONAF)
 *   - order 2: field gradient d^2V/(dR_{C,a} dR_{C,b}) (matches original GINT ONAFG)
 */
void gint_1e_pot_deriv(const GintContext *ctx, const GintPair *pair,
                       const double Rc[3], int dx, int dy, int dz, double *buf);

/* Convenience wrappers: Electric field (3 comps) and Field gradient (6 comps) at R_C */
void gint_1e_efield(const GintContext *ctx, const GintPair *pair,
                    const double Rc[3], double *ebuf);
void gint_1e_efg(const GintContext *ctx, const GintPair *pair,
                 const double Rc[3], double *gbuf);

/* ============================================================================
 * 7. Two-Electron Integrals (gint_2e.c) -- Bare Cartesian Layout
 *
 * Output layout (column-major, i fastest):
 *   buf[((l * nck + k) * ncj + j) * nci + i]
 * ============================================================================ */

/* Evaluate (ab | op | cd) for two prebuilt shell pairs (op = COULOMB or CONTACT) */
void gint_2e_pair_quartet(const GintContext *ctx,
                          const GintPair *pair_ab, const GintPair *pair_cd,
                          Gint2eOp op, double *buf);

/* Convenience shell-quartet wrapper */
void gint_2e_shell_quartet(const GintContext *ctx, const GintMol *mol,
                           int ish, int jsh, int ksh, int lsh,
                           Gint2eOp op, double *buf);

/*
 * Pure-Sasaki 1D GINTA Sum-Factorization J-Engine (gint_jengine.c):
 *   Builds the exact AO Coulomb matrix J_pq = sum_{rs} (pq|rs) D_rs directly
 *   via GLAD pre-contraction + 1D GINTA axis-separated sum-factorization
 *   (no 3D MD R_{TUV} table) + Schwarz inequality screening.
 *
 *   sph     : 1 = real spherical (order = GINT_SPH_STD_M), 0 = bare Cartesian
 *   thresh  : Schwarz screening threshold (<= 0 defaults to 1e-14)
 *   D_ao    : [nao * nao] symmetric density matrix
 *   J_ao    : [nao * nao] output Coulomb matrix (overwritten)
 */
void gint_mol_jengine(const GintContext *ctx, const GintMol *mol,
                      int sph, double thresh,
                      const double *D_ao, double *J_ao);

/* ============================================================================
 * 8. Angular Transformation API (gint_c2s.c)
 * ============================================================================ */

const GintAngTransform *gint_get_c2s(const GintContext *ctx, int l, GintSphOrder order);

/* Apply 1-index transformation: dst(n_out, ncols) = T * src(n_cart, ncols) */
void gint_ang_transform_left(const GintAngTransform *T, int ncols,
                             const double *src, double *dst);

/* Transform 1E block (nci x ncj) -> (nout_i x nout_j) */
void gint_ang_transform_1e(const GintAngTransform *Ti, const GintAngTransform *Tj,
                           const double *src, double *dst);

/* Transform 2E block (nci x ncj x nck x ncl) -> (nout_i x nout_j x nout_k x nout_l) */
void gint_ang_transform_2e(const GintAngTransform *Ti, const GintAngTransform *Tj,
                           const GintAngTransform *Tk, const GintAngTransform *Tl,
                           const double *src, double *dst);

#ifdef __cplusplus
}
#endif

#endif /* GINT_H */
