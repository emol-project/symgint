/*
 * ============================================================================
 * gint_r4c.h  --  Unified 4-component relativistic integral architecture
 * ============================================================================
 * Implements DESIGN_symgint_four_component (2026-12-23):
 *   Stage 1 (gint_rpair.c)   : Numerically stable 1D derivative expansion
 *                              (differentiating only the smaller exponent and
 *                              deriving the steeper side via D10 = -tQ - D01,
 *                              D11 = -tD01 - D02), pre-transformed into
 *                              spherical (or bare Cartesian) Hermite tables
 *                              E^P[p, mi, mj, tuv] with per-kind Schwarz bounds.
 *   Stage 2 (gint_rkernel.c) : Single unified Coulomb / r12 Hermite kernel
 *                              R[tx, ty, tz] built via Sasaki's 1D GINTA matrix
 *                              G and radial weights W_k (with s_ax == 0 pruning).
 *   Stage 3 (gint_rint.c)    : Unified 1e (point & Gaussian nucleus V, W) and
 *                              2e quartet driver evaluating any requested subset
 *                              of (LL|LL), (SS|LL), (LL|SS), (SS|SS), Gaunt
 *                              (LS|LS, LS|SL), and Breit gauge from ONE kernel.
 *   Stage 4 (gint_sym_rjk.c) : 4-component point-group J (5-component unified
 *                              density rho[t]), skeleton K, axial/polar group
 *                              averaging, and orbit-representative visitor
 *                              gint_sym_r2e_visit for hexpr-spinor X^kappa.
 *
 * Pure C11, zero mutable globals, fully thread-safe (explicit GintRWork).
 * ============================================================================
 */
#ifndef GINT_R4C_H
#define GINT_R4C_H

#include "gint.h"
#include "gint_sym.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * 1. TUV Indexing & Pair Kinds
 * ============================================================================ */

typedef enum {
    GINT_R_LL = 1u << 0,   /* 1 comp  : mu * nu */
    GINT_R_SS = 1u << 1,   /* 4 comps : Omega_0 = grad.grad, Omega_k = (grad x grad)_k */
    GINT_R_LS = 1u << 2,   /* 3 comps : g_a(mu, nu) = mu * d_a nu */
    GINT_R_SL = 1u << 3    /* 3 comps : g_a(nu, mu) = (d_a mu) * nu */
} GintRKind;

/* Number of 3D Hermite indices (t, u, v) with t + u + v <= L: (L+1)(L+2)(L+3)/6 */
static inline int gint_rtuv_count(int L) {
    return (L + 1) * (L + 2) * (L + 3) / 6;
}

typedef struct {
    int t, u, v;
} GintTUV;

/* Fill canonical TUV table for t + u + v <= L (t outer, u middle, v inner) */
void gint_rtuv_fill(int L, GintTUV *out);

/* ============================================================================
 * 2. Pre-expanded Shell Pair (gint_rpair.c)
 * ============================================================================ */

typedef struct {
    int          ish, jsh;
    int          la, lb;
    int          noi, noj;     /* output angular dims (2l+1 if spherical, else ncart) */
    int          L_ll;         /* la + lb */
    int          L_ls;         /* la + lb + 1 */
    int          L_ss;         /* la + lb + 2 */
    int          ntuv_ll;      /* gint_rtuv_count(L_ll) */
    int          ntuv_ls;      /* gint_rtuv_count(L_ls) */
    int          ntuv_ss;      /* gint_rtuv_count(L_ss) */
    unsigned int kinds;        /* bitmask of GintRKind present */
    int          npair;        /* surviving primitive pairs */

    double      *gamma;        /* [npair] alpha_a + alpha_b */
    double      *P;            /* [npair * 3] composite center */
    double      *K;            /* [npair] c_a * c_b * exp(-mu_ab * |Ra - Rb|^2) */
    double      *alpha_a;      /* [npair] exact alpha_a */
    double      *alpha_b;      /* [npair] exact alpha_b (stored directly, never gamma - alpha_a) */

    /* Hermite expansion coefficients E[ip][comp][mi * noj + mj][tuv]:
     *   E_ll : [npair * 1 * noi * noj * ntuv_ll]
     *   E_ss : [npair * 4 * noi * noj * ntuv_ss]  (comp = 0, x, y, z)
     *   E_ls : [npair * 3 * noi * noj * ntuv_ls]  (comp = x, y, z: mu * d_a nu)
     *   E_sl : [npair * 3 * noi * noj * ntuv_ls]  (comp = x, y, z: (d_a mu) * nu)
     * NULL if the corresponding GintRKind bit was not requested. */
    double      *E_ll;
    double      *E_ss;
    double      *E_ls;
    double      *E_sl;

    /* Per-kind Schwarz upper bounds sqrt(max |(ij|ij)|), computed on demand or at create */
    double       schwarz_ll;
    double       schwarz_ss[4];
    double       schwarz_ls[3];
    double       schwarz_sl[3];
    bool         has_schwarz;
    double       schwarz_ss_max;    /* max_p schwarz_ss[p] */
    double       schwarz_gaunt_ls;  /* max_{p,ij} sqrt(|C^Gaunt_{pp}(LS|LS)_{ij,ij}|) */
    double       schwarz_gaunt_sl;  /* max_{p,ij} sqrt(|C^Gaunt_{pp}(SL|SL)_{ij,ij}|) */
} GintRPair;

/* Build pre-expanded shell pair with stable steep-exponent derivative tables.
 * If Ti == NULL or Tj == NULL, retains bare Cartesian basis for that index;
 * otherwise transforms using the ORIGINAL shell angular transform (e.g.
 * gint_get_c2s(ctx, l, GINT_SPH_LIBCINT) or GINT_SPH_LEANFS). */
GintRPair *gint_rpair_create(const GintContext *ctx, const GintMol *mol,
                             int ish, int jsh, unsigned int kinds,
                             const GintAngTransform *Ti,
                             const GintAngTransform *Tj);

void       gint_rpair_destroy(GintRPair *pair);

/* Compute and cache Schwarz bounds on `pair` (for every kind bit present). */
void       gint_rpair_compute_schwarz(const GintContext *ctx, GintRPair *pair);

/* ============================================================================
 * 3. Unified Hermite Kernel R[tx, ty, tz] & Reusable Thread Workspace (gint_rkernel.c)
 * ============================================================================ */

typedef struct {
    int     cap_L;       /* max total L allocated */
    int     cap_tuv;     /* max ntuv allocated */
    double *R_c;         /* Coulomb R[(L+1)^3] */
    double *R_r;         /* r12 R[(L+1)^3] */
    double *G_ax;        /* 3 * (L+1) * (L+1) GINTA 1D matrices */
    double *W;           /* (L+2) radial weights */
    double *F;           /* (L+2) Boys values */
    double *Kz;          /* (L+1) * (L+1) intermediate */
    double *T_tmp;       /* general scratch for pair contractions */
    size_t  cap_tmp;
} GintRWork;

GintRWork *gint_rwork_create(int max_L);
void       gint_rwork_destroy(GintRWork *work);

/* Build 3D Hermite kernel R[(tx*(m+1) + ty)*(m+1) + tz] for tx+ty+tz <= m:
 *   op == GINT_2E_COULOMB : 1 / r12  (weights (-2*mu)^k F_k(T))
 *   op == GINT_2E_R12     : r12      (weights [(1+T)F_0 - T F_1]/mu, (-2*mu)^(k-1)(F_{k-1}-F_k))
 * Includes prefactor 2 * pi^(5/2) / (g1 * g2 * sqrt(g1 + g2)) (caller multiplies K1 * K2).
 * Exploits s_ax == 0.0 automatically via gint_ginta_matrix_1d. */
void gint_rkernel_build(const GintContext *ctx, GintRWork *work,
                        Gint2eOp op, int m,
                        double g1, const double P1[3],
                        double g2, const double P2[3],
                        double *R_out);

/* Build 1-center nuclear Hermite kernel R[(tx*(m+1) + ty)*(m+1) + tz] for tx+ty+tz <= m:
 *   xi <= 0.0 : exact point nucleus limit (2*pi / g1) * (-2*g1)^k F_k(g1 * s^2)
 *   xi >  0.0 : Gaussian nucleus as a pair (g2 = xi, K2 = (xi/pi)^(3/2), P2 = Rc)
 * Caller multiplies K1 (and -Z_A if assembling nuclear attraction). */
void gint_rkernel_build_nuc(const GintContext *ctx, GintRWork *work,
                            int m, double g1, const double P1[3],
                            const double Rc[3], double xi,
                            double *R_out);

/* ============================================================================
 * 4. Unified 1e and 2e Relativistic Integral Drivers (gint_rint.c)
 * ============================================================================ */

/* 1-center bare nuclear potential V (1 comp) and small-component W (4 comps, p=0,x,y,z).
 * Either V or W may be NULL. Output layout: comp-major, row-major in (mi, mj):
 *   V[mi * noj + mj],  W[p * (noi * noj) + mi * noj + mj].
 * Positive bare potential (+v_C, without -Z_C). xi <= 0: point nucleus; xi > 0: Gaussian. */
void gint_r1e_nuc_center(const GintContext *ctx, const GintRPair *pair,
                         const double Rc[3], double xi,
                         GintRWork *work, double *V, double *W);

/* Total nuclear attraction sum_A (-Z_A) v_A for V (1 comp) and/or W (4 comps).
 * atm_xi: [natm] per-atom Gaussian exponent (NULL or <=0 -> point nucleus). */
void gint_r1e_nuc(const GintContext *ctx, const GintMol *mol,
                  const GintRPair *pair, const double *atm_xi,
                  GintRWork *work, double *V, double *W);

/* Unified 2-electron quartet evaluation from ONE Coulomb (and optionally ONE r12) kernel.
 * Pass NULL for any output not needed.
 * Output layout: comp-major, row-major in (mi, mj, mk, ml):
 *   qidx = ((mi * noj + mj) * nok + mk) * nol + ml,  ntot = noi*noj*nok*nol.
 *   llll       :  1 comp  : (LL|LL)
 *   ssll       :  4 comps : (SS_p|LL)                 [p = 0,x,y,z]
 *   llss       :  4 comps : (LL|SS_q)                 [q = 0,x,y,z]
 *   ssss       : 16 comps : (SS_p|SS_q)               [p*4 + q]
 *   gaunt_lsls : 16 comps : C^Gaunt_{pq}(LS|LS)       [p*4 + q] (U^p_{aj} U^q_{al} G_{jl})
 *   gaunt_lssl : 16 comps : C^Gaunt_{pq}(LS|SL)       [p*4 + q]
 *   gauge_lsls : 16 comps : C^Gauge_{pq}(LS|LS)       [p*4 + q] (U^p_{aj} U^q_{bl} B_{aj,bl})
 *   gauge_lssl : 16 comps : C^Gauge_{pq}(LS|SL)       [p*4 + q]
 * Note: For Gaunt/Gauge C_{pq}, caller applies phase (-i for p=0, sigma_k for p=k;
 * for SL, +i for q=0, sigma_k for q=k), Gaunt sign -1, and gauge factor +1/2. */
void gint_r2e_quartet(const GintContext *ctx,
                      const GintRPair *ab, const GintRPair *cd,
                      GintRWork *work,
                      double *llll, double *ssll, double *llss, double *ssss,
                      double *gaunt_lsls, double *gaunt_lssl,
                      double *gauge_lsls, double *gauge_lssl);

/* Extended unified 2e quartet driver also returning (SL|LS) and (SL|SL) for Gaunt
 * and Breit gauge (all from the SAME Coulomb and r12 kernels), enabling exact 8-fold
 * W4 permutation expansion from ONE quartet evaluation per orbit representative. */
void gint_r2e_quartet_ex(const GintContext *ctx,
                         const GintRPair *ab, const GintRPair *cd,
                         GintRWork *work,
                         double *llll, double *ssll, double *llss, double *ssss,
                         double *gaunt_lsls, double *gaunt_lssl,
                         double *gaunt_slls, double *gaunt_slsl,
                         double *gauge_lsls, double *gauge_lssl,
                         double *gauge_slls, double *gauge_slsl);

/* ============================================================================
 * 5. 4-Component Point-Group J, K & Orbit-Representative Visitor (gint_sym_rjk.c)
 * ============================================================================ */

typedef struct {
    bool   do_coulomb;     /* include (LL|LL), (SS|LL), (LL|SS) */
    bool   do_ssss;        /* include (SS|SS) (small & expensive; optional) */
    bool   do_gaunt;       /* include Gaunt (LS/SL) */
    bool   do_gauge;       /* include Breit gauge (LS/SL) */
    bool   use_skeleton;   /* use point-group orbit representatives (default true) */
    bool   do_symmetrize;  /* apply SE 36.5 group average (default true; false for control) */
    double c_light;        /* speed of light in a.u. (default 137.035999084) */
    double thresh;         /* Schwarz screening threshold (<= 0 -> 1e-13) */
} GintRJKOpts;

static inline GintRJKOpts gint_rjk_opts_default(void) {
    GintRJKOpts o;
    o.do_coulomb    = true;
    o.do_ssss       = true;
    o.do_gaunt      = false;
    o.do_gauge      = false;
    o.use_skeleton  = true;
    o.do_symmetrize = true;
    o.c_light       = 137.035999084;
    o.thresh        = 1e-13;
    return o;
}

/*
 * 4-Component Point-Group Coulomb (+ optional Gaunt/Gauge) J and K builder:
 *   D_ll[4 * nao*nao], D_ss[4 * nao*nao], D_ls[4 * nao*nao] (D_ls may be NULL if !do_gaunt && !do_gauge)
 *   J_ll[4 * nao*nao], J_ss[4 * nao*nao]  (unified 5-component density J-engine for Coulomb!)
 *   K_ll[4 * nao*nao], K_ss[4 * nao*nao], K_ls[4 * nao*nao] (may be NULL if not needed)
 *   All matrices are real, row-major [p * nao*nao + mu * nao + nu], p = 0, x, y, z,
 *   in the LeanFS spherical AO basis of `sp` (GintSymSpace).
 *   Returns 0 on success.
 */
int gint_sym_rjk(const GintContext *ctx, const GintMol *mol,
                 const GintSymSpace *sp, const GintRJKOpts *opts,
                 const double *D_ll, const double *D_ss, const double *D_ls,
                 double *J_ll, double *J_ss,
                 double *K_ll, double *K_ss, double *K_ls,
                 GintSym2eStats *stats);

/* Reusable SCF plan caching pre-expanded shell pairs, Schwarz bounds, and
 * point-group orbit representatives (avoids recomputing them every SCF cycle). */
typedef struct GintRJKPlan GintRJKPlan;

GintRJKPlan *gint_rjk_plan_create(const GintContext *ctx, const GintMol *mol,
                                  const GintSymSpace *sp, unsigned int kinds,
                                  bool use_skeleton);
void         gint_rjk_plan_destroy(GintRJKPlan *plan);

/* Number of W-unique quartets and skeleton representatives stored in `plan`. */
long         gint_rjk_plan_n_quartets(const GintRJKPlan *plan);
long         gint_rjk_plan_n_reps(const GintRJKPlan *plan);

/* Run 4c J/K using a precomputed `plan`. Supports lock-free parallel partitioning
 * across `nparts >= 1` chunks (`0 <= part < nparts`); when `nparts > 1`, caller
 * sums partial J/K outputs across parts and calls `gint_sym_symmetrize_quat` once
 * (if `opts->do_symmetrize` is set and `nparts == 1`, symmetrization is done inside). */
int gint_sym_rjk_plan_run(const GintRJKPlan *plan, const GintRJKOpts *opts,
                          int part, int nparts,
                          const double *D_ll, const double *D_ss, const double *D_ls,
                          double *J_ll, double *J_ss,
                          double *K_ll, double *K_ss, double *K_ls,
                          GintSym2eStats *stats);

/* Block passed to gint_sym_r2e_visit callback for each orbit representative Q0 */
typedef struct {
    int           dim[4];       /* spherical shell dims of Q0[0..3] */
    const double *llll;         /* [1  * ntot] or NULL */
    const double *ssll;         /* [4  * ntot] or NULL */
    const double *llss;         /* [4  * ntot] or NULL */
    const double *ssss;         /* [16 * ntot] or NULL */
    const double *gaunt_lsls;   /* [16 * ntot] or NULL */
    const double *gaunt_lssl;   /* [16 * ntot] or NULL */
    const double *gauge_lsls;   /* [16 * ntot] or NULL */
    const double *gauge_lssl;   /* [16 * ntot] or NULL */
    /* Per-quartet Schwarz upper bounds (Q_ab * Q_cd) for screening in X^kappa */
    double        schwarz_llll;
    double        schwarz_ssll;
    double        schwarz_llss;
    double        schwarz_ssss;
    double        schwarz_gaunt;
} GintRBlock;

typedef int (*GintRVisitFn)(void *user, const int Q0[4], double weight,
                            const GintRBlock *blk);

/* Visit every point-group orbit representative Q0 (with weight w(Q0)) and pass
 * the requested relativistic integral blocks to `fn`. Stops early if `fn` returns != 0. */
int gint_sym_r2e_visit(const GintContext *ctx, const GintMol *mol,
                       const GintSymSpace *sp, unsigned int kinds,
                       bool do_gauge, bool use_skeleton,
                       GintRVisitFn fn, void *user,
                       GintSym2eStats *stats);

#ifdef __cplusplus
}
#endif

#endif /* GINT_R4C_H */
