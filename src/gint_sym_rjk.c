/*
 * ============================================================================
 * gint_sym_rjk.c  --  Optimized 4-component relativistic J, K & visitor engine:
 *   - Reusable GintRJKPlan caching upper-triangular GintRPair (P >= Q),
 *     Schwarz bounds, and point-group orbit representatives
 *   - Folded + skeleton 5-component unified Coulomb J-engine:
 *       ket fold (R >= S), bra fold (P >= Q), dual-direction (PQ >= RS),
 *       point-group skeleton (gint_sym_skel_weight4) + Schwarz screening
 *   - 1-call-per-representative K for Coulomb, Gaunt, and Breit:
 *       evaluates gint_r2e_quartet_ex ONCE per representative (P, Q, R, S),
 *       expands all unique W4 permutations via index permutation + z_p signs,
 *       with per-component-group Schwarz screening (opts.thresh)
 *   - Lock-free parallel partitioning (part, nparts)
 *   - SE 36.5 axial/polar quaternion averaging (A(g) = 1 (+) det(R) * R)
 *   - Orbit-representative visitor gint_sym_r2e_visit with Schwarz bounds
 *
 * Pure C11, zero mutable globals, fully thread-safe.
 * ============================================================================
 */
#include "gint_r4c.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* 8-fold shell quartet permutations matching gint_sym_jk.c */
static const int W4_RJK[8][4] = {
    {0, 1, 2, 3}, {1, 0, 2, 3}, {0, 1, 3, 2}, {1, 0, 3, 2},
    {2, 3, 0, 1}, {3, 2, 0, 1}, {2, 3, 1, 0}, {3, 2, 1, 0}
};

/* Quaternion product e_a * e_b = sgn * e_idx */
static const int Q_IDX[4][4] = {
    {0, 1, 2, 3},
    {1, 0, 3, 2},
    {2, 3, 0, 1},
    {3, 2, 1, 0}
};
static const double Q_SGN[4][4] = {
    { 1.0,  1.0,  1.0,  1.0},
    { 1.0, -1.0, -1.0,  1.0},
    { 1.0,  1.0, -1.0, -1.0},
    { 1.0, -1.0,  1.0, -1.0}
};
static const double Z_QUAT[4] = { 1.0, -1.0, -1.0, -1.0 };

/* ============================================================================
 * 0. Reusable GintRJKPlan (Section 6.1)
 * ============================================================================ */

typedef struct {
    int P, Q, R, S;
    int w;
} GintRRep;

struct GintRJKPlan {
    const GintContext  *ctx;
    const GintMol      *mol;
    const GintSymSpace *sp;
    unsigned int        kinds;
    bool                use_skeleton;
    int                 n_bsh;
    int                 nao;
    int                 max_L;
    int                 max_dim;
    int                 n_pairs_tri; /* n_bsh * (n_bsh + 1) / 2 */
    GintRPair         **pairs_tri;   /* indexed by tri_idx(P, Q) for P >= Q */
    long                n_quartets_w;
    long                n_reps;
    GintRRep           *reps;        /* [n_reps] */
};

static inline int tri_idx(int P, int Q) {
    /* Requires P >= Q >= 0 */
    return (P * (P + 1)) / 2 + Q;
}

GintRJKPlan *gint_rjk_plan_create(const GintContext *ctx, const GintMol *mol,
                                  const GintSymSpace *sp, unsigned int kinds,
                                  bool use_skeleton) {
    if (!ctx || !mol || !sp) return NULL;
    if (kinds == 0u) kinds = GINT_R_LL | GINT_R_SS;

    GintRJKPlan *plan = (GintRJKPlan *)calloc(1, sizeof(GintRJKPlan));
    if (!plan) return NULL;

    int n_bsh = sp->n_bsh;
    plan->ctx          = ctx;
    plan->mol          = mol;
    plan->sp           = sp;
    plan->kinds        = kinds;
    plan->use_skeleton = use_skeleton && (sp->nops > 1);
    plan->n_bsh        = n_bsh;
    plan->nao          = sp->nao;
    plan->n_pairs_tri  = (n_bsh * (n_bsh + 1)) / 2;

    plan->pairs_tri = (GintRPair **)calloc((size_t)plan->n_pairs_tri, sizeof(GintRPair *));
    if (!plan->pairs_tri) { gint_rjk_plan_destroy(plan); return NULL; }

    int max_L = 0, max_dim = 1;
    for (int P = 0; P < n_bsh; P++) {
        if (mol->shells[P].l > max_L) max_L = mol->shells[P].l;
        if (sp->bsh_dim[P] > max_dim) max_dim = sp->bsh_dim[P];
        const GintAngTransform *Ti = gint_get_c2s(ctx, mol->shells[P].l, GINT_SPH_LEANFS);
        for (int Q = 0; Q <= P; Q++) {
            const GintAngTransform *Tj = gint_get_c2s(ctx, mol->shells[Q].l, GINT_SPH_LEANFS);
            GintRPair *pr = gint_rpair_create(ctx, mol, P, Q, kinds, Ti, Tj);
            if (pr) gint_rpair_compute_schwarz(ctx, pr);
            plan->pairs_tri[tri_idx(P, Q)] = pr;
        }
    }
    plan->max_L   = max_L;
    plan->max_dim = max_dim;

    /* Collect orbit representatives (or all W-unique quartets when !use_skeleton) */
    long cap = 64, n_reps = 0, q_all = 0;
    GintRRep *reps = (GintRRep *)malloc((size_t)cap * sizeof(GintRRep));
    if (!reps) { gint_rjk_plan_destroy(plan); return NULL; }

    bool do_skel = plan->use_skeleton;
    for (int P = 0; P < n_bsh; P++) {
        for (int Q = 0; Q <= P; Q++) {
            int pq = P * n_bsh + Q;
            for (int R = 0; R <= P; R++) {
                for (int S = 0; S <= R; S++) {
                    if (R * n_bsh + S > pq) continue;
                    q_all++;
                    int w = do_skel ? gint_sym_skel_weight4(sp, P, Q, R, S) : 1;
                    if (w == 0) continue;
                    if (n_reps == cap) {
                        cap *= 2;
                        GintRRep *nr = (GintRRep *)realloc(reps, (size_t)cap * sizeof(GintRRep));
                        if (!nr) { free(reps); gint_rjk_plan_destroy(plan); return NULL; }
                        reps = nr;
                    }
                    reps[n_reps].P = P;
                    reps[n_reps].Q = Q;
                    reps[n_reps].R = R;
                    reps[n_reps].S = S;
                    reps[n_reps].w = w;
                    n_reps++;
                }
            }
        }
    }
    plan->n_quartets_w = q_all;
    plan->n_reps       = n_reps;
    plan->reps         = reps;
    return plan;
}

void gint_rjk_plan_destroy(GintRJKPlan *plan) {
    if (!plan) return;
    if (plan->pairs_tri) {
        for (int i = 0; i < plan->n_pairs_tri; i++) gint_rpair_destroy(plan->pairs_tri[i]);
        free(plan->pairs_tri);
    }
    free(plan->reps);
    free(plan);
}

long gint_rjk_plan_n_quartets(const GintRJKPlan *plan) {
    return plan ? plan->n_quartets_w : 0;
}

long gint_rjk_plan_n_reps(const GintRJKPlan *plan) {
    return plan ? plan->n_reps : 0;
}

/* ============================================================================
 * 1. Folded + Skeleton 5-Component Unified Coulomb J-Engine (Items 2 & 3)
 * ============================================================================
 * 1. Ket folding (R >= S):
 *      rho_RS[t] = sum_{lam in R, sig in S}
 *          E_LL(lam,sig)[t] * (D_LL(sig,lam) + [R>S]*D_LL(lam,sig))
 *        + inv_4c2 * sum_q z_q E_SS_q(lam,sig)[t] * (D_SS_q(sig,lam) + [R>S]*z_q*D_SS_q(lam,sig))
 * 2. Loop over representatives (P >= Q, R >= S, PQ >= RS) with weight w:
 *      - Schwarz screen representative against opts.thresh
 *      - Build ONE R_c[tx, ty, tz] per primitive quartet (ip, iq)
 *      - Contract BOTH directions: RS -> v[PQ] and (if PQ != RS) PQ -> v[RS]
 * 3. Post-contract v[PQ] -> J(P, Q) (P >= Q), then unfold J_p(Q, P) = z_p J_p(P, Q)
 * 4. Group-average J via gint_sym_symmetrize_quat (when nparts == 1 && do_symmetrize)
 */
static long build_unified_coulomb_j(const GintRJKPlan *plan,
                                    const GintRJKOpts *opts,
                                    int part, int nparts,
                                    const double *D_ll, const double *D_ss,
                                    double inv_4c2,
                                    double *J_ll, double *J_ss) {
    const GintContext  *ctx = plan->ctx;
    const GintSymSpace *sp  = plan->sp;
    int nao   = plan->nao;
    int n_bsh = plan->n_bsh;
    int ntri  = plan->n_pairs_tri;
    size_t nn = (size_t)nao * (size_t)nao;
    bool do_ssss = opts->do_ssss;
    double thresh = (opts->thresh > 0.0) ? opts->thresh : 0.0;

    int max_Lss = 0;
    for (int idx = 0; idx < ntri; idx++) {
        const GintRPair *pr = plan->pairs_tri[idx];
        if (pr && pr->L_ss > max_Lss) max_Lss = pr->L_ss;
    }
    GintRWork *work = gint_rwork_create(2 * max_Lss);

    /* Per-pair TUV tables, folded Hermite densities, potential accumulators, and density bounds */
    GintTUV **tuv_ll_arr = (GintTUV **)calloc((size_t)ntri, sizeof(GintTUV *));
    GintTUV **tuv_ss_arr = (GintTUV **)calloc((size_t)ntri, sizeof(GintTUV *));
    int     **sgn_ll_arr = (int     **)calloc((size_t)ntri, sizeof(int     *));
    int     **sgn_ss_arr = (int     **)calloc((size_t)ntri, sizeof(int     *));
    double  **rho_ll     = (double  **)calloc((size_t)ntri, sizeof(double  *));
    double  **rho_tot    = (double  **)calloc((size_t)ntri, sizeof(double  *));
    double  **v_ll_arr   = (double  **)calloc((size_t)ntri, sizeof(double  *));
    double  **v_ss_arr   = (double  **)calloc((size_t)ntri, sizeof(double  *));
    double   *dmax_ll    = (double   *)calloc((size_t)ntri, sizeof(double));
    double   *dmax_ss    = (double   *)calloc((size_t)ntri, sizeof(double));

    for (int R = 0; R < n_bsh; R++) {
        int r0 = sp->bsh_off[R], dr = sp->bsh_dim[R];
        for (int S = 0; S <= R; S++) {
            int s0 = sp->bsh_off[S], ds = sp->bsh_dim[S];
            int idx = tri_idx(R, S);
            const GintRPair *pr = plan->pairs_tri[idx];
            if (!pr || pr->npair == 0) continue;

            int nt_ll = pr->ntuv_ll;
            int nt_ss = pr->ntuv_ss;
            GintTUV *tuv_ll = (GintTUV *)malloc((size_t)nt_ll * sizeof(GintTUV));
            GintTUV *tuv_ss = (GintTUV *)malloc((size_t)nt_ss * sizeof(GintTUV));
            gint_rtuv_fill(pr->L_ll, tuv_ll);
            gint_rtuv_fill(pr->L_ss, tuv_ss);
            tuv_ll_arr[idx] = tuv_ll;
            tuv_ss_arr[idx] = tuv_ss;

            int *sll = (int *)malloc((size_t)nt_ll * sizeof(int));
            int *sss = (int *)malloc((size_t)nt_ss * sizeof(int));
            for (int a = 0; a < nt_ll; a++) sll[a] = ((tuv_ll[a].t + tuv_ll[a].u + tuv_ll[a].v) & 1) ? -1 : 1;
            for (int a = 0; a < nt_ss; a++) sss[a] = ((tuv_ss[a].t + tuv_ss[a].u + tuv_ss[a].v) & 1) ? -1 : 1;
            sgn_ll_arr[idx] = sll;
            sgn_ss_arr[idx] = sss;

            int *ll_to_ss = (int *)malloc((size_t)nt_ll * sizeof(int));
            for (int a = 0; a < nt_ll; a++) {
                int ib = 0;
                for (int b = 0; b < nt_ss; b++) {
                    if (tuv_ss[b].t == tuv_ll[a].t &&
                        tuv_ss[b].u == tuv_ll[a].u &&
                        tuv_ss[b].v == tuv_ll[a].v) { ib = b; break; }
                }
                ll_to_ss[a] = ib;
            }

            double *r_ll  = (double *)calloc((size_t)pr->npair * (size_t)nt_ll, sizeof(double));
            double *r_tot = (double *)calloc((size_t)pr->npair * (size_t)nt_ss, sizeof(double));
            if (J_ll) v_ll_arr[idx] = (double *)calloc((size_t)pr->npair * (size_t)nt_ll, sizeof(double));
            if (J_ss) v_ss_arr[idx] = (double *)calloc((size_t)pr->npair * (size_t)nt_ss, sizeof(double));

            size_t n2 = (size_t)dr * (size_t)ds;
            bool fold = (R > S);
            double dm_ll = 0.0, dm_ss = 0.0;

            if (D_ll) {
                for (int k = 0; k < dr; k++) {
                    for (int l = 0; l < ds; l++) {
                        double d1 = D_ll[(size_t)(s0 + l) * (size_t)nao + (size_t)(r0 + k)];
                        double dv = fold ? (d1 + D_ll[(size_t)(r0 + k) * (size_t)nao + (size_t)(s0 + l)]) : d1;
                        if (fabs(dv) > dm_ll) dm_ll = fabs(dv);
                    }
                }
            }
            if (D_ss) {
                for (int q = 0; q < 4; q++) {
                    const double *Dq = D_ss + (size_t)q * nn;
                    for (int k = 0; k < dr; k++) {
                        for (int l = 0; l < ds; l++) {
                            double d1 = Dq[(size_t)(s0 + l) * (size_t)nao + (size_t)(r0 + k)];
                            double dv = fold ? (d1 + Z_QUAT[q] * Dq[(size_t)(r0 + k) * (size_t)nao + (size_t)(s0 + l)]) : d1;
                            if (fabs(dv) > dm_ss) dm_ss = fabs(dv);
                        }
                    }
                }
            }
            dmax_ll[idx] = dm_ll;
            dmax_ss[idx] = dm_ss;

            for (int iq = 0; iq < pr->npair; iq++) {
                double k2 = pr->K[iq];
                double *dst_ll  = r_ll  + (size_t)iq * (size_t)nt_ll;
                double *dst_tot = r_tot + (size_t)iq * (size_t)nt_ss;

                if (D_ll && dm_ll > 0.0 && (pr->kinds & GINT_R_LL)) {
                    const double *Ell = pr->E_ll + (size_t)iq * n2 * (size_t)nt_ll;
                    for (int k = 0; k < dr; k++) {
                        for (int l = 0; l < ds; l++) {
                            double d1 = D_ll[(size_t)(s0 + l) * (size_t)nao + (size_t)(r0 + k)];
                            double dv = fold ? (d1 + D_ll[(size_t)(r0 + k) * (size_t)nao + (size_t)(s0 + l)]) : d1;
                            if (dv == 0.0) continue;
                            double wv = k2 * dv;
                            const double *e = Ell + ((size_t)k * (size_t)ds + (size_t)l) * (size_t)nt_ll;
                            for (int t = 0; t < nt_ll; t++) {
                                double c = wv * e[t];
                                dst_ll[t]            += c;
                                dst_tot[ll_to_ss[t]] += c;
                            }
                        }
                    }
                }

                if (D_ss && dm_ss > 0.0 && (pr->kinds & GINT_R_SS)) {
                    for (int q = 0; q < 4; q++) {
                        const double *Ess = pr->E_ss + ((size_t)iq * 4u + (size_t)q) * n2 * (size_t)nt_ss;
                        double scale_q = k2 * inv_4c2 * Z_QUAT[q];
                        const double *Dq = D_ss + (size_t)q * nn;
                        for (int k = 0; k < dr; k++) {
                            for (int l = 0; l < ds; l++) {
                                double d1 = Dq[(size_t)(s0 + l) * (size_t)nao + (size_t)(r0 + k)];
                                double dv = fold ? (d1 + Z_QUAT[q] * Dq[(size_t)(r0 + k) * (size_t)nao + (size_t)(s0 + l)]) : d1;
                                if (dv == 0.0) continue;
                                double wv = scale_q * dv;
                                const double *e = Ess + ((size_t)k * (size_t)ds + (size_t)l) * (size_t)nt_ss;
                                for (int t = 0; t < nt_ss; t++) dst_tot[t] += wv * e[t];
                            }
                        }
                    }
                }
            }

            rho_ll[idx]  = r_ll;
            rho_tot[idx] = r_tot;
            free(ll_to_ss);
        }
    }

    /* Loop over orbit representatives assigned to this partition */
    long q_eval = 0;
    for (long ri = part; ri < plan->n_reps; ri += nparts) {
        const GintRRep *rep = &plan->reps[ri];
        int idx1 = tri_idx(rep->P, rep->Q);
        int idx2 = tri_idx(rep->R, rep->S);
        const GintRPair *pab = plan->pairs_tri[idx1];
        const GintRPair *pcd = plan->pairs_tri[idx2];
        if (!pab || !pcd || pab->npair == 0 || pcd->npair == 0) continue;

        double wt = (double)rep->w;
        bool dual = (idx1 != idx2);

        /* Schwarz upper bound for this representative (both forward & backward directions) */
        if (thresh > 0.0) {
            double q1_ll = pab->schwarz_ll, q1_ss = pab->schwarz_ss_max;
            double q2_ll = pcd->schwarz_ll, q2_ss = pcd->schwarz_ss_max;
            double bnd = 0.0;
            /* Forward: RS -> PQ */
            if (J_ll) {
                double b1 = wt * q1_ll * (q2_ll * dmax_ll[idx2] + inv_4c2 * q2_ss * dmax_ss[idx2]);
                if (b1 > bnd) bnd = b1;
            }
            if (J_ss) {
                double b2 = wt * inv_4c2 * q1_ss * (q2_ll * dmax_ll[idx2] + (do_ssss ? inv_4c2 * q2_ss * dmax_ss[idx2] : 0.0));
                if (b2 > bnd) bnd = b2;
            }
            /* Backward: PQ -> RS */
            if (dual) {
                if (J_ll) {
                    double b1 = wt * q2_ll * (q1_ll * dmax_ll[idx1] + inv_4c2 * q1_ss * dmax_ss[idx1]);
                    if (b1 > bnd) bnd = b1;
                }
                if (J_ss) {
                    double b2 = wt * inv_4c2 * q2_ss * (q1_ll * dmax_ll[idx1] + (do_ssss ? inv_4c2 * q1_ss * dmax_ss[idx1] : 0.0));
                    if (b2 > bnd) bnd = b2;
                }
            }
            /* Include factor 2*4 safety margin for spin trace & 4 SS components */
            if (8.0 * bnd < thresh) continue;
        }
        q_eval++;

        int m_coul = pab->L_ss + pcd->L_ss;
        int mc1 = m_coul + 1;

        const GintTUV *tuv1_ll = tuv_ll_arr[idx1], *tuv1_ss = tuv_ss_arr[idx1];
        const GintTUV *tuv2_ll = tuv_ll_arr[idx2], *tuv2_ss = tuv_ss_arr[idx2];
        const int *sgn1_ll = sgn_ll_arr[idx1], *sgn1_ss = sgn_ss_arr[idx1];
        const int *sgn2_ll = sgn_ll_arr[idx2], *sgn2_ss = sgn_ss_arr[idx2];
        int nt1_ll = pab->ntuv_ll, nt1_ss = pab->ntuv_ss;
        int nt2_ll = pcd->ntuv_ll, nt2_ss = pcd->ntuv_ss;

        for (int ip = 0; ip < pab->npair; ip++) {
            double k1w = wt * pab->K[ip];
            double *v1_ll = J_ll ? (v_ll_arr[idx1] + (size_t)ip * (size_t)nt1_ll) : NULL;
            double *v1_ss = J_ss ? (v_ss_arr[idx1] + (size_t)ip * (size_t)nt1_ss) : NULL;
            const double *r1_tot = rho_tot[idx1] + (size_t)ip * (size_t)nt1_ss;
            const double *r1_ll  = rho_ll[idx1]  + (size_t)ip * (size_t)nt1_ll;

            for (int iq = 0; iq < pcd->npair; iq++) {
                gint_rkernel_build(ctx, work, GINT_2E_COULOMB, m_coul,
                                   pab->gamma[ip], &pab->P[ip * 3],
                                   pcd->gamma[iq], &pcd->P[iq * 3], work->R_c);

                const double *r2_tot = rho_tot[idx2] + (size_t)iq * (size_t)nt2_ss;
                const double *r2_ll  = rho_ll[idx2]  + (size_t)iq * (size_t)nt2_ll;

                /* Forward: RS -> PQ */
                if (v1_ll) {
                    for (int a = 0; a < nt1_ll; a++) {
                        int t1 = tuv1_ll[a].t, u1 = tuv1_ll[a].u, v1 = tuv1_ll[a].v;
                        double sum = 0.0;
                        for (int b = 0; b < nt2_ss; b++) {
                            double rb = r2_tot[b];
                            if (rb == 0.0) continue;
                            int tx = t1 + tuv2_ss[b].t, ty = u1 + tuv2_ss[b].u, tz = v1 + tuv2_ss[b].v;
                            sum += (double)sgn2_ss[b] * rb * work->R_c[((size_t)tx * (size_t)mc1 + (size_t)ty) * (size_t)mc1 + (size_t)tz];
                        }
                        v1_ll[a] += k1w * sum;
                    }
                }
                if (v1_ss) {
                    const GintTUV *tuv2 = do_ssss ? tuv2_ss : tuv2_ll;
                    const int     *sgn2 = do_ssss ? sgn2_ss : sgn2_ll;
                    const double  *rho2 = do_ssss ? r2_tot  : r2_ll;
                    int nt2 = do_ssss ? nt2_ss : nt2_ll;
                    for (int a = 0; a < nt1_ss; a++) {
                        int t1 = tuv1_ss[a].t, u1 = tuv1_ss[a].u, v1 = tuv1_ss[a].v;
                        double sum = 0.0;
                        for (int b = 0; b < nt2; b++) {
                            double rb = rho2[b];
                            if (rb == 0.0) continue;
                            int tx = t1 + tuv2[b].t, ty = u1 + tuv2[b].u, tz = v1 + tuv2[b].v;
                            sum += (double)sgn2[b] * rb * work->R_c[((size_t)tx * (size_t)mc1 + (size_t)ty) * (size_t)mc1 + (size_t)tz];
                        }
                        v1_ss[a] += k1w * sum;
                    }
                }

                /* Backward: PQ -> RS (same sign (-1)^|t_b| due to R(P2-P1) parity!) */
                if (dual) {
                    double k2w = wt * pcd->K[iq];
                    double *v2_ll = J_ll ? (v_ll_arr[idx2] + (size_t)iq * (size_t)nt2_ll) : NULL;
                    double *v2_ss = J_ss ? (v_ss_arr[idx2] + (size_t)iq * (size_t)nt2_ss) : NULL;
                    if (v2_ll) {
                        for (int b = 0; b < nt2_ll; b++) {
                            int t2 = tuv2_ll[b].t, u2 = tuv2_ll[b].u, v2 = tuv2_ll[b].v;
                            double sum = 0.0;
                            for (int a = 0; a < nt1_ss; a++) {
                                double ra = r1_tot[a];
                                if (ra == 0.0) continue;
                                int tx = tuv1_ss[a].t + t2, ty = tuv1_ss[a].u + u2, tz = tuv1_ss[a].v + v2;
                                sum += ra * work->R_c[((size_t)tx * (size_t)mc1 + (size_t)ty) * (size_t)mc1 + (size_t)tz];
                            }
                            v2_ll[b] += k2w * (double)sgn2_ll[b] * sum;
                        }
                    }
                    if (v2_ss) {
                        const GintTUV *tuv1 = do_ssss ? tuv1_ss : tuv1_ll;
                        const double  *rho1 = do_ssss ? r1_tot  : r1_ll;
                        int nt1 = do_ssss ? nt1_ss : nt1_ll;
                        (void)sgn1_ll; (void)sgn1_ss;
                        for (int b = 0; b < nt2_ss; b++) {
                            int t2 = tuv2_ss[b].t, u2 = tuv2_ss[b].u, v2 = tuv2_ss[b].v;
                            double sum = 0.0;
                            for (int a = 0; a < nt1; a++) {
                                double ra = rho1[a];
                                if (ra == 0.0) continue;
                                int tx = tuv1[a].t + t2, ty = tuv1[a].u + u2, tz = tuv1[a].v + v2;
                                sum += ra * work->R_c[((size_t)tx * (size_t)mc1 + (size_t)ty) * (size_t)mc1 + (size_t)tz];
                            }
                            v2_ss[b] += k2w * (double)sgn2_ss[b] * sum;
                        }
                    }
                }
            }
        }
    }

    /* Post-contract v[P, Q] -> J(P, Q) (P >= Q) and unfold J_p(Q, P) = z_p * J_p(P, Q) */
    for (int P = 0; P < n_bsh; P++) {
        int p0 = sp->bsh_off[P], dp = sp->bsh_dim[P];
        for (int Q = 0; Q <= P; Q++) {
            int q0 = sp->bsh_off[Q], dq = sp->bsh_dim[Q];
            int idx = tri_idx(P, Q);
            const GintRPair *pab = plan->pairs_tri[idx];
            if (!pab || pab->npair == 0) continue;

            size_t n1 = (size_t)dp * (size_t)dq;
            int nt1_ll = pab->ntuv_ll, nt1_ss = pab->ntuv_ss;

            if (J_ll && v_ll_arr[idx] && (pab->kinds & GINT_R_LL)) {
                for (int ip = 0; ip < pab->npair; ip++) {
                    const double *v1  = v_ll_arr[idx] + (size_t)ip * (size_t)nt1_ll;
                    const double *Ell = pab->E_ll + (size_t)ip * n1 * (size_t)nt1_ll;
                    for (int i = 0; i < dp; i++) {
                        for (int j = 0; j < dq; j++) {
                            const double *e = Ell + ((size_t)i * (size_t)dq + (size_t)j) * (size_t)nt1_ll;
                            double sum = 0.0;
                            for (int a = 0; a < nt1_ll; a++) sum += e[a] * v1[a];
                            double val = 2.0 * sum;
                            J_ll[(size_t)(p0 + i) * (size_t)nao + (size_t)(q0 + j)] += val;
                            if (P > Q) J_ll[(size_t)(q0 + j) * (size_t)nao + (size_t)(p0 + i)] += val;
                        }
                    }
                }
            }

            if (J_ss && v_ss_arr[idx] && (pab->kinds & GINT_R_SS)) {
                for (int ip = 0; ip < pab->npair; ip++) {
                    const double *v1 = v_ss_arr[idx] + (size_t)ip * (size_t)nt1_ss;
                    for (int p = 0; p < 4; p++) {
                        const double *Ess = pab->E_ss + ((size_t)ip * 4u + (size_t)p) * n1 * (size_t)nt1_ss;
                        double *Jp = J_ss + (size_t)p * nn;
                        double zp = Z_QUAT[p];
                        for (int i = 0; i < dp; i++) {
                            for (int j = 0; j < dq; j++) {
                                const double *e = Ess + ((size_t)i * (size_t)dq + (size_t)j) * (size_t)nt1_ss;
                                double sum = 0.0;
                                for (int a = 0; a < nt1_ss; a++) sum += e[a] * v1[a];
                                double val = 2.0 * inv_4c2 * sum;
                                Jp[(size_t)(p0 + i) * (size_t)nao + (size_t)(q0 + j)] += val;
                                if (P > Q) Jp[(size_t)(q0 + j) * (size_t)nao + (size_t)(p0 + i)] += zp * val;
                            }
                        }
                    }
                }
            }
        }
    }

    for (int i = 0; i < ntri; i++) {
        free(tuv_ll_arr[i]); free(tuv_ss_arr[i]);
        free(sgn_ll_arr[i]); free(sgn_ss_arr[i]);
        free(rho_ll[i]);     free(rho_tot[i]);
        free(v_ll_arr[i]);   free(v_ss_arr[i]);
    }
    free(dmax_ss); free(dmax_ll);
    free(v_ss_arr); free(v_ll_arr);
    free(rho_tot); free(rho_ll);
    free(sgn_ss_arr); free(sgn_ll_arr);
    free(tuv_ss_arr); free(tuv_ll_arr);
    gint_rwork_destroy(work);
    return q_eval;
}

/* ============================================================================
 * 2. 1-Call-Per-Representative Skeleton K Builder (Items 1 & 3)
 * ============================================================================ */

/* Permute a 4D scalar block src[dP, dQ, dR, dS] according to W4_RJK[wi]
 * into contiguous dst[da, db, dc, dd] multiplied by `sgn`. */
static void permute_4d_scalar(int wi, int dP, int dQ, int dR, int dS,
                              double sgn, const double *src, double *dst) {
    int sp = (wi >= 4);
    int s1 = (wi & 1);
    int s2 = ((wi >> 1) & 1);
    int da, db, dc, dd;
    if (!sp) {
        da = s1 ? dQ : dP; db = s1 ? dP : dQ;
        dc = s2 ? dS : dR; dd = s2 ? dR : dS;
    } else {
        da = s1 ? dS : dR; db = s1 ? dR : dS;
        dc = s2 ? dQ : dP; dd = s2 ? dP : dQ;
    }
    size_t stS = 1;
    size_t stR = (size_t)dS;
    size_t stQ = (size_t)dR * stR;
    size_t stP = (size_t)dQ * stQ;

    size_t st_a, st_b, st_c, st_d;
    if (!sp) {
        st_a = s1 ? stQ : stP; st_b = s1 ? stP : stQ;
        st_c = s2 ? stS : stR; st_d = s2 ? stR : stS;
    } else {
        st_a = s1 ? stS : stR; st_b = s1 ? stR : stS;
        st_c = s2 ? stQ : stP; st_d = s2 ? stP : stQ;
    }

    size_t idx = 0;
    for (int ia = 0; ia < da; ia++) {
        size_t oa = (size_t)ia * st_a;
        for (int ib = 0; ib < db; ib++) {
            size_t oab = oa + (size_t)ib * st_b;
            for (int ic = 0; ic < dc; ic++) {
                size_t oabc = oab + (size_t)ic * st_c;
                for (int id = 0; id < dd; id++) {
                    dst[idx++] = sgn * src[oabc + (size_t)id * st_d];
                }
            }
        }
    }
}

/* Accumulate K contribution from one ordered shell quartet (A, B, C, D)
 * with contiguous block `blk[p*nq+q][ia, ib, ic, id]`:
 *   kmode == 0 : Coulomb K_ll / K_ls / K_ss, D(B, C), phase = 1
 *   kmode == 1 : Gaunt/Breit K_ll from (LS|SL)(A,B|C,D): phase = +z_q, D_ss(B, C), e_p e_r e_q
 *   kmode == 2 : Gaunt/Breit K_ss from (LS|SL)(A,B|C,D) as (SL|LS)(C,D|A,B):
 *                K_ss(C, B), phase = +z_q, D_ll(D, A), e_q e_r e_p
 *   kmode == 3 : Gaunt/Breit K_ls from (LS|LS)(A,B|C,D):
 *                phase = -z_r, D_ls(C, B), e_p e_r e_q */
static void accum_k_block(int nao,
                          int a0, int da, int b0, int db,
                          int c0, int dc, int d0, int dd,
                          int np, int nq, double scale, int kmode,
                          const double *blk, const double *D_xy, double *K_xy) {
    if (!blk || !D_xy || !K_xy) return;
    size_t nn   = (size_t)nao * (size_t)nao;
    size_t ntot = (size_t)da * (size_t)db * (size_t)dc * (size_t)dd;

    for (int p = 0; p < np; p++) {
        for (int q = 0; q < nq; q++) {
            const double *Gpq = blk + ((size_t)p * (size_t)nq + (size_t)q) * ntot;
            for (int r = 0; r < 4; r++) {
                int lp = (kmode == 2) ? q : p;
                int rq = (kmode == 2) ? p : q;
                int pr_i = Q_IDX[lp][r];
                double pr_s = Q_SGN[lp][r];
                int w = Q_IDX[pr_i][rq];
                double fac = scale * pr_s * Q_SGN[pr_i][rq];
                if (kmode == 1 || kmode == 2) fac *= Z_QUAT[q];
                else if (kmode == 3)          fac *= -Z_QUAT[r];

                const double *Dr = D_xy + (size_t)r * nn;
                double       *Kw = K_xy + (size_t)w * nn;

                if (kmode == 2) {
                    for (int ic = 0; ic < dc; ic++) {
                        double *krow = Kw + (size_t)(c0 + ic) * (size_t)nao + (size_t)b0;
                        for (int id = 0; id < dd; id++) {
                            const double *drow = Dr + (size_t)(d0 + id) * (size_t)nao + (size_t)a0;
                            for (int ia = 0; ia < da; ia++) {
                                double dval = fac * drow[ia];
                                if (dval == 0.0) continue;
                                size_t base_a = (size_t)ia * (size_t)db;
                                for (int ib = 0; ib < db; ib++) {
                                    double gval = Gpq[((base_a + (size_t)ib) * (size_t)dc + (size_t)ic) * (size_t)dd + (size_t)id];
                                    krow[ib] += dval * gval;
                                }
                            }
                        }
                    }
                } else if (kmode == 3) {
                    for (int ia = 0; ia < da; ia++) {
                        double *krow = Kw + (size_t)(a0 + ia) * (size_t)nao + (size_t)d0;
                        for (int ib = 0; ib < db; ib++) {
                            size_t off_ab = ((size_t)ia * (size_t)db + (size_t)ib) * (size_t)dc;
                            for (int ic = 0; ic < dc; ic++) {
                                double dval = fac * Dr[(size_t)(c0 + ic) * (size_t)nao + (size_t)(b0 + ib)];
                                if (dval == 0.0) continue;
                                const double *g = Gpq + (off_ab + (size_t)ic) * (size_t)dd;
                                for (int id = 0; id < dd; id++) krow[id] += dval * g[id];
                            }
                        }
                    }
                } else {
                    for (int ia = 0; ia < da; ia++) {
                        double *krow = Kw + (size_t)(a0 + ia) * (size_t)nao + (size_t)d0;
                        for (int ib = 0; ib < db; ib++) {
                            const double *drow = Dr + (size_t)(b0 + ib) * (size_t)nao + (size_t)c0;
                            size_t off_ab = ((size_t)ia * (size_t)db + (size_t)ib) * (size_t)dc;
                            for (int ic = 0; ic < dc; ic++) {
                                double dval = fac * drow[ic];
                                if (dval == 0.0) continue;
                                const double *g = Gpq + (off_ab + (size_t)ic) * (size_t)dd;
                                for (int id = 0; id < dd; id++) krow[id] += dval * g[id];
                            }
                        }
                    }
                }
            }
        }
    }
}

/* Compute shell-block max |D[0..3](A, B)| for Schwarz screening */
static void compute_dblock_max(const GintSymSpace *sp, const double *D, double *out) {
    int n_bsh = sp->n_bsh;
    int nao   = sp->nao;
    size_t nn = (size_t)nao * (size_t)nao;
    memset(out, 0, (size_t)n_bsh * (size_t)n_bsh * sizeof(double));
    if (!D) return;
    for (int A = 0; A < n_bsh; A++) {
        int a0 = sp->bsh_off[A], da = sp->bsh_dim[A];
        for (int B = 0; B < n_bsh; B++) {
            int b0 = sp->bsh_off[B], db = sp->bsh_dim[B];
            double mx = 0.0;
            for (int r = 0; r < 4; r++) {
                const double *Dr = D + (size_t)r * nn;
                for (int i = 0; i < da; i++) {
                    const double *row = Dr + (size_t)(a0 + i) * (size_t)nao + (size_t)b0;
                    for (int j = 0; j < db; j++) {
                        double v = fabs(row[j]);
                        if (v > mx) mx = v;
                    }
                }
            }
            out[(size_t)A * (size_t)n_bsh + (size_t)B] = mx;
        }
    }
}

static inline double max4_cross(const double *dm, int n_bsh, int P, int Q, int R, int S) {
    double m = dm[(size_t)P * (size_t)n_bsh + (size_t)R];
    double v;
    v = dm[(size_t)P * (size_t)n_bsh + (size_t)S]; if (v > m) m = v;
    v = dm[(size_t)Q * (size_t)n_bsh + (size_t)R]; if (v > m) m = v;
    v = dm[(size_t)Q * (size_t)n_bsh + (size_t)S]; if (v > m) m = v;
    v = dm[(size_t)R * (size_t)n_bsh + (size_t)P]; if (v > m) m = v;
    v = dm[(size_t)S * (size_t)n_bsh + (size_t)P]; if (v > m) m = v;
    v = dm[(size_t)R * (size_t)n_bsh + (size_t)Q]; if (v > m) m = v;
    v = dm[(size_t)S * (size_t)n_bsh + (size_t)Q]; if (v > m) m = v;
    return m;
}

int gint_sym_rjk_plan_run(const GintRJKPlan *plan, const GintRJKOpts *opts_in,
                          int part, int nparts,
                          const double *D_ll, const double *D_ss, const double *D_ls,
                          double *J_ll, double *J_ss,
                          double *K_ll, double *K_ss, double *K_ls,
                          GintSym2eStats *stats) {
    if (!plan) return -1;
    if (nparts < 1) nparts = 1;
    if (part < 0 || part >= nparts) return -1;

    GintRJKOpts opts = opts_in ? *opts_in : gint_rjk_opts_default();
    const GintContext  *ctx = plan->ctx;
    const GintSymSpace *sp  = plan->sp;
    int nao   = plan->nao;
    int n_bsh = plan->n_bsh;
    size_t nn = (size_t)nao * (size_t)nao;

    if (J_ll) memset(J_ll, 0, 4u * nn * sizeof(double));
    if (J_ss) memset(J_ss, 0, 4u * nn * sizeof(double));
    if (K_ll) memset(K_ll, 0, 4u * nn * sizeof(double));
    if (K_ss) memset(K_ss, 0, 4u * nn * sizeof(double));
    if (K_ls) memset(K_ls, 0, 4u * nn * sizeof(double));

    double inv_4c2 = 1.0 / (4.0 * opts.c_light * opts.c_light);
    double thresh  = (opts.thresh > 0.0) ? opts.thresh : 0.0;

    /* --- Step 1: Folded + Skeleton 5-component Unified Coulomb J --- */
    long q_eval_j = 0;
    if (opts.do_coulomb && (J_ll || J_ss)) {
        q_eval_j = build_unified_coulomb_j(plan, &opts, part, nparts, D_ll, D_ss, inv_4c2, J_ll, J_ss);
    }

    /* --- Step 2: 1-Call-Per-Representative Skeleton K (Coulomb + Gaunt + Breit) --- */
    long q_eval_k = 0;
    bool need_k_loop = (opts.do_coulomb || opts.do_gaunt || opts.do_gauge) && (K_ll || K_ss || K_ls);
    if (need_k_loop) {
        size_t max_blk = (size_t)plan->max_dim * (size_t)plan->max_dim *
                         (size_t)plan->max_dim * (size_t)plan->max_dim;

        double *dmax_ll = (double *)malloc((size_t)n_bsh * (size_t)n_bsh * sizeof(double));
        double *dmax_ss = (double *)malloc((size_t)n_bsh * (size_t)n_bsh * sizeof(double));
        double *dmax_ls = (double *)malloc((size_t)n_bsh * (size_t)n_bsh * sizeof(double));
        compute_dblock_max(sp, D_ll, dmax_ll);
        compute_dblock_max(sp, D_ss, dmax_ss);
        compute_dblock_max(sp, D_ls, dmax_ls);

        bool cap_llll = (opts.do_coulomb && K_ll && D_ll);
        bool cap_llss = (opts.do_coulomb && K_ls && D_ls);
        bool cap_ssss = (opts.do_coulomb && K_ss && D_ss && opts.do_ssss);
        bool cap_gb_lsls = (opts.do_gaunt || opts.do_gauge) && (K_ls && D_ls);
        bool cap_gb_lssl = (opts.do_gaunt || opts.do_gauge) && ((K_ll && D_ss) || (K_ss && D_ll));
        bool cap_gb      = cap_gb_lsls || cap_gb_lssl;

        /* Representative buffers (computed ONCE per representative!) */
        double *b_llll = cap_llll ? (double *)malloc( 1u * max_blk * sizeof(double)) : NULL;
        double *b_ssll = cap_llss ? (double *)malloc( 4u * max_blk * sizeof(double)) : NULL;
        double *b_llss = cap_llss ? (double *)malloc( 4u * max_blk * sizeof(double)) : NULL;
        double *b_ssss = cap_ssss ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;

        double *g_lsls = (cap_gb && opts.do_gaunt) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *g_lssl = (cap_gb && opts.do_gaunt) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *g_slls = (cap_gb && opts.do_gaunt) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *g_slsl = (cap_gb && opts.do_gaunt) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;

        double *r_lsls = (cap_gb && opts.do_gauge) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *r_lssl = (cap_gb && opts.do_gauge) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *r_slls = (cap_gb && opts.do_gauge) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *r_slsl = (cap_gb && opts.do_gauge) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;

        /* Combined Breit buffers (-Gaunt + 0.5*Gauge) for the 4 LS/SL combinations */
        double *c_gb[4] = { NULL, NULL, NULL, NULL }; /* 0:lsls, 1:lssl, 2:slls, 3:slsl */
        if (cap_gb) {
            for (int k = 0; k < 4; k++) c_gb[k] = (double *)malloc(16u * max_blk * sizeof(double));
        }

        /* Permuted scratch buffer (max 16 * max_blk) */
        double *pbuf = (double *)malloc(16u * max_blk * sizeof(double));
        GintRWork *work = gint_rwork_create(4 * plan->max_L + 4);

        for (long ri = part; ri < plan->n_reps; ri += nparts) {
            const GintRRep *rep = &plan->reps[ri];
            int P = rep->P, Q = rep->Q, R = rep->R, S = rep->S;
            double wt = (double)rep->w;

            const GintRPair *p1 = plan->pairs_tri[tri_idx(P, Q)];
            const GintRPair *p2 = plan->pairs_tri[tri_idx(R, S)];
            if (!p1 || !p2 || p1->npair == 0 || p2->npair == 0) continue;

            /* Per-component-group Schwarz screening (Item 3) */
            bool do_llll = cap_llll;
            bool do_llss = cap_llss;
            bool do_ssss = cap_ssss;
            bool do_gb_lsls = cap_gb_lsls;
            bool do_gb_lssl = cap_gb_lssl;

            if (thresh > 0.0) {
                double q1_ll = p1->schwarz_ll, q1_ss = p1->schwarz_ss_max;
                double q2_ll = p2->schwarz_ll, q2_ss = p2->schwarz_ss_max;
                double q1_g  = (p1->schwarz_gaunt_ls > p1->schwarz_gaunt_sl) ? p1->schwarz_gaunt_ls : p1->schwarz_gaunt_sl;
                double q2_g  = (p2->schwarz_gaunt_ls > p2->schwarz_gaunt_sl) ? p2->schwarz_gaunt_ls : p2->schwarz_gaunt_sl;

                double dm_ll = max4_cross(dmax_ll, n_bsh, P, Q, R, S);
                double dm_ss = max4_cross(dmax_ss, n_bsh, P, Q, R, S);
                double dm_ls = max4_cross(dmax_ls, n_bsh, P, Q, R, S);

                /* Safety factor 4.0 accounts for summing over 4 quaternion components */
                if (do_llll && 4.0 * wt * q1_ll * q2_ll * dm_ll < thresh) do_llll = false;
                if (do_llss) {
                    double q_mx = (q1_ll * q2_ss > q1_ss * q2_ll) ? (q1_ll * q2_ss) : (q1_ss * q2_ll);
                    if (4.0 * wt * inv_4c2 * q_mx * dm_ls < thresh) do_llss = false;
                }
                if (do_ssss && 16.0 * wt * inv_4c2 * inv_4c2 * q1_ss * q2_ss * dm_ss < thresh) do_ssss = false;
                if (do_gb_lsls && 16.0 * wt * inv_4c2 * q1_g * q2_g * dm_ls < thresh) do_gb_lsls = false;
                if (do_gb_lssl) {
                    double dm_max = (dm_ss > dm_ll) ? dm_ss : dm_ll;
                    if (16.0 * wt * inv_4c2 * q1_g * q2_g * dm_max < thresh) do_gb_lssl = false;
                }
            }

            bool do_gb = do_gb_lsls || do_gb_lssl;
            if (!do_llll && !do_llss && !do_ssss && !do_gb) continue;
            q_eval_k++;

            /* Evaluate gint_r2e_quartet_ex ONCE for representative (P, Q | R, S)! */
            gint_r2e_quartet_ex(ctx, p1, p2, work,
                                do_llll ? b_llll : NULL,
                                do_llss ? b_ssll : NULL,
                                do_llss ? b_llss : NULL,
                                do_ssss ? b_ssss : NULL,
                                (do_gb && opts.do_gaunt) ? g_lsls : NULL,
                                (do_gb && opts.do_gaunt) ? g_lssl : NULL,
                                (do_gb && opts.do_gaunt) ? g_slls : NULL,
                                (do_gb && opts.do_gaunt) ? g_slsl : NULL,
                                (do_gb && opts.do_gauge) ? r_lsls : NULL,
                                (do_gb && opts.do_gauge) ? r_lssl : NULL,
                                (do_gb && opts.do_gauge) ? r_slls : NULL,
                                (do_gb && opts.do_gauge) ? r_slsl : NULL);

            int dP = sp->bsh_dim[P], dQ = sp->bsh_dim[Q];
            int dR = sp->bsh_dim[R], dS = sp->bsh_dim[S];
            size_t ntot = (size_t)dP * (size_t)dQ * (size_t)dR * (size_t)dS;

            /* Combine Gaunt (-1) + Breit gauge (+1/2) ONCE for all 4 LS/SL blocks */
            if (do_gb) {
                size_t n16 = 16u * ntot;
                double *gs[4] = { g_lsls, g_lssl, g_slls, g_slsl };
                double *rs[4] = { r_lsls, r_lssl, r_slls, r_slsl };
                for (int k = 0; k < 4; k++) {
                    double *dst = c_gb[k];
                    const double *gk = opts.do_gaunt ? gs[k] : NULL;
                    const double *rk = opts.do_gauge ? rs[k] : NULL;
                    for (size_t i = 0; i < n16; i++) {
                        double v = 0.0;
                        if (gk) v -= gk[i];
                        if (rk) v += 0.5 * rk[i];
                        dst[i] = v;
                    }
                }
            }

            /* Expand all unique W4 permutations via index permutation + z_p signs (NO re-eval!) */
            int blk[4] = { P, Q, R, S };
            for (int wi = 0; wi < 8; wi++) {
                const int *perm = W4_RJK[wi];
                int nb[4] = { blk[perm[0]], blk[perm[1]], blk[perm[2]], blk[perm[3]] };
                int dup = 0;
                for (int prev = 0; prev < wi; prev++) {
                    const int *pp = W4_RJK[prev];
                    if (blk[pp[0]] == nb[0] && blk[pp[1]] == nb[1] &&
                        blk[pp[2]] == nb[2] && blk[pp[3]] == nb[3]) { dup = 1; break; }
                }
                if (dup) continue;

                int a0 = sp->bsh_off[nb[0]], da = sp->bsh_dim[nb[0]];
                int b0 = sp->bsh_off[nb[1]], db = sp->bsh_dim[nb[1]];
                int c0 = sp->bsh_off[nb[2]], dc = sp->bsh_dim[nb[2]];
                int d0 = sp->bsh_off[nb[3]], dd = sp->bsh_dim[nb[3]];

                int sp_flag = (wi >= 4);
                int s1_flag = (wi & 1);
                int s2_flag = ((wi >> 1) & 1);

                /* 1. Coulomb (LL|LL) -> K_ll */
                if (do_llll) {
                    permute_4d_scalar(wi, dP, dQ, dR, dS, 1.0, b_llll, pbuf);
                    accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                  1, 1, wt, 0, pbuf, D_ll, K_ll);
                }

                /* 2. Coulomb (LL|SS_q) -> K_ls */
                if (do_llss) {
                    const double *src_base = sp_flag ? b_ssll : b_llss;
                    for (int q = 0; q < 4; q++) {
                        double sgn = s2_flag ? Z_QUAT[q] : 1.0;
                        permute_4d_scalar(wi, dP, dQ, dR, dS, sgn,
                                          src_base + (size_t)q * ntot,
                                          pbuf + (size_t)q * ntot);
                    }
                    accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                  1, 4, wt * inv_4c2, 0, pbuf, D_ls, K_ls);
                }

                /* 3. Coulomb (SS_p|SS_q) -> K_ss */
                if (do_ssss) {
                    for (int p = 0; p < 4; p++) {
                        double sp_z = s1_flag ? Z_QUAT[p] : 1.0;
                        for (int q = 0; q < 4; q++) {
                            double sq_z = s2_flag ? Z_QUAT[q] : 1.0;
                            int src_pq = sp_flag ? (q * 4 + p) : (p * 4 + q);
                            permute_4d_scalar(wi, dP, dQ, dR, dS, sp_z * sq_z,
                                              b_ssss + (size_t)src_pq * ntot,
                                              pbuf + (size_t)(p * 4 + q) * ntot);
                        }
                    }
                    accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                  4, 4, wt * inv_4c2 * inv_4c2, 0, pbuf, D_ss, K_ss);
                }

                /* 4. Gaunt / Breit (LS|SL) -> K_ll and K_ss */
                if (do_gb_lssl) {
                    /* Select source block among {0:lsls, 1:lssl, 2:slls, 3:slsl} (no sign!) */
                    int src_kind;
                    if (!sp_flag) {
                        /* bra=(P/Q, Q/P) needs LS -> s1 ? SL : LS; ket=(R/S, S/R) needs SL -> s2 ? LS : SL */
                        src_kind = (s1_flag ? 2 : 0) + (s2_flag ? 0 : 1);
                    } else {
                        /* swap pairs: (LS|SL)(R/S|P/Q) = (SL|LS)(P/Q|R/S) with p<->q
                         * orig bra (P/Q) needs SL -> s2 ? LS : SL; orig ket (R/S) needs LS -> s1 ? SL : LS */
                        src_kind = (s2_flag ? 0 : 2) + (s1_flag ? 1 : 0);
                    }
                    const double *src_blk = c_gb[src_kind];
                    for (int p = 0; p < 4; p++) {
                        for (int q = 0; q < 4; q++) {
                            int src_pq = sp_flag ? (q * 4 + p) : (p * 4 + q);
                            permute_4d_scalar(wi, dP, dQ, dR, dS, 1.0,
                                              src_blk + (size_t)src_pq * ntot,
                                              pbuf + (size_t)(p * 4 + q) * ntot);
                        }
                    }
                    if (K_ll && D_ss) {
                        accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                      4, 4, wt * inv_4c2, 1, pbuf, D_ss, K_ll);
                    }
                    if (K_ss && D_ll) {
                        accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                      4, 4, wt * inv_4c2, 2, pbuf, D_ll, K_ss);
                    }
                }

                /* 5. Gaunt / Breit (LS|LS) -> K_ls */
                if (do_gb_lsls) {
                    int src_kind;
                    if (!sp_flag) {
                        src_kind = (s1_flag ? 2 : 0) + (s2_flag ? 1 : 0);
                    } else {
                        src_kind = (s2_flag ? 2 : 0) + (s1_flag ? 1 : 0);
                    }
                    const double *src_blk = c_gb[src_kind];
                    for (int p = 0; p < 4; p++) {
                        for (int q = 0; q < 4; q++) {
                            int src_pq = sp_flag ? (q * 4 + p) : (p * 4 + q);
                            permute_4d_scalar(wi, dP, dQ, dR, dS, 1.0,
                                              src_blk + (size_t)src_pq * ntot,
                                              pbuf + (size_t)(p * 4 + q) * ntot);
                        }
                    }
                    accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                  4, 4, wt * inv_4c2, 3, pbuf, D_ls, K_ls);
                }
            }
        }

        gint_rwork_destroy(work);
        free(pbuf);
        for (int k = 0; k < 4; k++) free(c_gb[k]);
        free(r_slsl); free(r_slls); free(r_lssl); free(r_lsls);
        free(g_slsl); free(g_slls); free(g_lssl); free(g_lsls);
        free(b_ssss); free(b_llss); free(b_ssll); free(b_llll);
        free(dmax_ls); free(dmax_ss); free(dmax_ll);
    }

    /* --- Step 3: Point-group quaternion averaging (SE 36.5: A(g) = 1 (+) det(R)*R) --- */
    if (opts.do_symmetrize && sp->nops > 1 && nparts == 1) {
        if (J_ll) gint_sym_symmetrize_quat(sp, J_ll);
        if (J_ss) gint_sym_symmetrize_quat(sp, J_ss);
        if (K_ll) gint_sym_symmetrize_quat(sp, K_ll);
        if (K_ss) gint_sym_symmetrize_quat(sp, K_ss);
        if (K_ls) gint_sym_symmetrize_quat(sp, K_ls);
    }

    if (stats) {
        stats->n_quartets_w    = plan->n_quartets_w;
        stats->n_quartets_eval = (q_eval_k > 0) ? q_eval_k : q_eval_j;
        stats->res_local       = 0.0;
    }

    return 0;
}

int gint_sym_rjk(const GintContext *ctx, const GintMol *mol,
                 const GintSymSpace *sp, const GintRJKOpts *opts_in,
                 const double *D_ll, const double *D_ss, const double *D_ls,
                 double *J_ll, double *J_ss,
                 double *K_ll, double *K_ss, double *K_ls,
                 GintSym2eStats *stats) {
    if (!ctx || !mol || !sp) return -1;
    GintRJKOpts opts = opts_in ? *opts_in : gint_rjk_opts_default();

    unsigned int kinds = GINT_R_LL | GINT_R_SS;
    if (opts.do_gaunt || opts.do_gauge) kinds |= (GINT_R_LS | GINT_R_SL);

    GintRJKPlan *plan = gint_rjk_plan_create(ctx, mol, sp, kinds, opts.use_skeleton);
    if (!plan) return -1;

    int rc = gint_sym_rjk_plan_run(plan, &opts, 0, 1,
                                   D_ll, D_ss, D_ls,
                                   J_ll, J_ss, K_ll, K_ss, K_ls, stats);
    gint_rjk_plan_destroy(plan);
    return rc;
}

/* ============================================================================
 * 3. Orbit-Representative Visitor for hexpr-spinor X^kappa (Stage 5 + Sec 6.3)
 * ============================================================================ */
int gint_sym_r2e_visit(const GintContext *ctx, const GintMol *mol,
                       const GintSymSpace *sp, unsigned int kinds,
                       bool do_gauge, bool use_skeleton,
                       GintRVisitFn fn, void *user,
                       GintSym2eStats *stats) {
    if (!ctx || !mol || !sp || !fn) return -1;

    GintRJKPlan *plan = gint_rjk_plan_create(ctx, mol, sp, kinds, use_skeleton);
    if (!plan) return -1;

    size_t max_blk = (size_t)plan->max_dim * (size_t)plan->max_dim *
                     (size_t)plan->max_dim * (size_t)plan->max_dim;

    bool want_ll = (kinds & GINT_R_LL) != 0u;
    bool want_ss = (kinds & GINT_R_SS) != 0u;
    bool want_ls = (kinds & GINT_R_LS) != 0u;
    bool want_sl = (kinds & GINT_R_SL) != 0u;

    double *b_llll  = want_ll ? (double *)malloc( 1u * max_blk * sizeof(double)) : NULL;
    double *b_ssll  = (want_ss && want_ll) ? (double *)malloc( 4u * max_blk * sizeof(double)) : NULL;
    double *b_llss  = (want_ll && want_ss) ? (double *)malloc( 4u * max_blk * sizeof(double)) : NULL;
    double *b_ssss  = want_ss ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
    double *b_glsls = want_ls ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
    double *b_glssl = (want_ls && want_sl) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
    double *b_blsls = (do_gauge && want_ls) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
    double *b_blssl = (do_gauge && want_ls && want_sl) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;

    GintRWork *work = gint_rwork_create(4 * plan->max_L + 4);
    long q_eval = 0;
    int rc = 0;

    for (long ri = 0; ri < plan->n_reps && rc == 0; ri++) {
        const GintRRep *rep = &plan->reps[ri];
        int P = rep->P, Q = rep->Q, R = rep->R, S = rep->S;
        const GintRPair *p1 = plan->pairs_tri[tri_idx(P, Q)];
        const GintRPair *p2 = plan->pairs_tri[tri_idx(R, S)];
        q_eval++;

        gint_r2e_quartet(ctx, p1, p2, work,
                         b_llll, b_ssll, b_llss, b_ssss,
                         b_glsls, b_glssl, b_blsls, b_blssl);

        int Q0[4] = { P, Q, R, S };
        GintRBlock blk;
        blk.dim[0]     = sp->bsh_dim[P];
        blk.dim[1]     = sp->bsh_dim[Q];
        blk.dim[2]     = sp->bsh_dim[R];
        blk.dim[3]     = sp->bsh_dim[S];
        blk.llll       = b_llll;
        blk.ssll       = b_ssll;
        blk.llss       = b_llss;
        blk.ssss       = b_ssss;
        blk.gaunt_lsls = b_glsls;
        blk.gaunt_lssl = b_glssl;
        blk.gauge_lsls = b_blsls;
        blk.gauge_lssl = b_blssl;

        double q1_g = (p1->schwarz_gaunt_ls > p1->schwarz_gaunt_sl) ? p1->schwarz_gaunt_ls : p1->schwarz_gaunt_sl;
        double q2_g = (p2->schwarz_gaunt_ls > p2->schwarz_gaunt_sl) ? p2->schwarz_gaunt_ls : p2->schwarz_gaunt_sl;
        blk.schwarz_llll  = p1->schwarz_ll * p2->schwarz_ll;
        blk.schwarz_ssll  = p1->schwarz_ss_max * p2->schwarz_ll;
        blk.schwarz_llss  = p1->schwarz_ll * p2->schwarz_ss_max;
        blk.schwarz_ssss  = p1->schwarz_ss_max * p2->schwarz_ss_max;
        blk.schwarz_gaunt = q1_g * q2_g;

        rc = fn(user, Q0, (double)rep->w, &blk);
    }

    if (stats) {
        stats->n_quartets_w    = plan->n_quartets_w;
        stats->n_quartets_eval = q_eval;
        stats->res_local       = 0.0;
    }

    gint_rwork_destroy(work);
    free(b_blssl); free(b_blsls);
    free(b_glssl); free(b_glsls);
    free(b_ssss);  free(b_llss); free(b_ssll); free(b_llll);
    gint_rjk_plan_destroy(plan);
    return rc;
}
