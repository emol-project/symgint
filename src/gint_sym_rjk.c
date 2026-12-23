/*
 * ============================================================================
 * gint_sym_rjk.c  --  Stage 3 & 5 of unified 4-component relativistic engine:
 *                     Unified 5-component Coulomb J-engine, skeleton 4c K,
 *                     point-group axial/polar averaging (SE 36.5), and
 *                     orbit-representative visitor gint_sym_r2e_visit
 * ============================================================================
 * Real quaternion convention: M = M_0 * I + i * sum_{k=1}^3 M_k * sigma_k
 *   Basis units e_0 = I, e_k = i * sigma_k satisfy:
 *     e_0 e_b = e_b,  e_a e_0 = e_a,  e_a e_b = -delta_{ab} e_0 - eps_{abc} e_c
 *   Spin trace: tr(e_q e_r) = 2 * z_q * delta_{qr},  z = (+1, -1, -1, -1).
 *   Coulomb J:
 *     J^X_p(mu, nu) = 2 * sum_{Y in {L,S}} sum_{lam, sig} sum_q z_q
 *                     (Omega^X_p(mu, nu) | Omega^Y_q(lam, sig)) D^YY_q(sig, lam)
 *   Coulomb K:
 *     K^XY_w(mu, nu) = sum_{lam, sig} sum_{p, r, q}
 *                      (Omega^X_p(mu, lam) | Omega^Y_q(sig, nu)) D^XY_r(lam, sig)
 *                      * [e_p e_r e_q]_w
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

/* Build all shell pairs pairs[P * n_bsh + Q] in LeanFS spherical basis of sp */
static GintRPair **build_all_rpairs(const GintContext *ctx, const GintMol *mol,
                                    const GintSymSpace *sp, unsigned int kinds,
                                    bool need_schwarz) {
    int n_bsh = sp->n_bsh;
    GintRPair **pairs = (GintRPair **)calloc((size_t)n_bsh * (size_t)n_bsh, sizeof(GintRPair *));
    if (!pairs) return NULL;
    for (int P = 0; P < n_bsh; P++) {
        const GintAngTransform *Ti = gint_get_c2s(ctx, mol->shells[P].l, GINT_SPH_LEANFS);
        for (int Q = 0; Q < n_bsh; Q++) {
            const GintAngTransform *Tj = gint_get_c2s(ctx, mol->shells[Q].l, GINT_SPH_LEANFS);
            GintRPair *pr = gint_rpair_create(ctx, mol, P, Q, kinds, Ti, Tj);
            if (need_schwarz && pr) gint_rpair_compute_schwarz(ctx, pr);
            pairs[P * n_bsh + Q] = pr;
        }
    }
    return pairs;
}

static void free_all_rpairs(GintRPair **pairs, int n_bsh) {
    if (!pairs) return;
    for (int i = 0; i < n_bsh * n_bsh; i++) gint_rpair_destroy(pairs[i]);
    free(pairs);
}

/* ============================================================================
 * 1. Unified 5-Component Coulomb J-Engine (Section 3.3)
 * ============================================================================
 * Contracts D_ll[0] (1 comp) and D_ss[0..3] (4 comps) into ONE Hermite density
 * vector rho[iq, tuv] per primitive ket pair, then contracts each bra pair
 * against R_c * rho -> J_ll[0] and J_ss[0..3] in O(N_sh^2) pair work!
 */
static void build_unified_coulomb_j(const GintContext *ctx, const GintSymSpace *sp,
                                    GintRPair *const *pairs,
                                    const double *D_ll, const double *D_ss,
                                    double inv_4c2, bool do_ssss,
                                    double *J_ll, double *J_ss) {
    int nao   = sp->nao;
    int n_bsh = sp->n_bsh;
    size_t nn = (size_t)nao * (size_t)nao;

    /* Precompute Hermite density rho_pair[R*n_bsh + S] of length npair * ntuv_ss */
    int max_L = 0;
    for (int P = 0; P < n_bsh; P++) {
        for (int Q = 0; Q < n_bsh; Q++) {
            const GintRPair *pr = pairs[P * n_bsh + Q];
            if (pr && pr->L_ss > max_L) max_L = pr->L_ss;
        }
    }
    GintRWork *work = gint_rwork_create(2 * max_L);
    GintTUV *tuv_all = (GintTUV *)malloc((size_t)gint_rtuv_count(max_L) * sizeof(GintTUV));

    double **rho_ll = (double **)calloc((size_t)n_bsh * (size_t)n_bsh, sizeof(double *));
    double **rho_tot = (double **)calloc((size_t)n_bsh * (size_t)n_bsh, sizeof(double *));

    static const double z_q[4] = { 1.0, -1.0, -1.0, -1.0 };

    for (int R = 0; R < n_bsh; R++) {
        int r0 = sp->bsh_off[R], dr = sp->bsh_dim[R];
        for (int S = 0; S < n_bsh; S++) {
            int s0 = sp->bsh_off[S], ds = sp->bsh_dim[S];
            const GintRPair *pr = pairs[R * n_bsh + S];
            if (!pr || pr->npair == 0) continue;

            int nt_ll = pr->ntuv_ll;
            int nt_ss = pr->ntuv_ss;
            GintTUV *tuv_ll = (GintTUV *)malloc((size_t)nt_ll * sizeof(GintTUV));
            GintTUV *tuv_ss = (GintTUV *)malloc((size_t)nt_ss * sizeof(GintTUV));
            gint_rtuv_fill(pr->L_ll, tuv_ll);
            gint_rtuv_fill(pr->L_ss, tuv_ss);

            /* Map each tuv_ll index -> corresponding index in tuv_ss */
            int *ll_to_ss = (int *)malloc((size_t)nt_ll * sizeof(int));
            for (int a = 0; a < nt_ll; a++) {
                int idx_s = 0;
                for (int b = 0; b < nt_ss; b++) {
                    if (tuv_ss[b].t == tuv_ll[a].t &&
                        tuv_ss[b].u == tuv_ll[a].u &&
                        tuv_ss[b].v == tuv_ll[a].v) { idx_s = b; break; }
                }
                ll_to_ss[a] = idx_s;
            }

            double *r_ll  = (double *)calloc((size_t)pr->npair * (size_t)nt_ll, sizeof(double));
            double *r_tot = (double *)calloc((size_t)pr->npair * (size_t)nt_ss, sizeof(double));
            size_t n2 = (size_t)dr * (size_t)ds;

            for (int iq = 0; iq < pr->npair; iq++) {
                double k2 = pr->K[iq];
                double *dst_ll  = r_ll  + (size_t)iq * (size_t)nt_ll;
                double *dst_tot = r_tot + (size_t)iq * (size_t)nt_ss;

                if (D_ll && (pr->kinds & GINT_R_LL)) {
                    const double *Ell = pr->E_ll + (size_t)iq * n2 * (size_t)nt_ll;
                    for (int k = 0; k < dr; k++) {
                        for (int l = 0; l < ds; l++) {
                            /* D^LL_0(sig, lam) = D_ll[(s0+l)*nao + (r0+k)] */
                            double dval = k2 * D_ll[(size_t)(s0 + l) * (size_t)nao + (size_t)(r0 + k)];
                            if (dval == 0.0) continue;
                            const double *e = Ell + ((size_t)k * (size_t)ds + (size_t)l) * (size_t)nt_ll;
                            for (int t = 0; t < nt_ll; t++) {
                                double c = dval * e[t];
                                dst_ll[t]            += c;
                                dst_tot[ll_to_ss[t]] += c;
                            }
                        }
                    }
                }

                if (D_ss && (pr->kinds & GINT_R_SS)) {
                    for (int q = 0; q < 4; q++) {
                        const double *Ess = pr->E_ss + ((size_t)iq * 4u + (size_t)q) * n2 * (size_t)nt_ss;
                        double scale_q = k2 * inv_4c2 * z_q[q];
                        const double *Dq = D_ss + (size_t)q * nn;
                        for (int k = 0; k < dr; k++) {
                            for (int l = 0; l < ds; l++) {
                                /* D^SS_q(sig, lam) = Dq[(s0+l)*nao + (r0+k)] */
                                double dval = scale_q * Dq[(size_t)(s0 + l) * (size_t)nao + (size_t)(r0 + k)];
                                if (dval == 0.0) continue;
                                const double *e = Ess + ((size_t)k * (size_t)ds + (size_t)l) * (size_t)nt_ss;
                                for (int t = 0; t < nt_ss; t++) dst_tot[t] += dval * e[t];
                            }
                        }
                    }
                }
            }

            rho_ll[R * n_bsh + S]  = r_ll;
            rho_tot[R * n_bsh + S] = r_tot;
            free(ll_to_ss);
            free(tuv_ss);
            free(tuv_ll);
        }
    }

    int max_nt = gint_rtuv_count(max_L);
    double *v_ll = (double *)malloc((size_t)max_nt * sizeof(double));
    double *v_ss = (double *)malloc((size_t)max_nt * sizeof(double));

    for (int P = 0; P < n_bsh; P++) {
        int p0 = sp->bsh_off[P], dp = sp->bsh_dim[P];
        for (int Q = 0; Q < n_bsh; Q++) {
            int q0 = sp->bsh_off[Q], dq = sp->bsh_dim[Q];
            const GintRPair *pab = pairs[P * n_bsh + Q];
            if (!pab || pab->npair == 0) continue;

            int nt1_ll = pab->ntuv_ll;
            int nt1_ss = pab->ntuv_ss;
            GintTUV *tuv1_ll = (GintTUV *)malloc((size_t)nt1_ll * sizeof(GintTUV));
            GintTUV *tuv1_ss = (GintTUV *)malloc((size_t)nt1_ss * sizeof(GintTUV));
            gint_rtuv_fill(pab->L_ll, tuv1_ll);
            gint_rtuv_fill(pab->L_ss, tuv1_ss);

            size_t n1 = (size_t)dp * (size_t)dq;

            for (int ip = 0; ip < pab->npair; ip++) {
                memset(v_ll, 0, (size_t)nt1_ll * sizeof(double));
                memset(v_ss, 0, (size_t)nt1_ss * sizeof(double));
                double k1 = pab->K[ip];

                for (int R = 0; R < n_bsh; R++) {
                    for (int S = 0; S < n_bsh; S++) {
                        const GintRPair *pcd = pairs[R * n_bsh + S];
                        if (!pcd || pcd->npair == 0) continue;

                        int m_coul = pab->L_ss + pcd->L_ss;
                        int mc1 = m_coul + 1;
                        int nt2_ll = pcd->ntuv_ll;
                        int nt2_ss = pcd->ntuv_ss;
                        GintTUV *tuv2_ll = (GintTUV *)malloc((size_t)nt2_ll * sizeof(GintTUV));
                        GintTUV *tuv2_ss = (GintTUV *)malloc((size_t)nt2_ss * sizeof(GintTUV));
                        gint_rtuv_fill(pcd->L_ll, tuv2_ll);
                        gint_rtuv_fill(pcd->L_ss, tuv2_ss);

                        const double *r_ll_all  = rho_ll[R * n_bsh + S];
                        const double *r_tot_all = rho_tot[R * n_bsh + S];

                        for (int iq = 0; iq < pcd->npair; iq++) {
                            gint_rkernel_build(ctx, work, GINT_2E_COULOMB, m_coul,
                                               pab->gamma[ip], &pab->P[ip * 3],
                                               pcd->gamma[iq], &pcd->P[iq * 3], work->R_c);

                            const double *r_tot = r_tot_all + (size_t)iq * (size_t)nt2_ss;
                            const double *r_ll  = r_ll_all  + (size_t)iq * (size_t)nt2_ll;

                            /* J_ll contracts against rho_tot (LL + SS) */
                            if (J_ll) {
                                for (int a = 0; a < nt1_ll; a++) {
                                    int t1 = tuv1_ll[a].t, u1 = tuv1_ll[a].u, v1 = tuv1_ll[a].v;
                                    double sum = 0.0;
                                    for (int b = 0; b < nt2_ss; b++) {
                                        double rb = r_tot[b];
                                        if (rb == 0.0) continue;
                                        double sgn = ((tuv2_ss[b].t + tuv2_ss[b].u + tuv2_ss[b].v) & 1) ? -1.0 : 1.0;
                                        int tx = t1 + tuv2_ss[b].t;
                                        int ty = u1 + tuv2_ss[b].u;
                                        int tz = v1 + tuv2_ss[b].v;
                                        sum += sgn * rb * work->R_c[((size_t)tx * (size_t)mc1 + (size_t)ty) * (size_t)mc1 + (size_t)tz];
                                    }
                                    v_ll[a] += k1 * sum;
                                }
                            }

                            /* J_ss contracts against rho_tot (if do_ssss) else rho_ll only */
                            if (J_ss) {
                                const GintTUV *tuv2 = do_ssss ? tuv2_ss : tuv2_ll;
                                const double  *rho2 = do_ssss ? r_tot   : r_ll;
                                int nt2 = do_ssss ? nt2_ss : nt2_ll;
                                for (int a = 0; a < nt1_ss; a++) {
                                    int t1 = tuv1_ss[a].t, u1 = tuv1_ss[a].u, v1 = tuv1_ss[a].v;
                                    double sum = 0.0;
                                    for (int b = 0; b < nt2; b++) {
                                        double rb = rho2[b];
                                        if (rb == 0.0) continue;
                                        double sgn = ((tuv2[b].t + tuv2[b].u + tuv2[b].v) & 1) ? -1.0 : 1.0;
                                        int tx = t1 + tuv2[b].t;
                                        int ty = u1 + tuv2[b].u;
                                        int tz = v1 + tuv2[b].v;
                                        sum += sgn * rb * work->R_c[((size_t)tx * (size_t)mc1 + (size_t)ty) * (size_t)mc1 + (size_t)tz];
                                    }
                                    v_ss[a] += k1 * sum;
                                }
                            }
                        }

                        free(tuv2_ss);
                        free(tuv2_ll);
                    }
                }

                /* Post-contract v_ll -> J_ll[0], v_ss -> J_ss[0..3] (factor 2 from spin trace!) */
                if (J_ll && (pab->kinds & GINT_R_LL)) {
                    const double *Ell = pab->E_ll + (size_t)ip * n1 * (size_t)nt1_ll;
                    for (int i = 0; i < dp; i++) {
                        for (int j = 0; j < dq; j++) {
                            const double *e = Ell + ((size_t)i * (size_t)dq + (size_t)j) * (size_t)nt1_ll;
                            double sum = 0.0;
                            for (int a = 0; a < nt1_ll; a++) sum += e[a] * v_ll[a];
                            J_ll[(size_t)(p0 + i) * (size_t)nao + (size_t)(q0 + j)] += 2.0 * sum;
                        }
                    }
                }
                if (J_ss && (pab->kinds & GINT_R_SS)) {
                    for (int p = 0; p < 4; p++) {
                        const double *Ess = pab->E_ss + ((size_t)ip * 4u + (size_t)p) * n1 * (size_t)nt1_ss;
                        double *Jp = J_ss + (size_t)p * nn;
                        for (int i = 0; i < dp; i++) {
                            for (int j = 0; j < dq; j++) {
                                const double *e = Ess + ((size_t)i * (size_t)dq + (size_t)j) * (size_t)nt1_ss;
                                double sum = 0.0;
                                for (int a = 0; a < nt1_ss; a++) sum += e[a] * v_ss[a];
                                Jp[(size_t)(p0 + i) * (size_t)nao + (size_t)(q0 + j)] += 2.0 * inv_4c2 * sum;
                            }
                        }
                    }
                }
            }

            free(tuv1_ss);
            free(tuv1_ll);
        }
    }

    free(v_ss);
    free(v_ll);
    for (int i = 0; i < n_bsh * n_bsh; i++) { free(rho_ll[i]); free(rho_tot[i]); }
    free(rho_tot);
    free(rho_ll);
    free(tuv_all);
    gint_rwork_destroy(work);
}

/* ============================================================================
 * 2. Skeleton 4-Component Coulomb K Builder + Group Averaging
 * ============================================================================ */

/* Accumulate K contribution from one ordered shell quartet (A, B, C, D):
 *   K^XY_w(mu, nu) += sum_{lam, sig} sum_{p, r, q}
 *                     scale * zq_fac[q] * blk[p*nq+q][ia, ib, ic, id] * D_r(lam, sig) * [e_p e_r e_q]_w
 * Modes:
 *   kmode == 0 : standard (mu in A, lam in B, sig in C, nu in D), D(B, C), e_p e_r e_q, phase = 1
 *   kmode == 1 : Gaunt/Breit K_ll from (LS|SL)(A,B|C,D): phase = +z_q, D_ss(B, C), e_p e_r e_q
 *   kmode == 2 : Gaunt/Breit K_ss from (LS|SL)(A,B|C,D) as (SL|LS)(C,D|A,B):
 *                mu in C, lam in D, sig in A, nu in B, phase = +z_q, D_ll(D, A), e_q e_r e_p
 *   kmode == 3 : Gaunt/Breit K_ls from (LS|LS)(A,B|C,D):
 *                phase = -1, D_sl(B, C) = z_r * D_ls(C, B), e_p e_r e_q */
static void accum_k_block(int nao,
                          int a0, int da, int b0, int db,
                          int c0, int dc, int d0, int dd,
                          int np, int nq, double scale, int kmode,
                          const double *blk, const double *D_xy, double *K_xy) {
    if (!blk || !D_xy || !K_xy) return;
    static const double ZQ[4] = { 1.0, -1.0, -1.0, -1.0 };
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
                if (kmode == 1 || kmode == 2) fac *= ZQ[q];
                else if (kmode == 3)          fac *= -ZQ[r];

                const double *Dr = D_xy + (size_t)r * nn;
                double       *Kw = K_xy + (size_t)w * nn;

                if (kmode == 2) {
                    /* K_ss(C, B) += fac * Gpq[ia, ib, ic, id] * D_ll(D, A) */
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
                    /* K_ls(A, D) += fac * Gpq[ia, ib, ic, id] * D_ls(C, B) */
                    for (int ia = 0; ia < da; ia++) {
                        double *krow = Kw + (size_t)(a0 + ia) * (size_t)nao + (size_t)d0;
                        for (int ib = 0; ib < db; ib++) {
                            size_t off_ab = ((size_t)ia * (size_t)db + (size_t)ib) * (size_t)dc;
                            for (int ic = 0; ic < dc; ic++) {
                                double dval = fac * Dr[(size_t)(c0 + ic) * (size_t)nao + (size_t)(b0 + ib)];
                                if (dval == 0.0) continue;
                                const double *g = Gpq + (off_ab + (size_t)ic) * (size_t)dd;
                                for (int id = 0; id < dd; id++) {
                                    krow[id] += dval * g[id];
                                }
                            }
                        }
                    }
                } else {
                    /* kmode == 0 or 1: K(A, D) += fac * Gpq[ia, ib, ic, id] * D(B, C) */
                    for (int ia = 0; ia < da; ia++) {
                        double *krow = Kw + (size_t)(a0 + ia) * (size_t)nao + (size_t)d0;
                        for (int ib = 0; ib < db; ib++) {
                            const double *drow = Dr + (size_t)(b0 + ib) * (size_t)nao + (size_t)c0;
                            size_t off_ab = ((size_t)ia * (size_t)db + (size_t)ib) * (size_t)dc;
                            for (int ic = 0; ic < dc; ic++) {
                                double dval = fac * drow[ic];
                                if (dval == 0.0) continue;
                                const double *g = Gpq + (off_ab + (size_t)ic) * (size_t)dd;
                                for (int id = 0; id < dd; id++) {
                                    krow[id] += dval * g[id];
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

int gint_sym_rjk(const GintContext *ctx, const GintMol *mol,
                 const GintSymSpace *sp, const GintRJKOpts *opts_in,
                 const double *D_ll, const double *D_ss, const double *D_ls,
                 double *J_ll, double *J_ss,
                 double *K_ll, double *K_ss, double *K_ls,
                 GintSym2eStats *stats) {
    if (!ctx || !mol || !sp) return -1;
    GintRJKOpts opts = opts_in ? *opts_in : gint_rjk_opts_default();

    int nao   = sp->nao;
    int n_bsh = sp->n_bsh;
    size_t nn = (size_t)nao * (size_t)nao;

    if (J_ll) memset(J_ll, 0, 4u * nn * sizeof(double));
    if (J_ss) memset(J_ss, 0, 4u * nn * sizeof(double));
    if (K_ll) memset(K_ll, 0, 4u * nn * sizeof(double));
    if (K_ss) memset(K_ss, 0, 4u * nn * sizeof(double));
    if (K_ls) memset(K_ls, 0, 4u * nn * sizeof(double));

    unsigned int kinds = GINT_R_LL | GINT_R_SS;
    if (opts.do_gaunt || opts.do_gauge) kinds |= (GINT_R_LS | GINT_R_SL);

    GintRPair **pairs = build_all_rpairs(ctx, mol, sp, kinds, true);
    if (!pairs) return -1;

    double inv_4c2 = 1.0 / (4.0 * opts.c_light * opts.c_light);

    /* --- Step 1: Unified 5-component Coulomb J --- */
    if (opts.do_coulomb && (J_ll || J_ss)) {
        build_unified_coulomb_j(ctx, sp, pairs, D_ll, D_ss, inv_4c2, opts.do_ssss, J_ll, J_ss);
    }

    /* --- Step 2: Skeleton Coulomb (+ Gaunt / Breit) K over point-group orbit representatives --- */
    long q_all = 0, q_eval = 0;
    bool need_k_loop = (opts.do_coulomb || opts.do_gaunt || opts.do_gauge) && (K_ll || K_ss || K_ls);
    if (need_k_loop) {
        bool do_skel = opts.use_skeleton && (sp->nops > 1);
        int maxd = 1, max_L = 0;
        for (int P = 0; P < n_bsh; P++) {
            if (sp->bsh_dim[P] > maxd) maxd = sp->bsh_dim[P];
            if (mol->shells[P].l > max_L) max_L = mol->shells[P].l;
        }
        size_t max_blk = (size_t)maxd * (size_t)maxd * (size_t)maxd * (size_t)maxd;
        double *b_llll  = (opts.do_coulomb && K_ll && D_ll) ? (double *)malloc( 1u * max_blk * sizeof(double)) : NULL;
        double *b_llss  = (opts.do_coulomb && K_ls && D_ls) ? (double *)malloc( 4u * max_blk * sizeof(double)) : NULL;
        double *b_ssss  = (opts.do_coulomb && K_ss && D_ss && opts.do_ssss) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;

        bool need_lsls = (opts.do_gaunt || opts.do_gauge) && (K_ls && D_ls);
        bool need_lssl = (opts.do_gaunt || opts.do_gauge) && ((K_ll && D_ss) || (K_ss && D_ll));
        double *b_glsls = (opts.do_gaunt && need_lsls) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *b_glssl = (opts.do_gaunt && need_lssl) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *b_blsls = (opts.do_gauge && need_lsls) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *b_blssl = (opts.do_gauge && need_lssl) ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *b_comb_lsls = need_lsls ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;
        double *b_comb_lssl = need_lssl ? (double *)malloc(16u * max_blk * sizeof(double)) : NULL;

        GintRWork *work = gint_rwork_create(4 * max_L + 4);

        for (int P = 0; P < n_bsh; P++) {
            for (int Q = 0; Q <= P; Q++) {
                int pq = P * n_bsh + Q;
                for (int R = 0; R <= P; R++) {
                    for (int S = 0; S <= R; S++) {
                        if (R * n_bsh + S > pq) continue;
                        q_all++;

                        int w = do_skel ? gint_sym_skel_weight4(sp, P, Q, R, S) : 1;
                        if (w == 0) continue;
                        q_eval++;

                        int blk[4] = { P, Q, R, S };
                        double wt = (double)w;

                        /* Visit unique W4 permutations of (P, Q, R, S) */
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

                            const GintRPair *p1 = pairs[nb[0] * n_bsh + nb[1]];
                            const GintRPair *p2 = pairs[nb[2] * n_bsh + nb[3]];
                            gint_r2e_quartet(ctx, p1, p2, work,
                                             b_llll, NULL, b_llss, b_ssss,
                                             b_glsls, b_glssl, b_blsls, b_blssl);

                            int a0 = sp->bsh_off[nb[0]], da = sp->bsh_dim[nb[0]];
                            int b0 = sp->bsh_off[nb[1]], db = sp->bsh_dim[nb[1]];
                            int c0 = sp->bsh_off[nb[2]], dc = sp->bsh_dim[nb[2]];
                            int d0 = sp->bsh_off[nb[3]], dd = sp->bsh_dim[nb[3]];
                            size_t n16 = 16u * (size_t)da * (size_t)db * (size_t)dc * (size_t)dd;

                            if (b_llll) {
                                accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                              1, 1, wt, 0, b_llll, D_ll, K_ll);
                            }
                            if (b_llss) {
                                accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                              1, 4, wt * inv_4c2, 0, b_llss, D_ls, K_ls);
                            }
                            if (b_ssss) {
                                accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                              4, 4, wt * inv_4c2 * inv_4c2, 0, b_ssss, D_ss, K_ss);
                            }

                            /* Combine Gaunt (-1) + Breit gauge (+1/2) per LeanFS R49 (g) */
                            if (need_lssl) {
                                for (size_t i = 0; i < n16; i++) {
                                    double v = 0.0;
                                    if (b_glssl) v -= b_glssl[i];
                                    if (b_blssl) v += 0.5 * b_blssl[i];
                                    b_comb_lssl[i] = v;
                                }
                                if (K_ll && D_ss) {
                                    accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                                  4, 4, wt * inv_4c2, 1, b_comb_lssl, D_ss, K_ll);
                                }
                                if (K_ss && D_ll) {
                                    accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                                  4, 4, wt * inv_4c2, 2, b_comb_lssl, D_ll, K_ss);
                                }
                            }
                            if (need_lsls) {
                                for (size_t i = 0; i < n16; i++) {
                                    double v = 0.0;
                                    if (b_glsls) v -= b_glsls[i];
                                    if (b_blsls) v += 0.5 * b_blsls[i];
                                    b_comb_lsls[i] = v;
                                }
                                accum_k_block(nao, a0, da, b0, db, c0, dc, d0, dd,
                                              4, 4, wt * inv_4c2, 3, b_comb_lsls, D_ls, K_ls);
                            }
                        }
                    }
                }
            }
        }

        gint_rwork_destroy(work);
        free(b_comb_lssl); free(b_comb_lsls);
        free(b_blssl); free(b_blsls);
        free(b_glssl); free(b_glsls);
        free(b_ssss);
        free(b_llss);
        free(b_llll);
    }

    /* --- Step 3: Point-group quaternion averaging (SE 36.5: A(g) = 1 (+) det(R)*R) --- */
    if (opts.do_symmetrize && sp->nops > 1) {
        if (J_ll) gint_sym_symmetrize_quat(sp, J_ll);
        if (J_ss) gint_sym_symmetrize_quat(sp, J_ss);
        if (K_ll) gint_sym_symmetrize_quat(sp, K_ll);
        if (K_ss) gint_sym_symmetrize_quat(sp, K_ss);
        if (K_ls) gint_sym_symmetrize_quat(sp, K_ls);
    }

    if (stats) {
        stats->n_quartets_w    = q_all;
        stats->n_quartets_eval = q_eval;
        stats->res_local       = 0.0;
    }

    free_all_rpairs(pairs, n_bsh);
    return 0;
}

/* ============================================================================
 * 3. Orbit-Representative Visitor for hexpr-spinor X^kappa (Stage 5)
 * ============================================================================ */
int gint_sym_r2e_visit(const GintContext *ctx, const GintMol *mol,
                       const GintSymSpace *sp, unsigned int kinds,
                       bool do_gauge, bool use_skeleton,
                       GintRVisitFn fn, void *user,
                       GintSym2eStats *stats) {
    if (!ctx || !mol || !sp || !fn) return -1;
    int n_bsh = sp->n_bsh;
    bool do_skel = use_skeleton && (sp->nops > 1);

    GintRPair **pairs = build_all_rpairs(ctx, mol, sp, kinds, false);
    if (!pairs) return -1;

    int maxd = 1, max_L = 0;
    for (int P = 0; P < n_bsh; P++) {
        if (sp->bsh_dim[P] > maxd) maxd = sp->bsh_dim[P];
        if (mol->shells[P].l > max_L) max_L = mol->shells[P].l;
    }
    size_t max_blk = (size_t)maxd * (size_t)maxd * (size_t)maxd * (size_t)maxd;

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

    GintRWork *work = gint_rwork_create(4 * max_L + 4);
    long q_all = 0, q_eval = 0;
    int rc = 0;

    for (int P = 0; P < n_bsh && rc == 0; P++) {
        for (int Q = 0; Q <= P && rc == 0; Q++) {
            int pq = P * n_bsh + Q;
            for (int R = 0; R <= P && rc == 0; R++) {
                for (int S = 0; S <= R && rc == 0; S++) {
                    if (R * n_bsh + S > pq) continue;
                    q_all++;
                    int w = do_skel ? gint_sym_skel_weight4(sp, P, Q, R, S) : 1;
                    if (w == 0) continue;
                    q_eval++;

                    gint_r2e_quartet(ctx, pairs[P * n_bsh + Q], pairs[R * n_bsh + S], work,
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
                    rc = fn(user, Q0, (double)w, &blk);
                }
            }
        }
    }

    if (stats) {
        stats->n_quartets_w    = q_all;
        stats->n_quartets_eval = q_eval;
        stats->res_local       = 0.0;
    }

    gint_rwork_destroy(work);
    free(b_blssl); free(b_blsls);
    free(b_glssl); free(b_glsls);
    free(b_ssss);  free(b_llss); free(b_ssll); free(b_llll);
    free_all_rpairs(pairs, n_bsh);
    return rc;
}
