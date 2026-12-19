/*
 * ============================================================================
 * gint_sym_int.c  --  Schur-reduced 1e/2e integrals, skeletons, MO transform
 * ============================================================================
 * References:
 *   - [LeanFS SE 5]       h(a, d) delta_il, X^kappa(ab; cd), reconstruction
 *   - [LeanFS SE 16.3]    T(a, d) = (1/[gamma]) tr(F_a^T T F_d)
 *   - [LeanFS SE 16.5]    Two-electron reduction and label-only MO transform
 *   - [LeanFS SE 17.1-17.2] Orbit representatives (skeleton) and weights w(Q0)
 *   - [LeanFS SE 17.4]    Direct contraction of skeleton quartets into X^kappa
 *   - [LeanFS SE 17.7]    Single-component X^kappa = ([gamma_a]/[kappa]) A_ii
 *                         (linear/full quartets ONLY; never combined with G skeleton)
 *
 * Core integral routines in gint_1e.c / gint_2e.c / gint_mcp.c are called
 * untouched through gint.h / gint_mcp.h.
 * ============================================================================
 */
#include "gint_sym.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define D4_MAX (GINT_SYM_MAX_DIM * GINT_SYM_MAX_DIM * GINT_SYM_MAX_DIM * GINT_SYM_MAX_DIM)
#define MAX_B  (GINT_SYM_MAX_DIM * GINT_SYM_MAX_DIM * GINT_SYM_MAX_DIM)

/* The 8 permutations W of (pq|rs) labels [LeanFS SE 17.1] */
static const int W4[8][4] = {
    {0, 1, 2, 3}, {1, 0, 2, 3}, {0, 1, 3, 2}, {1, 0, 3, 2},
    {2, 3, 0, 1}, {3, 2, 0, 1}, {2, 3, 1, 0}, {3, 2, 1, 0}
};

/* ============================================================================
 * 1. Orbit skeleton weights [LeanFS SE 17.1]
 * ============================================================================ */

static int64_t wkey4(int nsh, int P, int Q, int R, int S) {
    int64_t x = (P > Q) ? ((int64_t)P * nsh + Q) : ((int64_t)Q * nsh + P);
    int64_t y = (R > S) ? ((int64_t)R * nsh + S) : ((int64_t)S * nsh + R);
    int64_t n2 = (int64_t)nsh * nsh;
    return (x > y) ? (x * n2 + y) : (y * n2 + x);
}

static int count_distinct_keys(int n, const int64_t *keys) {
    int w = 0;
    for (int s = 0; s < n; s++) {
        int dup = 0;
        for (int t = 0; t < s; t++) {
            if (keys[t] == keys[s]) { dup = 1; break; }
        }
        if (!dup) w++;
    }
    return w;
}

int gint_sym_skel_weight4(const GintSymSpace *sp, int P, int Q, int R, int S) {
    int nsh  = sp->n_bsh;
    int nops = sp->nops;
    if (nops <= 1) return 1;

    int64_t self = wkey4(nsh, P, Q, R, S);
    int64_t keys_stack[128];
    int64_t *keys = (nops <= 128) ? keys_stack : (int64_t *)malloc((size_t)nops * sizeof(int64_t));

    for (int s = 0; s < nops; s++) {
        const int *pm = sp->perm + (size_t)s * (size_t)nsh;
        int64_t k = wkey4(nsh, pm[P], pm[Q], pm[R], pm[S]);
        if (k < self) {
            if (keys != keys_stack) free(keys);
            return 0;
        }
        keys[s] = k;
    }
    int w = count_distinct_keys(nops, keys);
    if (keys != keys_stack) free(keys);
    return w;
}

int gint_sym_skel_weight2(const GintSymSpace *sp, int P, int Q) {
    int nsh  = sp->n_bsh;
    int nops = sp->nops;
    if (nops <= 1) return 1;

    int64_t self = (P > Q) ? ((int64_t)P * nsh + Q) : ((int64_t)Q * nsh + P);
    int64_t keys_stack[128];
    int64_t *keys = (nops <= 128) ? keys_stack : (int64_t *)malloc((size_t)nops * sizeof(int64_t));

    for (int s = 0; s < nops; s++) {
        const int *pm = sp->perm + (size_t)s * (size_t)nsh;
        int p2 = pm[P], q2 = pm[Q];
        int64_t k = (p2 > q2) ? ((int64_t)p2 * nsh + q2) : ((int64_t)q2 * nsh + p2);
        if (k < self) {
            if (keys != keys_stack) free(keys);
            return 0;
        }
        keys[s] = k;
    }
    int w = count_distinct_keys(nops, keys);
    if (keys != keys_stack) free(keys);
    return w;
}

/* ============================================================================
 * 2. One-electron AO integrals (with optional skeleton & MCP) and reduction
 *    [LeanFS SE 5, 16.3, 17.1, 17.3]
 * ============================================================================ */

void gint_sym_1e_ao(const GintContext *ctx, const GintMol *mol,
                    const GintSymSpace *sp, const GintMcpMol *mcp_mol,
                    bool use_skeleton,
                    double *S_ao, double *T_ao, double *V_ao) {
    int nao = sp->nao;
    size_t nn = (size_t)nao * (size_t)nao;
    if (S_ao) memset(S_ao, 0, nn * sizeof(double));
    if (T_ao) memset(T_ao, 0, nn * sizeof(double));
    if (V_ao) memset(V_ao, 0, nn * sizeof(double));

    bool do_skel = use_skeleton && (sp->nops > 1);

    for (int P = 0; P < sp->n_bsh; P++) {
        int dP = sp->bsh_dim[P];
        for (int Q = 0; Q <= P; Q++) {
            int w = do_skel ? gint_sym_skel_weight2(sp, P, Q) : 1;
            if (w == 0) continue;

            int dQ = sp->bsh_dim[Q];
            size_t nss = (size_t)dP * (size_t)dQ;

            double s_s[256], t_s[256], v_s[256];
            double *ss = S_ao ? ((nss <= 256) ? s_s : (double *)malloc(nss * sizeof(double))) : NULL;
            double *ts = T_ao ? ((nss <= 256) ? t_s : (double *)malloc(nss * sizeof(double))) : NULL;
            double *vs = V_ao ? ((nss <= 256) ? v_s : (double *)malloc(nss * sizeof(double))) : NULL;

            sp->backend.eval_1e_sph(sp->backend.userdata, ctx, mol, sp,
                                    mcp_mol, P, Q, ss, ts, vs);

            double *s_arr[3] = { ss, ts, vs };
            double *m_arr[3] = { S_ao, T_ao, V_ao };
            for (int k = 0; k < 3; k++) {
                if (!s_arr[k]) continue;
                for (int j = 0; j < dQ; j++) {
                    for (int i = 0; i < dP; i++) {
                        double val = (double)w * s_arr[k][j * dP + i];
                        int gi = sp->bsh_off[P] + i;
                        int gj = sp->bsh_off[Q] + j;
                        m_arr[k][gi * nao + gj] = val;
                        if (P != Q) m_arr[k][gj * nao + gi] = val;
                    }
                }
            }

            if (vs && vs != v_s) free(vs);
            if (ts && ts != t_s) free(ts);
            if (ss && ss != s_s) free(ss);
        }
    }

    if (do_skel) {
        if (S_ao) gint_sym_symmetrize_mat(sp, S_ao);
        if (T_ao) gint_sym_symmetrize_mat(sp, T_ao);
        if (V_ao) gint_sym_symmetrize_mat(sp, V_ao);
    }
}

/* [LeanFS SE 5, 16.3] M(a, d) = (1/[gamma]) tr(F_a^T M_ao F_d) if gamma_a == gamma_d */
double gint_sym_1e_reduce(const GintSymSpace *sp, const double *M_ao, double *M_red) {
    int nao  = sp->nao;
    int n_sh = sp->n_sh;
    memset(M_red, 0, (size_t)n_sh * (size_t)n_sh * sizeof(double));

    /* Transform M_so = F^T M_ao F (nao x nao) */
    double *MF   = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
    double *M_so = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
    for (int p = 0; p < nao; p++) {
        for (int b = 0; b < nao; b++) {
            double u = 0.0;
            for (int q = 0; q < nao; q++) u += M_ao[p * nao + q] * sp->F[q + nao * b];
            MF[p * nao + b] = u;
        }
    }
    for (int a = 0; a < nao; a++) {
        for (int b = 0; b < nao; b++) {
            double u = 0.0;
            for (int p = 0; p < nao; p++) u += sp->F[p + nao * a] * MF[p * nao + b];
            M_so[a * nao + b] = u;
        }
    }
    free(MF);

    double res1 = 0.0;
    for (int a = 0; a < n_sh; a++) {
        int da = sp->sh_dim[a], oa = sp->sh_off[a], ia = sp->sh_irrep[a];
        for (int d = 0; d < n_sh; d++) {
            int dd = sp->sh_dim[d], od = sp->sh_off[d], id = sp->sh_irrep[d];
            double val = 0.0;
            if (ia == id) {
                double tr = 0.0;
                for (int i = 0; i < da; i++) tr += M_so[(oa + i) * nao + (od + i)];
                val = tr / (double)da;
                M_red[a * n_sh + d] = val;
            }
            for (int i = 0; i < da; i++) {
                for (int l = 0; l < dd; l++) {
                    double want = (ia == id && i == l) ? val : 0.0;
                    double e = fabs(M_so[(oa + i) * nao + (od + l)] - want);
                    if (e > res1) res1 = e;
                }
            }
        }
    }
    free(M_so);
    return res1;
}

/* ============================================================================
 * 3. Block reduction [LeanFS SE 5, 16.5]
 * ============================================================================ */

double gint_sym_reduce_block(const GintSymGroup *grp,
                             int la, int lb, int lc, int ld,
                             const double *v, double *x_slots) {
    int z[16];
    int nz = gint_sym_products(grp, la, lb, z, 16);
    int da = gint_sym_dim(grp, la), db = gint_sym_dim(grp, lb);
    int dc = gint_sym_dim(grp, lc), dd = gint_sym_dim(grp, ld);
    int nv = da * db * dc * dd;

    double rec[D4_MAX] = {0};
    for (int k = 0; k < GINT_SYM_MAX_SLOTS; k++) x_slots[k] = 0.0;

    for (int k = 0; k < nz && k < GINT_SYM_MAX_SLOTS; k++) {
        double Bab[MAX_B], Bcd[MAX_B], W[D4_MAX];
        if (!gint_sym_coupling(grp, lc, ld, z[k], Bcd)) continue;
        gint_sym_coupling(grp, la, lb, z[k], Bab);

        int dk = gint_sym_dim(grp, z[k]);
        double t = 0.0;
        for (int i = 0; i < da; i++) {
            for (int j = 0; j < db; j++) {
                for (int kk = 0; kk < dc; kk++) {
                    for (int l = 0; l < dd; l++) {
                        double w = 0.0;
                        for (int q = 0; q < dk; q++) {
                            w += Bab[(i * db + j) * dk + q] * Bcd[(kk * dd + l) * dk + q];
                        }
                        int m = ((i * db + j) * dc + kk) * dd + l;
                        W[m] = w;
                        t += w * v[m];
                    }
                }
            }
        }
        t /= (double)dk;
        x_slots[k] = t;
        for (int m = 0; m < nv; m++) rec[m] += t * W[m];
    }

    double res = 0.0;
    for (int m = 0; m < nv; m++) {
        double e = fabs(v[m] - rec[m]);
        if (e > res) res = e;
    }
    return res;
}

/* [LeanFS SE 17.7] Single-component reduction: X^kappa = ([gamma_a]/[kappa]) * A_00
 * ONLY valid on full integrals (never combined with G-orbit skeleton). */
static void reduce_block_one_comp(const GintSymGroup *grp,
                                  int la, int lb, int lc, int ld,
                                  const double *v, double *x_slots) {
    int z[16];
    int nz = gint_sym_products(grp, la, lb, z, 16);
    int da = gint_sym_dim(grp, la), db = gint_sym_dim(grp, lb);
    int dc = gint_sym_dim(grp, lc), dd = gint_sym_dim(grp, ld);

    for (int k = 0; k < GINT_SYM_MAX_SLOTS; k++) x_slots[k] = 0.0;

    for (int k = 0; k < nz && k < GINT_SYM_MAX_SLOTS; k++) {
        double Bab[MAX_B], Bcd[MAX_B];
        if (!gint_sym_coupling(grp, lc, ld, z[k], Bcd)) continue;
        gint_sym_coupling(grp, la, lb, z[k], Bab);

        int dk = gint_sym_dim(grp, z[k]);
        double a00 = 0.0;
        /* Fixed i = 0 component of first shell a [LeanFS SE 17.7] */
        for (int j = 0; j < db; j++) {
            for (int kk = 0; kk < dc; kk++) {
                for (int l = 0; l < dd; l++) {
                    double w = 0.0;
                    for (int q = 0; q < dk; q++) {
                        w += Bab[(0 * db + j) * dk + q] * Bcd[(kk * dd + l) * dk + q];
                    }
                    int m = ((0 * db + j) * dc + kk) * dd + l;
                    a00 += w * v[m];
                }
            }
        }
        x_slots[k] = ((double)da / (double)dk) * a00;
    }
}

/* ============================================================================
 * 4. Helper: distinct permutation of basis-shell quartet under W4
 * ============================================================================ */

static int permute_block_w4(const GintSymSpace *sp, const int blk[4], int wi,
                            int weight, const double *buf,
                            int nb[4], int dm[4], double *vb) {
    const int *p = W4[wi];
    for (int k = 0; k < 4; k++) nb[k] = blk[p[k]];

    /* Skip duplicate quartet already produced by an earlier permutation w_prev < wi */
    for (int prev = 0; prev < wi; prev++) {
        const int *pp = W4[prev];
        if (blk[pp[0]] == nb[0] && blk[pp[1]] == nb[1] &&
            blk[pp[2]] == nb[2] && blk[pp[3]] == nb[3]) {
            return 0;
        }
    }

    int d0 = sp->bsh_dim[blk[0]], d1 = sp->bsh_dim[blk[1]];
    int d2 = sp->bsh_dim[blk[2]];
    for (int k = 0; k < 4; k++) dm[k] = sp->bsh_dim[nb[k]];

    double w = (double)weight;
    for (int e = 0; e < dm[3]; e++) {
        for (int c = 0; c < dm[2]; c++) {
            for (int b = 0; b < dm[1]; b++) {
                for (int a = 0; a < dm[0]; a++) {
                    int orig[4];
                    orig[p[0]] = a;
                    orig[p[1]] = b;
                    orig[p[2]] = c;
                    orig[p[3]] = e;
                    double val = buf[orig[0] + d0 * (orig[1] + d1 * (orig[2] + d2 * orig[3]))];
                    vb[a + dm[0] * (b + dm[1] * (c + dm[2] * e))] = w * val;
                }
            }
        }
    }
    return 1;
}

/* ============================================================================
 * 5. Build reduced 2E integrals X^kappa(ab; cd) [LeanFS SE 5, 16.5, 17]
 * ============================================================================ */

GintSymX2e *gint_sym_2e_build(const GintContext *ctx, const GintMol *mol,
                              const GintSymSpace *sp, GintSym2eMode mode,
                              GintSym2eStats *stats) {
    if (!ctx || !mol || !sp) return NULL;

    /* [LeanFS SE 17.7] 1-component formula cannot be combined with G-orbit skeleton */
    if (mode == GINT_SYM_2E_LINEAR_ONE_COMP && !sp->is_local_linear) {
        return NULL;
    }

    const GintSymGroup *grp = sp->grp;
    int n_bsh = sp->n_bsh;
    int N     = sp->n_sh;

    GintSymX2e *X = (GintSymX2e *)calloc(1, sizeof(GintSymX2e));
    if (!X) return NULL;
    X->grp      = grp;
    X->n_sh     = N;
    X->sh_irrep = (int *)malloc((size_t)N * sizeof(int));
    size_t xlen = (size_t)N * (size_t)N * (size_t)N * (size_t)N * GINT_SYM_MAX_SLOTS;
    X->data     = (double *)calloc(xlen > 0 ? xlen : 1, sizeof(double));
    if (!X->sh_irrep || !X->data) { gint_sym_x2e_destroy(X); return NULL; }
    memcpy(X->sh_irrep, sp->sh_irrep, (size_t)N * sizeof(int));

    /* Collect distinct irreps present among symmetry shells for precomputed projections */
    int *lrep = (int *)malloc((size_t)N * sizeof(int));
    int *lid  = (int *)malloc((size_t)N * sizeof(int));
    int nl = 0;
    for (int mu = 0; mu < N; mu++) {
        int ir = sp->sh_irrep[mu];
        int k = 0;
        while (k < nl && lrep[k] != ir) k++;
        if (k == nl) lrep[nl++] = ir;
        lid[mu] = k;
    }

    size_t nl4 = (size_t)nl * (size_t)nl * (size_t)nl * (size_t)nl;
    char    *common = (char    *)calloc(nl4, 1);
    double **proj   = (double **)calloc(nl4, sizeof(double *));

    /* [LeanFS SE 5, 16.5] Precompute projection tensors per 4-tuple of irreps */
    for (int i0 = 0; i0 < nl; i0++) {
        for (int j0 = 0; j0 < nl; j0++) {
            int zz[16], nz = gint_sym_products(grp, lrep[i0], lrep[j0], zz, 16);
            int da = gint_sym_dim(grp, lrep[i0]), db = gint_sym_dim(grp, lrep[j0]);
            for (int k0 = 0; k0 < nl; k0++) {
                for (int l0 = 0; l0 < nl; l0++) {
                    int dc = gint_sym_dim(grp, lrep[k0]), dd = gint_sym_dim(grp, lrep[l0]);
                    int nv = da * db * dc * dd;
                    size_t at = (((size_t)i0 * (size_t)nl + (size_t)j0) * (size_t)nl + (size_t)k0) * (size_t)nl + (size_t)l0;
                    for (int z0 = 0; z0 < nz && z0 < GINT_SYM_MAX_SLOTS; z0++) {
                        double Bab[MAX_B], Bcd[MAX_B];
                        if (!gint_sym_coupling(grp, lrep[k0], lrep[l0], zz[z0], Bcd)) continue;
                        gint_sym_coupling(grp, lrep[i0], lrep[j0], zz[z0], Bab);
                        common[at] = 1;
                        if (!proj[at]) proj[at] = (double *)calloc((size_t)GINT_SYM_MAX_SLOTS * (size_t)nv, sizeof(double));
                        double *pr = proj[at] + (size_t)z0 * (size_t)nv;
                        int dk = gint_sym_dim(grp, zz[z0]);
                        double inv_dk = 1.0 / (double)dk;
                        for (int i = 0; i < da; i++)
                            for (int j = 0; j < db; j++)
                                for (int k = 0; k < dc; k++)
                                    for (int l = 0; l < dd; l++) {
                                        double w = 0.0;
                                        for (int q = 0; q < dk; q++)
                                            w += Bab[(i * db + j) * dk + q] * Bcd[(k * dd + l) * dk + q];
                                        pr[((i * db + j) * dc + k) * dd + l] = w * inv_dk;
                                    }
                    }
                }
            }
        }
    }

    /* Prepare pluggable 2e backend sweep context (e.g., Sasaki GintPair cache) */
    void *sweep_ctx = sp->backend.prepare_2e
                    ? sp->backend.prepare_2e(sp->backend.userdata, ctx, mol, sp)
                    : NULL;
    int maxd = 1, maxcol = 1;
    for (int P = 0; P < n_bsh; P++) {
        if (sp->bsh_dim[P] > maxd) maxd = sp->bsh_dim[P];
        if (sp->bmap[P].n_cols > maxcol) maxcol = sp->bmap[P].n_cols;
    }

    size_t md4 = (size_t)maxd  * (size_t)maxd  * (size_t)maxd  * (size_t)maxd;
    double *sbuf = (double *)malloc(md4 * sizeof(double));
    double *vb   = (double *)malloc(md4 * sizeof(double));
    double *t1   = (double *)malloc((size_t)maxcol * (size_t)maxd * (size_t)maxd * (size_t)maxd * sizeof(double));
    double *t2   = (double *)malloc((size_t)maxcol * (size_t)maxcol * (size_t)maxd * (size_t)maxd * sizeof(double));
    double *t3   = (double *)malloc((size_t)maxcol * (size_t)maxcol * (size_t)maxcol * (size_t)maxd * sizeof(double));

    bool use_skel = (mode == GINT_SYM_2E_AUTO) && (sp->nops > 1);
    long q_all = 0, q_eval = 0;
    double res_local = 0.0;

    for (int P = 0; P < n_bsh; P++) {
        for (int Q = 0; Q <= P; Q++) {
            int pq = P * n_bsh + Q;
            for (int R = 0; R <= P; R++) {
                for (int S = 0; S <= R; S++) {
                    if (R * n_bsh + S > pq) continue;
                    q_all++;

                    int w = use_skel ? gint_sym_skel_weight4(sp, P, Q, R, S) : 1;
                    if (w == 0) continue;
                    q_eval++;

                    int blk[4] = { P, Q, R, S };
                    sp->backend.eval_2e_sph(sp->backend.userdata, sweep_ctx,
                                            ctx, mol, sp, P, Q, R, S, sbuf);

                    for (int wi = 0; wi < 8; wi++) {
                        int nb[4], dm[4];
                        if (!permute_block_w4(sp, blk, wi, w, sbuf, nb, dm, vb)) continue;

                        int A = nb[0], B = nb[1], C = nb[2], E = nb[3];
                        const GintSymBshMap *mA = &sp->bmap[A], *mB = &sp->bmap[B];
                        const GintSymBshMap *mC = &sp->bmap[C], *mE = &sp->bmap[E];
                        int nc0 = mA->n_cols, nc1 = mB->n_cols, nc2 = mC->n_cols;
                        if (nc0 == 0 || nc1 == 0 || nc2 == 0 || mE->n_cols == 0) continue;

                        /* Transform indices 0, 1, 2 by U_A, U_B, U_C [LeanFS SE 17.4] */
                        for (int l = 0; l < dm[3]; l++)
                            for (int k = 0; k < dm[2]; k++)
                                for (int j = 0; j < dm[1]; j++)
                                    for (int x = 0; x < nc0; x++) {
                                        double u = 0.0;
                                        for (int i = 0; i < dm[0]; i++)
                                            u += mA->U[i + dm[0] * x] * vb[i + dm[0] * (j + dm[1] * (k + dm[2] * l))];
                                        t1[x + nc0 * (j + dm[1] * (k + dm[2] * l))] = u;
                                    }
                        for (int l = 0; l < dm[3]; l++)
                            for (int k = 0; k < dm[2]; k++)
                                for (int y = 0; y < nc1; y++)
                                    for (int x = 0; x < nc0; x++) {
                                        double u = 0.0;
                                        for (int j = 0; j < dm[1]; j++)
                                            u += mB->U[j + dm[1] * y] * t1[x + nc0 * (j + dm[1] * (k + dm[2] * l))];
                                        t2[x + nc0 * (y + nc1 * (k + dm[2] * l))] = u;
                                    }
                        for (int l = 0; l < dm[3]; l++)
                            for (int z = 0; z < nc2; z++)
                                for (int y = 0; y < nc1; y++)
                                    for (int x = 0; x < nc0; x++) {
                                        double u = 0.0;
                                        for (int k = 0; k < dm[2]; k++)
                                            u += mC->U[k + dm[2] * z] * t2[x + nc0 * (y + nc1 * (k + dm[2] * l))];
                                        t3[x + nc0 * (y + nc1 * (z + nc2 * l))] = u;
                                    }

                        /* Contract 4th index & reduce per touching symmetry-shell quartet */
                        for (int ka = 0; ka < mA->n_sh; ka++) {
                            int mu = mA->sh_idx[ka], dmu = sp->sh_dim[mu], ca = mA->col_off[ka];
                            for (int kb = 0; kb < mB->n_sh; kb++) {
                                int nu = mB->sh_idx[kb], dnu = sp->sh_dim[nu], cb = mB->col_off[kb];
                                for (int kc = 0; kc < mC->n_sh; kc++) {
                                    int la = mC->sh_idx[kc], dla = sp->sh_dim[la], cc = mC->col_off[kc];
                                    for (int ke = 0; ke < mE->n_sh; ke++) {
                                        int si = mE->sh_idx[ke], dsi = sp->sh_dim[si], ce = mE->col_off[ke];
                                        size_t at = (((size_t)lid[mu] * (size_t)nl + (size_t)lid[nu]) * (size_t)nl
                                                   + (size_t)lid[la]) * (size_t)nl + (size_t)lid[si];
                                        if (!common[at]) continue;

                                        double v[D4_MAX], xk[GINT_SYM_MAX_SLOTS];
                                        int m = 0;
                                        int i_limit = (mode == GINT_SYM_2E_LINEAR_ONE_COMP) ? 1 : dmu;
                                        for (int i = 0; i < i_limit; i++) {
                                            for (int j = 0; j < dnu; j++) {
                                                for (int k = 0; k < dla; k++) {
                                                    const double *tptr = t3 + (ca + i) + nc0 * ((cb + j) + nc1 * (size_t)(cc + k));
                                                    for (int l = 0; l < dsi; l++) {
                                                        const double *us = mE->U + dm[3] * (ce + l);
                                                        double u = 0.0;
                                                        for (int q = 0; q < dm[3]; q++) {
                                                            u += tptr[(size_t)nc0 * (size_t)nc1 * (size_t)nc2 * (size_t)q] * us[q];
                                                        }
                                                        v[m++] = u;
                                                    }
                                                }
                                            }
                                        }

                                        if (mode == GINT_SYM_2E_LINEAR_ONE_COMP) {
                                            reduce_block_one_comp(grp, sp->sh_irrep[mu], sp->sh_irrep[nu],
                                                                  sp->sh_irrep[la], sp->sh_irrep[si], v, xk);
                                        } else if (sp->is_local_linear) {
                                            double rr = gint_sym_reduce_block(grp, sp->sh_irrep[mu], sp->sh_irrep[nu],
                                                                              sp->sh_irrep[la], sp->sh_irrep[si], v, xk);
                                            if (rr > res_local) res_local = rr;
                                        } else {
                                            const double *pr = proj[at];
                                            for (int s = 0; s < GINT_SYM_MAX_SLOTS; s++) {
                                                double u = 0.0;
                                                const double *prs = pr + (size_t)s * (size_t)m;
                                                for (int q = 0; q < m; q++) u += prs[q] * v[q];
                                                xk[s] = u;
                                            }
                                        }

                                        double *dst = X->data + ((((size_t)mu * (size_t)N + (size_t)nu) * (size_t)N
                                                               + (size_t)la) * (size_t)N + (size_t)si) * GINT_SYM_MAX_SLOTS;
                                        for (int s = 0; s < GINT_SYM_MAX_SLOTS; s++) dst[s] += xk[s];
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if (stats) {
        stats->n_quartets_w    = q_all;
        stats->n_quartets_eval = q_eval;
        stats->res_local       = res_local;
    }

    free(t3); free(t2); free(t1); free(vb); free(sbuf);
    if (sp->backend.finish_2e) {
        sp->backend.finish_2e(sp->backend.userdata, sweep_ctx);
    }
    for (size_t i = 0; i < nl4; i++) free(proj[i]);
    free(proj); free(common); free(lid); free(lrep);
    return X;
}

/* ============================================================================
 * 6. GintSymX2e accessors, full residual check, and MO transformation [SE 16.5]
 * ============================================================================ */

void gint_sym_x2e_destroy(GintSymX2e *X) {
    if (!X) return;
    free(X->sh_irrep);
    free(X->data);
    free(X);
}

double gint_sym_x2e_get(const GintSymX2e *X, int a, int b, int c, int d, int kappa) {
    if (!X) return 0.0;
    int z[16], nz = gint_sym_products(X->grp, X->sh_irrep[a], X->sh_irrep[b], z, 16);
    for (int s = 0; s < nz && s < GINT_SYM_MAX_SLOTS; s++) {
        if (z[s] == kappa) {
            int N = X->n_sh;
            return X->data[((((size_t)a * (size_t)N + (size_t)b) * (size_t)N + (size_t)c) * (size_t)N + (size_t)d)
                           * GINT_SYM_MAX_SLOTS + (size_t)s];
        }
    }
    return 0.0;
}

long gint_sym_x2e_count(const GintSymX2e *X) {
    if (!X) return 0;
    int N = X->n_sh;
    long cnt = 0;
    for (int a = 0; a < N; a++) {
        for (int b = 0; b < N; b++) {
            int zab[16], nab = gint_sym_products(X->grp, X->sh_irrep[a], X->sh_irrep[b], zab, 16);
            for (int c = 0; c < N; c++) {
                for (int d = 0; d < N; d++) {
                    int zcd[16], ncd = gint_sym_products(X->grp, X->sh_irrep[c], X->sh_irrep[d], zcd, 16);
                    for (int i = 0; i < nab; i++) {
                        for (int j = 0; j < ncd; j++) {
                            if (zab[i] == zcd[j]) { cnt++; break; }
                        }
                    }
                }
            }
        }
    }
    return cnt;
}

double gint_sym_x2e_trace_diag(const GintSymX2e *X) {
    if (!X) return 0.0;
    int N = X->n_sh;
    double sum = 0.0;
    for (int a = 0; a < N; a++) {
        for (int b = 0; b < N; b++) {
            int zab[16], nab = gint_sym_products(X->grp, X->sh_irrep[a], X->sh_irrep[b], zab, 16);
            const double *p = X->data + ((((size_t)a * (size_t)N + (size_t)b) * (size_t)N + (size_t)a) * (size_t)N + (size_t)b)
                                      * GINT_SYM_MAX_SLOTS;
            for (int s = 0; s < nab && s < GINT_SYM_MAX_SLOTS; s++) {
                sum += (double)gint_sym_dim(X->grp, zab[s]) * p[s];
            }
        }
    }
    return sum;
}

/* [LeanFS SE 5, 16.5] Rebuild all SO integrals from X and compare with full AO->SO ERIs */
double gint_sym_2e_full_residual(const GintContext *ctx, const GintMol *mol,
                                 const GintSymSpace *sp, const GintSymX2e *X) {
    int nao   = sp->nao;
    int n_bsh = sp->n_bsh;
    int N     = sp->n_sh;
    size_t n4 = (size_t)nao * (size_t)nao * (size_t)nao * (size_t)nao;

    double *g_ao = (double *)calloc(n4, sizeof(double));
    double *tmp  = (double *)calloc(n4, sizeof(double));

    /* Compute all W-unique AO ERIs via the pluggable backend */
    void *sweep_ctx = sp->backend.prepare_2e
                    ? sp->backend.prepare_2e(sp->backend.userdata, ctx, mol, sp)
                    : NULL;
    int maxd = 1;
    for (int P = 0; P < n_bsh; P++) {
        if (sp->bsh_dim[P] > maxd) maxd = sp->bsh_dim[P];
    }
    double *sbuf = (double *)malloc((size_t)maxd * maxd * maxd * maxd * sizeof(double));
    double *vb   = (double *)malloc((size_t)maxd * maxd * maxd * maxd * sizeof(double));

    for (int P = 0; P < n_bsh; P++) {
        for (int Q = 0; Q <= P; Q++) {
            int pq = P * n_bsh + Q;
            for (int R = 0; R <= P; R++) {
                for (int S = 0; S <= R; S++) {
                    if (R * n_bsh + S > pq) continue;
                    int blk[4] = { P, Q, R, S };
                    sp->backend.eval_2e_sph(sp->backend.userdata, sweep_ctx,
                                            ctx, mol, sp, P, Q, R, S, sbuf);
                    for (int wi = 0; wi < 8; wi++) {
                        int nb[4], dm[4];
                        if (!permute_block_w4(sp, blk, wi, 1, sbuf, nb, dm, vb)) continue;
                        int o0 = sp->bsh_off[nb[0]], o1 = sp->bsh_off[nb[1]];
                        int o2 = sp->bsh_off[nb[2]], o3 = sp->bsh_off[nb[3]];
                        for (int e = 0; e < dm[3]; e++)
                            for (int c = 0; c < dm[2]; c++)
                                for (int b = 0; b < dm[1]; b++)
                                    for (int a = 0; a < dm[0]; a++) {
                                        size_t idx = ((((size_t)(o0+a)*nao + (size_t)(o1+b))*nao + (size_t)(o2+c))*nao + (size_t)(o3+e));
                                        g_ao[idx] = vb[a + dm[0] * (b + dm[1] * (c + dm[2] * e))];
                                    }
                    }
                }
            }
        }
    }
    free(vb); free(sbuf);
    if (sp->backend.finish_2e) {
        sp->backend.finish_2e(sp->backend.userdata, sweep_ctx);
    }

    /* 4-step AO -> SO transformation via sp->F (F[p + nao * i]) */
    size_t n3 = (size_t)nao * nao * nao;
    /* index 0 */
    memset(tmp, 0, n4 * sizeof(double));
    for (int i = 0; i < nao; i++)
        for (int p = 0; p < nao; p++) {
            double fp = sp->F[p + nao * i];
            if (fp == 0.0) continue;
            const double *src = g_ao + (size_t)p * n3;
            double       *dst = tmp  + (size_t)i * n3;
            for (size_t u = 0; u < n3; u++) dst[u] += fp * src[u];
        }
    /* index 1 */
    memset(g_ao, 0, n4 * sizeof(double));
    size_t n2 = (size_t)nao * nao;
    for (int i = 0; i < nao; i++)
        for (int j = 0; j < nao; j++)
            for (int q = 0; q < nao; q++) {
                double fq = sp->F[q + nao * j];
                if (fq == 0.0) continue;
                const double *src = tmp  + ((size_t)i * nao + q) * n2;
                double       *dst = g_ao + ((size_t)i * nao + j) * n2;
                for (size_t u = 0; u < n2; u++) dst[u] += fq * src[u];
            }
    /* index 2 */
    memset(tmp, 0, n4 * sizeof(double));
    for (int i = 0; i < nao; i++)
        for (int j = 0; j < nao; j++)
            for (int k = 0; k < nao; k++)
                for (int r = 0; r < nao; r++) {
                    double fr = sp->F[r + nao * k];
                    if (fr == 0.0) continue;
                    const double *src = g_ao + (((size_t)i * nao + j) * nao + r) * nao;
                    double       *dst = tmp  + (((size_t)i * nao + j) * nao + k) * nao;
                    for (int t = 0; t < nao; t++) dst[t] += fr * src[t];
                }
    /* index 3 */
    memset(g_ao, 0, n4 * sizeof(double));
    for (size_t ijk = 0; ijk < n3; ijk++) {
        const double *src = tmp  + ijk * nao;
        double       *dst = g_ao + ijk * nao;
        for (int l = 0; l < nao; l++) {
            double u = 0.0;
            for (int t = 0; t < nao; t++) u += src[t] * sp->F[t + nao * l];
            dst[l] = u;
        }
    }
    free(tmp);

    /* Compare every shell block with reconstruction from X [LeanFS SE 5] */
    double res = 0.0;
    for (int a = 0; a < N; a++) {
        int ia = sp->sh_irrep[a], da = sp->sh_dim[a], oa = sp->sh_off[a];
        for (int b = 0; b < N; b++) {
            int ib = sp->sh_irrep[b], db = sp->sh_dim[b], ob = sp->sh_off[b];
            int zab[16], nab = gint_sym_products(sp->grp, ia, ib, zab, 16);
            for (int c = 0; c < N; c++) {
                int ic = sp->sh_irrep[c], dc = sp->sh_dim[c], oc = sp->sh_off[c];
                for (int d = 0; d < N; d++) {
                    int id = sp->sh_irrep[d], dd = sp->sh_dim[d], od = sp->sh_off[d];
                    double rec[D4_MAX] = {0};
                    const double *xp = X->data + ((((size_t)a * N + b) * N + c) * N + d) * GINT_SYM_MAX_SLOTS;
                    for (int s = 0; s < nab && s < GINT_SYM_MAX_SLOTS; s++) {
                        double xval = xp[s];
                        if (xval == 0.0) continue;
                        double Bab[MAX_B], Bcd[MAX_B];
                        if (!gint_sym_coupling(sp->grp, ic, id, zab[s], Bcd)) continue;
                        gint_sym_coupling(sp->grp, ia, ib, zab[s], Bab);
                        int dk = gint_sym_dim(sp->grp, zab[s]);
                        for (int i = 0; i < da; i++)
                            for (int j = 0; j < db; j++)
                                for (int k = 0; k < dc; k++)
                                    for (int l = 0; l < dd; l++) {
                                        double w = 0.0;
                                        for (int q = 0; q < dk; q++)
                                            w += Bab[(i * db + j) * dk + q] * Bcd[(k * dd + l) * dk + q];
                                        rec[((i * db + j) * dc + k) * dd + l] += xval * w;
                                    }
                    }
                    for (int i = 0; i < da; i++)
                        for (int j = 0; j < db; j++)
                            for (int k = 0; k < dc; k++)
                                for (int l = 0; l < dd; l++) {
                                    size_t idx = ((((size_t)(oa+i)*nao + (size_t)(ob+j))*nao + (size_t)(oc+k))*nao + (size_t)(od+l));
                                    double e = fabs(g_ao[idx] - rec[((i * db + j) * dc + k) * dd + l]);
                                    if (e > res) res = e;
                                }
                }
            }
        }
    }

    free(g_ao);
    return res;
}

/* [LeanFS SE 16.5] Label-only MO transformation of 1E and 2E reduced integrals */
void gint_sym_1e_to_mo(int n_so, int n_mo, const double *C,
                       const double *h_so, double *h_mo) {
    double *tmp = (double *)calloc((size_t)n_so * (size_t)n_mo, sizeof(double));
    for (int mu = 0; mu < n_so; mu++)
        for (int d = 0; d < n_mo; d++) {
            double u = 0.0;
            for (int nu = 0; nu < n_so; nu++) u += h_so[mu * n_so + nu] * C[nu * n_mo + d];
            tmp[mu * n_mo + d] = u;
        }
    for (int a = 0; a < n_mo; a++)
        for (int d = 0; d < n_mo; d++) {
            double u = 0.0;
            for (int mu = 0; mu < n_so; mu++) u += C[mu * n_mo + a] * tmp[mu * n_mo + d];
            h_mo[a * n_mo + d] = u;
        }
    free(tmp);
}

GintSymX2e *gint_sym_2e_to_mo(const GintSymX2e *X_so, int n_mo,
                              const int *mo_irrep, const double *C) {
    int M = X_so->n_sh;
    int N = n_mo;
    int S = GINT_SYM_MAX_SLOTS;

    GintSymX2e *X_mo = (GintSymX2e *)calloc(1, sizeof(GintSymX2e));
    if (!X_mo) return NULL;
    X_mo->grp      = X_so->grp;
    X_mo->n_sh     = N;
    X_mo->sh_irrep = (int *)malloc((size_t)N * sizeof(int));
    X_mo->data     = (double *)calloc((size_t)N * N * N * N * S, sizeof(double));
    if (!X_mo->sh_irrep || !X_mo->data) { gint_sym_x2e_destroy(X_mo); return NULL; }
    memcpy(X_mo->sh_irrep, mo_irrep, (size_t)N * sizeof(int));

    /* Quarter-transformation acting strictly on shell labels (same kappa slot) */
    double *t1 = (double *)calloc((size_t)N * M * M * M * S, sizeof(double));
    double *t2 = (double *)calloc((size_t)N * N * M * M * S, sizeof(double));
    double *t3 = (double *)calloc((size_t)N * N * N * M * S, sizeof(double));

    size_t tail1 = (size_t)M * M * M * S;
    for (int a = 0; a < N; a++)
        for (int mu = 0; mu < M; mu++) {
            double c = C[mu * N + a];
            if (c == 0.0) continue;
            const double *src = X_so->data + (size_t)mu * tail1;
            double       *dst = t1 + (size_t)a * tail1;
            for (size_t u = 0; u < tail1; u++) dst[u] += c * src[u];
        }

    size_t tail2 = (size_t)M * M * S;
    for (int a = 0; a < N; a++)
        for (int b = 0; b < N; b++)
            for (int nu = 0; nu < M; nu++) {
                double c = C[nu * N + b];
                if (c == 0.0) continue;
                const double *src = t1 + ((size_t)a * M + nu) * tail2;
                double       *dst = t2 + ((size_t)a * N + b)  * tail2;
                for (size_t u = 0; u < tail2; u++) dst[u] += c * src[u];
            }
    free(t1);

    size_t tail3 = (size_t)M * S;
    for (int a = 0; a < N; a++)
        for (int b = 0; b < N; b++)
            for (int cc = 0; cc < N; cc++)
                for (int la = 0; la < M; la++) {
                    double c = C[la * N + cc];
                    if (c == 0.0) continue;
                    const double *src = t2 + (((size_t)a * N + b) * M + la) * tail3;
                    double       *dst = t3 + (((size_t)a * N + b) * N + cc) * tail3;
                    for (size_t u = 0; u < tail3; u++) dst[u] += c * src[u];
                }
    free(t2);

    for (int a = 0; a < N; a++)
        for (int b = 0; b < N; b++)
            for (int cc = 0; cc < N; cc++)
                for (int d = 0; d < N; d++) {
                    double *dst = X_mo->data + ((((size_t)a * N + b) * N + cc) * N + d) * S;
                    for (int si = 0; si < M; si++) {
                        double c = C[si * N + d];
                        if (c == 0.0) continue;
                        const double *src = t3 + ((((size_t)a * N + b) * N + cc) * M + si) * S;
                        for (int s = 0; s < S; s++) dst[s] += c * src[s];
                    }
                }
    free(t3);
    return X_mo;
}
