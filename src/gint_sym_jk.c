/*
 * ============================================================================
 * gint_sym_jk.c  --  Skeleton J, K matrices and group averaging [LeanFS SE 17.3]
 * ============================================================================
 * For an invariant density D (rho(s) D rho(s)^T = D), the skeleton J~, K~
 * built from orbit representatives Q0 (with weight w(Q0)) must be averaged
 * over ALL elements of the group:
 *
 *   J = (1/|G|) sum_{s in G} rho(s)^T J~ rho(s)     [LeanFS SE 17.3]
 *   K = (1/|G|) sum_{s in G} rho(s)^T K~ rho(s)
 * ============================================================================
 */
#include "gint_sym.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

static const int W4_JK[8][4] = {
    {0, 1, 2, 3}, {1, 0, 2, 3}, {0, 1, 3, 2}, {1, 0, 3, 2},
    {2, 3, 0, 1}, {3, 2, 0, 1}, {2, 3, 1, 0}, {3, 2, 1, 0}
};

/* [LeanFS SE 17.3] M <- (1/|G|) sum_{s in G} rho(s)^T M rho(s), in place.
 * Returns max elementwise change. */
double gint_sym_symmetrize_mat(const GintSymSpace *sp, double *M_ao) {
    if (!sp || !M_ao || sp->nops <= 1 || !sp->rho) return 0.0;
    int nao  = sp->nao;
    int nops = sp->nops;
    size_t nn = (size_t)nao * (size_t)nao;

    double *out  = (double *)calloc(nn, sizeof(double));
    double *half = (double *)malloc(nn * sizeof(double));

    for (int s = 0; s < nops; s++) {
        const double *R = sp->rho[s];
        /* half = M * R */
        for (int p = 0; p < nao; p++) {
            for (int q = 0; q < nao; q++) {
                double u = 0.0;
                for (int r = 0; r < nao; r++) {
                    double rrq = R[r * nao + q];
                    if (rrq != 0.0) u += M_ao[p * nao + r] * rrq;
                }
                half[p * nao + q] = u;
            }
        }
        /* out += R^T * half */
        for (int p = 0; p < nao; p++) {
            for (int r = 0; r < nao; r++) {
                double rrp = R[r * nao + p];
                if (rrp == 0.0) continue;
                const double *hrow = half + (size_t)r * (size_t)nao;
                double       *orow = out  + (size_t)p * (size_t)nao;
                for (int q = 0; q < nao; q++) orow[q] += rrp * hrow[q];
            }
        }
    }

    double inv_g = 1.0 / (double)nops;
    double ch = 0.0;
    for (size_t k = 0; k < nn; k++) {
        double v = out[k] * inv_g;
        double e = fabs(v - M_ao[k]);
        if (e > ch) ch = e;
        M_ao[k] = v;
    }

    free(half);
    free(out);
    return ch;
}

static inline double det3x3_rowmajor(const double *A) {
    return A[0] * (A[4] * A[8] - A[5] * A[7])
         - A[1] * (A[3] * A[8] - A[5] * A[6])
         + A[2] * (A[3] * A[7] - A[4] * A[6]);
}

/* [P5 / Sec. 7.2] Group average for a 3-component vector AO matrix M3_ao[3][nao*nao]:
 *   M_b <- (1/|G|) sum_{s in G} sum_{a=0}^2 V(s)_{a,b} * (rho(s)^T M_a rho(s))
 * where V(s) = A_s (polar, axial=false) or det(A_s) * A_s (axial, axial=true). */
double gint_sym_symmetrize_vec3(const GintSymSpace *sp, double *M3_ao, bool axial) {
    if (!sp || !M3_ao || sp->nops <= 1 || !sp->rho) return 0.0;
    int nao  = sp->nao;
    int nops = sp->nops;
    size_t nn = (size_t)nao * (size_t)nao;

    double *out  = (double *)calloc(3u * nn, sizeof(double));
    double *half = (double *)malloc(nn * sizeof(double));
    double *rot  = (double *)malloc(nn * sizeof(double));
    if (!out || !half || !rot) {
        free(rot); free(half); free(out);
        return 0.0;
    }

    for (int s = 0; s < nops; s++) {
        const double *R = sp->rho[s];
        const double *A = gint_sym_op3x3(sp->grp, s);
        double det = axial ? det3x3_rowmajor(A) : 1.0;

        for (int a = 0; a < 3; a++) {
            const double *Ma = M3_ao + (size_t)a * nn;
            /* half = Ma * R */
            for (int p = 0; p < nao; p++) {
                for (int q = 0; q < nao; q++) {
                    double u = 0.0;
                    for (int r = 0; r < nao; r++) {
                        double rrq = R[r * nao + q];
                        if (rrq != 0.0) u += Ma[p * nao + r] * rrq;
                    }
                    half[p * nao + q] = u;
                }
            }
            /* rot = R^T * half */
            memset(rot, 0, nn * sizeof(double));
            for (int p = 0; p < nao; p++) {
                for (int r = 0; r < nao; r++) {
                    double rrp = R[r * nao + p];
                    if (rrp == 0.0) continue;
                    const double *hrow = half + (size_t)r * (size_t)nao;
                    double       *orow = rot  + (size_t)p * (size_t)nao;
                    for (int q = 0; q < nao; q++) orow[q] += rrp * hrow[q];
                }
            }
            /* Accumulate into out[b] with weight det * A[a*3 + b] */
            for (int b = 0; b < 3; b++) {
                double w = det * A[a * 3 + b];
                if (w == 0.0) continue;
                double *ob = out + (size_t)b * nn;
                for (size_t k = 0; k < nn; k++) ob[k] += w * rot[k];
            }
        }
    }

    double inv_g = 1.0 / (double)nops;
    double ch = 0.0;
    for (size_t k = 0; k < 3u * nn; k++) {
        double v = out[k] * inv_g;
        double e = fabs(v - M3_ao[k]);
        if (e > ch) ch = e;
        M3_ao[k] = v;
    }

    free(rot);
    free(half);
    free(out);
    return ch;
}

double gint_sym_symmetrize_quat(const GintSymSpace *sp, double *M4_ao) {
    if (!sp || !M4_ao || sp->nops <= 1 || !sp->rho) return 0.0;
    size_t nn = (size_t)sp->nao * (size_t)sp->nao;
    double ch0 = gint_sym_symmetrize_mat(sp, M4_ao);
    double chv = gint_sym_symmetrize_vec3(sp, M4_ao + nn, true);
    return (ch0 > chv) ? ch0 : chv;
}

void gint_sym_build_jk(const GintContext *ctx, const GintMol *mol,
                       const GintSymSpace *sp, const double *D_ao,
                       bool use_skeleton, bool do_symmetrize,
                       double *J_ao, double *K_ao,
                       GintSym2eStats *stats) {
    int nao   = sp->nao;
    int n_bsh = sp->n_bsh;
    size_t nn = (size_t)nao * (size_t)nao;
    if (J_ao) memset(J_ao, 0, nn * sizeof(double));
    if (K_ao) memset(K_ao, 0, nn * sizeof(double));

    bool do_skel = use_skeleton && (sp->nops > 1);

    void *sweep_ctx = sp->backend.prepare_2e
                    ? sp->backend.prepare_2e(sp->backend.userdata, ctx, mol, sp)
                    : NULL;
    int maxd = 1;
    for (int P = 0; P < n_bsh; P++) {
        if (sp->bsh_dim[P] > maxd) maxd = sp->bsh_dim[P];
    }

    double *sbuf = (double *)malloc((size_t)maxd * maxd * maxd * maxd * sizeof(double));

    long q_all = 0, q_eval = 0;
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
                    int d0 = sp->bsh_dim[P], d1 = sp->bsh_dim[Q];
                    int d2 = sp->bsh_dim[R];
                    sp->backend.eval_2e_sph(sp->backend.userdata, sweep_ctx,
                                            ctx, mol, sp, P, Q, R, S, sbuf);

                    double wt = (double)w;
                    for (int wi = 0; wi < 8; wi++) {
                        const int *p = W4_JK[wi];
                        int nb[4] = { blk[p[0]], blk[p[1]], blk[p[2]], blk[p[3]] };
                        int dup = 0;
                        for (int prev = 0; prev < wi; prev++) {
                            const int *pp = W4_JK[prev];
                            if (blk[pp[0]] == nb[0] && blk[pp[1]] == nb[1] &&
                                blk[pp[2]] == nb[2] && blk[pp[3]] == nb[3]) {
                                dup = 1;
                                break;
                            }
                        }
                        if (dup) continue;

                        int dm[4] = { sp->bsh_dim[nb[0]], sp->bsh_dim[nb[1]],
                                      sp->bsh_dim[nb[2]], sp->bsh_dim[nb[3]] };
                        int o0 = sp->bsh_off[nb[0]], o1 = sp->bsh_off[nb[1]];
                        int o2 = sp->bsh_off[nb[2]], o3 = sp->bsh_off[nb[3]];

                        for (int e = 0; e < dm[3]; e++) {
                            int gt = o3 + e;
                            for (int c = 0; c < dm[2]; c++) {
                                int gr = o2 + c;
                                double drt = D_ao[gr * nao + gt];
                                for (int b = 0; b < dm[1]; b++) {
                                    int gq = o1 + b;
                                    double dqt = D_ao[gq * nao + gt];
                                    for (int a = 0; a < dm[0]; a++) {
                                        int gp = o0 + a;
                                        int orig[4];
                                        orig[p[0]] = a; orig[p[1]] = b;
                                        orig[p[2]] = c; orig[p[3]] = e;
                                        double val = wt * sbuf[orig[0] + d0 * (orig[1] + d1 * (orig[2] + d2 * orig[3]))];
                                        if (J_ao) J_ao[gp * nao + gq] += val * drt;
                                        if (K_ao) K_ao[gp * nao + gr] += val * dqt;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if (do_skel && do_symmetrize) {
        if (J_ao) gint_sym_symmetrize_mat(sp, J_ao);
        if (K_ao) gint_sym_symmetrize_mat(sp, K_ao);
    }

    if (stats) {
        stats->n_quartets_w    = q_all;
        stats->n_quartets_eval = q_eval;
        stats->res_local       = 0.0;
    }

    free(sbuf);
    if (sp->backend.finish_2e) {
        sp->backend.finish_2e(sp->backend.userdata, sweep_ctx);
    }
}
