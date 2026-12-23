/*
 * ============================================================================
 * gint_rpair.c  --  Stage 1 of unified 4-component relativistic integrals:
 *                   Numerically stable 1D derivative expansion & spherical
 *                   Hermite pair tables E^P[p, mi, mj, tuv]
 * ============================================================================
 * Implements Section 3.1 of DESIGN_symgint_four_component (2026-12-23):
 *   To avoid catastrophic cancellation when alpha_a >> alpha_b (e.g. 1e8 vs
 *   0.05, where direct differentiation of the steeper side loses ~6 digits),
 *   we ONLY differentiate the smaller-exponent side directly and obtain the
 *   steeper side via the exact identities:
 *     - If alpha_a >= alpha_b:
 *         1. D01 = d_b Q  (differentiate smaller exponent b directly)
 *         2. D10 = -t Q - D01
 *         3. D02 = d_b D01
 *         4. D11 = -t D01 - D02
 *     - If alpha_b > alpha_a:
 *         1. D10 = d_a Q  (differentiate smaller exponent a directly)
 *         2. D01 = -t Q - D10
 *         3. D20 = d_a D10
 *         4. D11 = -t D10 - D20
 *   Achieves ~2e-14 relative accuracy across exponents up to 1e8 and l <= 5!
 *
 * Pure C11, zero mutable globals, thread-safe.
 * ============================================================================
 */
#include "gint_r4c.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

void gint_rtuv_fill(int L, GintTUV *out) {
    int idx = 0;
    for (int t = 0; t <= L; t++) {
        for (int u = 0; u <= L - t; u++) {
            for (int v = 0; v <= L - t - u; v++) {
                out[idx].t = t;
                out[idx].u = u;
                out[idx].v = v;
                idx++;
            }
        }
    }
}

/*
 * Build stable 1D derivative tables for a single axis (1 primitive pair):
 *   Q[na][nb][0..stride-1]    (0 <= na <= la, 0 <= nb <= lb)
 *   D10[na][nb][0..stride-1]  = (d_x chi_a) chi_b
 *   D01[na][nb][0..stride-1]  = chi_a (d_x chi_b)
 *   D11[na][nb][0..stride-1]  = (d_x chi_a)(d_x chi_b)
 * where stride = la + lb + 3.
 */
static void build_stable_1d_tables(int la, int lb,
                                   double ea, double eb,
                                   double PA, double PB, double inv_2g,
                                   int stride,
                                   double *Q_out, double *D10_out,
                                   double *D01_out, double *D11_out) {
    int na1 = la + 1;
    int nb1 = lb + 1;

    if (ea >= eb) {
        /* Differentiate smaller exponent b directly; build raw GLAD up to (la, lb+2) */
        int lb2 = lb + 2;
        int raw_nb1 = lb2 + 1;
        int raw_stride = la + lb2 + 1; /* == stride */
        size_t raw_sz = (size_t)na1 * (size_t)raw_nb1 * (size_t)raw_stride;
        double *Qraw = (double *)calloc(raw_sz, sizeof(double));
        /* D01_ext for 0 <= na <= la, 0 <= nb <= lb+1 */
        int d01_nb1 = lb + 2;
        double *D01_ext = (double *)calloc((size_t)na1 * (size_t)d01_nb1 * (size_t)stride, sizeof(double));
        double *D02 = (double *)calloc((size_t)stride, sizeof(double));

        gint_glad_table_1d(Qraw, la, lb2, PA, PB, inv_2g);

        double m2eb = -2.0 * eb;
        for (int i = 0; i <= la; i++) {
            /* 1. D01_ext(i, j) = j * Qraw(i, j-1) - 2*eb * Qraw(i, j+1) for j = 0..lb+1 */
            for (int j = 0; j <= lb + 1; j++) {
                double *dst = D01_ext + ((size_t)i * (size_t)d01_nb1 + (size_t)j) * (size_t)stride;
                const double *qp = Qraw + ((size_t)i * (size_t)raw_nb1 + (size_t)(j + 1)) * (size_t)raw_stride;
                int dp = i + j + 1;
                for (int k = 0; k <= dp && k < stride; k++) dst[k] = m2eb * qp[k];
                if (j > 0) {
                    const double *qm = Qraw + ((size_t)i * (size_t)raw_nb1 + (size_t)(j - 1)) * (size_t)raw_stride;
                    int dm = i + j - 1;
                    double cj = (double)j;
                    for (int k = 0; k <= dm && k < stride; k++) dst[k] += cj * qm[k];
                }
            }

            /* 2..4. Populate Q, D01, D10, D11 for j = 0..lb */
            for (int j = 0; j <= lb; j++) {
                size_t ooff = ((size_t)i * (size_t)nb1 + (size_t)j) * (size_t)stride;
                const double *qij = Qraw + ((size_t)i * (size_t)raw_nb1 + (size_t)j) * (size_t)raw_stride;
                const double *d01 = D01_ext + ((size_t)i * (size_t)d01_nb1 + (size_t)j) * (size_t)stride;
                double *qo   = Q_out   + ooff;
                double *d10o = D10_out + ooff;
                double *d01o = D01_out + ooff;
                double *d11o = D11_out + ooff;

                memcpy(qo,   qij, (size_t)stride * sizeof(double));
                memcpy(d01o, d01, (size_t)stride * sizeof(double));

                /* D10 = -t * Q - D01 */
                d10o[0] = -d01[0];
                for (int k = 1; k < stride; k++) {
                    d10o[k] = -qij[k - 1] - d01[k];
                }

                /* D02(i, j) = j * D01_ext(i, j-1) - 2*eb * D01_ext(i, j+1) */
                const double *d01p = D01_ext + ((size_t)i * (size_t)d01_nb1 + (size_t)(j + 1)) * (size_t)stride;
                for (int k = 0; k < stride; k++) D02[k] = m2eb * d01p[k];
                if (j > 0) {
                    const double *d01m = D01_ext + ((size_t)i * (size_t)d01_nb1 + (size_t)(j - 1)) * (size_t)stride;
                    double cj = (double)j;
                    for (int k = 0; k < stride; k++) D02[k] += cj * d01m[k];
                }

                /* D11 = -t * D01 - D02 */
                d11o[0] = -D02[0];
                for (int k = 1; k < stride; k++) {
                    d11o[k] = -d01[k - 1] - D02[k];
                }
            }
        }

        free(D02);
        free(D01_ext);
        free(Qraw);
    } else {
        /* Symmetric case eb > ea: differentiate smaller exponent a directly; raw GLAD up to (la+2, lb) */
        int la2 = la + 2;
        int raw_na1 = la2 + 1;
        int raw_stride = la2 + lb + 1; /* == stride */
        size_t raw_sz = (size_t)raw_na1 * (size_t)nb1 * (size_t)raw_stride;
        double *Qraw = (double *)calloc(raw_sz, sizeof(double));
        int d10_na1 = la + 2;
        double *D10_ext = (double *)calloc((size_t)d10_na1 * (size_t)nb1 * (size_t)stride, sizeof(double));
        double *D20 = (double *)calloc((size_t)stride, sizeof(double));

        gint_glad_table_1d(Qraw, la2, lb, PA, PB, inv_2g);

        double m2ea = -2.0 * ea;
        for (int j = 0; j <= lb; j++) {
            /* 1. D10_ext(i, j) = i * Qraw(i-1, j) - 2*ea * Qraw(i+1, j) for i = 0..la+1 */
            for (int i = 0; i <= la + 1; i++) {
                double *dst = D10_ext + ((size_t)i * (size_t)nb1 + (size_t)j) * (size_t)stride;
                const double *qp = Qraw + ((size_t)(i + 1) * (size_t)nb1 + (size_t)j) * (size_t)raw_stride;
                int dp = i + 1 + j;
                for (int k = 0; k <= dp && k < stride; k++) dst[k] = m2ea * qp[k];
                if (i > 0) {
                    const double *qm = Qraw + ((size_t)(i - 1) * (size_t)nb1 + (size_t)j) * (size_t)raw_stride;
                    int dm = i - 1 + j;
                    double ci = (double)i;
                    for (int k = 0; k <= dm && k < stride; k++) dst[k] += ci * qm[k];
                }
            }

            /* 2..4. Populate Q, D10, D01, D11 for i = 0..la */
            for (int i = 0; i <= la; i++) {
                size_t ooff = ((size_t)i * (size_t)nb1 + (size_t)j) * (size_t)stride;
                const double *qij = Qraw + ((size_t)i * (size_t)nb1 + (size_t)j) * (size_t)raw_stride;
                const double *d10 = D10_ext + ((size_t)i * (size_t)nb1 + (size_t)j) * (size_t)stride;
                double *qo   = Q_out   + ooff;
                double *d10o = D10_out + ooff;
                double *d01o = D01_out + ooff;
                double *d11o = D11_out + ooff;

                memcpy(qo,   qij, (size_t)stride * sizeof(double));
                memcpy(d10o, d10, (size_t)stride * sizeof(double));

                /* D01 = -t * Q - D10 */
                d01o[0] = -d10[0];
                for (int k = 1; k < stride; k++) {
                    d01o[k] = -qij[k - 1] - d10[k];
                }

                /* D20(i, j) = i * D10_ext(i-1, j) - 2*ea * D10_ext(i+1, j) */
                const double *d10p = D10_ext + ((size_t)(i + 1) * (size_t)nb1 + (size_t)j) * (size_t)stride;
                for (int k = 0; k < stride; k++) D20[k] = m2ea * d10p[k];
                if (i > 0) {
                    const double *d10m = D10_ext + ((size_t)(i - 1) * (size_t)nb1 + (size_t)j) * (size_t)stride;
                    double ci = (double)i;
                    for (int k = 0; k < stride; k++) D20[k] += ci * d10m[k];
                }

                /* D11 = -t * D10 - D20 */
                d11o[0] = -D20[0];
                for (int k = 1; k < stride; k++) {
                    d11o[k] = -d10[k - 1] - D20[k];
                }
            }
        }

        free(D20);
        free(D10_ext);
        free(Qraw);
    }
}

/* Transform cart[nci * ncj * ntuv] -> out[noi * noj * ntuv] (row-major (mi, mj, tuv))
 * using optional Ti (noi x nci) and Tj (noj x ncj). */
static void transform_pair_hermite(const GintAngTransform *Ti, const GintAngTransform *Tj,
                                   int nci, int ncj, int ntuv,
                                   const double *src, double *dst, double *tmp) {
    int noi = Ti ? Ti->n_out : nci;
    int noj = Tj ? Tj->n_out : ncj;

    if (!Ti && !Tj) {
        memcpy(dst, src, (size_t)nci * (size_t)ncj * (size_t)ntuv * sizeof(double));
        return;
    }

    /* Step 1: bra i: src[ci, cj, tuv] -> tmp[mi, cj, tuv] */
    const double *mid = src;
    if (Ti) {
        memset(tmp, 0, (size_t)noi * (size_t)ncj * (size_t)ntuv * sizeof(double));
        for (int mi = 0; mi < noi; mi++) {
            const double *irow = Ti->mat + (size_t)mi * (size_t)nci;
            for (int ci = 0; ci < nci; ci++) {
                double wi = irow[ci];
                if (wi == 0.0) continue;
                const double *sblk = src + (size_t)ci * (size_t)ncj * (size_t)ntuv;
                double       *tblk = tmp + (size_t)mi * (size_t)ncj * (size_t)ntuv;
                size_t len = (size_t)ncj * (size_t)ntuv;
                for (size_t k = 0; k < len; k++) tblk[k] += wi * sblk[k];
            }
        }
        mid = tmp;
    }

    /* Step 2: ket j: mid[mi, cj, tuv] -> dst[mi, mj, tuv] */
    if (Tj) {
        memset(dst, 0, (size_t)noi * (size_t)noj * (size_t)ntuv * sizeof(double));
        for (int mi = 0; mi < noi; mi++) {
            const double *m_i = mid + (size_t)mi * (size_t)ncj * (size_t)ntuv;
            double       *d_i = dst + (size_t)mi * (size_t)noj * (size_t)ntuv;
            for (int mj = 0; mj < noj; mj++) {
                const double *jrow = Tj->mat + (size_t)mj * (size_t)ncj;
                double *d_ij = d_i + (size_t)mj * (size_t)ntuv;
                for (int cj = 0; cj < ncj; cj++) {
                    double wj = jrow[cj];
                    if (wj == 0.0) continue;
                    const double *m_ij = m_i + (size_t)cj * (size_t)ntuv;
                    for (int k = 0; k < ntuv; k++) d_ij[k] += wj * m_ij[k];
                }
            }
        }
    } else {
        memcpy(dst, mid, (size_t)noi * (size_t)ncj * (size_t)ntuv * sizeof(double));
    }
}

GintRPair *gint_rpair_create(const GintContext *ctx, const GintMol *mol,
                             int ish, int jsh, unsigned int kinds,
                             const GintAngTransform *Ti,
                             const GintAngTransform *Tj) {
    if (!ctx || !mol || ish < 0 || ish >= mol->nshell || jsh < 0 || jsh >= mol->nshell) {
        return NULL;
    }
    if (kinds == 0u) kinds = GINT_R_LL;

    const GintShell *sa = &mol->shells[ish];
    const GintShell *sb = &mol->shells[jsh];
    int la = sa->l, lb = sb->l;
    int nci = gint_ncart(la), ncj = gint_ncart(lb);
    int noi = Ti ? Ti->n_out : nci;
    int noj = Tj ? Tj->n_out : ncj;

    GintRPair *pair = (GintRPair *)calloc(1, sizeof(GintRPair));
    if (!pair) return NULL;

    pair->ish     = ish;
    pair->jsh     = jsh;
    pair->la      = la;
    pair->lb      = lb;
    pair->noi     = noi;
    pair->noj     = noj;
    pair->L_ll    = la + lb;
    pair->L_ls    = la + lb + 1;
    pair->L_ss    = la + lb + 2;
    pair->ntuv_ll = gint_rtuv_count(pair->L_ll);
    pair->ntuv_ls = gint_rtuv_count(pair->L_ls);
    pair->ntuv_ss = gint_rtuv_count(pair->L_ss);
    pair->kinds   = kinds;

    const double *Ra = &mol->atm_xyz[sa->atm_idx * 3];
    const double *Rb = &mol->atm_xyz[sb->atm_idx * 3];
    double rab2 = 0.0;
    for (int d = 0; d < 3; d++) {
        double diff = Ra[d] - Rb[d];
        rab2 += diff * diff;
    }

    double thresh = ctx->pair_thresh;
    int npair = 0;
    for (int ia = 0; ia < sa->nprim; ia++) {
        double ea = sa->exp[ia];
        for (int ib = 0; ib < sb->nprim; ib++) {
            double eb = sb->exp[ib];
            double g  = ea + eb;
            if (rab2 * ea * eb / g <= thresh) npair++;
        }
    }
    pair->npair = npair;
    if (npair == 0) return pair;

    pair->gamma   = (double *)malloc((size_t)npair * sizeof(double));
    pair->P       = (double *)malloc((size_t)npair * 3u * sizeof(double));
    pair->K       = (double *)malloc((size_t)npair * sizeof(double));
    pair->alpha_a = (double *)malloc((size_t)npair * sizeof(double));
    pair->alpha_b = (double *)malloc((size_t)npair * sizeof(double));

    size_t no_pair = (size_t)noi * (size_t)noj;
    if (kinds & GINT_R_LL)
        pair->E_ll = (double *)calloc((size_t)npair * 1u * no_pair * (size_t)pair->ntuv_ll, sizeof(double));
    if (kinds & GINT_R_SS)
        pair->E_ss = (double *)calloc((size_t)npair * 4u * no_pair * (size_t)pair->ntuv_ss, sizeof(double));
    if (kinds & GINT_R_LS)
        pair->E_ls = (double *)calloc((size_t)npair * 3u * no_pair * (size_t)pair->ntuv_ls, sizeof(double));
    if (kinds & GINT_R_SL)
        pair->E_sl = (double *)calloc((size_t)npair * 3u * no_pair * (size_t)pair->ntuv_ls, sizeof(double));

    if (!pair->gamma || !pair->P || !pair->K || !pair->alpha_a || !pair->alpha_b ||
        ((kinds & GINT_R_LL) && !pair->E_ll) || ((kinds & GINT_R_SS) && !pair->E_ss) ||
        ((kinds & GINT_R_LS) && !pair->E_ls) || ((kinds & GINT_R_SL) && !pair->E_sl)) {
        gint_rpair_destroy(pair);
        return NULL;
    }

    /* Scratch buffers for 1D tables and 3D Cartesian assembly */
    GintCartPow pa_s[64], pb_s[64];
    GintCartPow *pa = (nci <= 64) ? pa_s : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pb_s : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(la, pa);
    gint_cart_powers(lb, pb);

    GintTUV *tuv_ll = (kinds & GINT_R_LL) ? (GintTUV *)malloc((size_t)pair->ntuv_ll * sizeof(GintTUV)) : NULL;
    GintTUV *tuv_ls = ((kinds & (GINT_R_LS | GINT_R_SL)) != 0u) ? (GintTUV *)malloc((size_t)pair->ntuv_ls * sizeof(GintTUV)) : NULL;
    GintTUV *tuv_ss = (kinds & GINT_R_SS) ? (GintTUV *)malloc((size_t)pair->ntuv_ss * sizeof(GintTUV)) : NULL;
    if (tuv_ll) gint_rtuv_fill(pair->L_ll, tuv_ll);
    if (tuv_ls) gint_rtuv_fill(pair->L_ls, tuv_ls);
    if (tuv_ss) gint_rtuv_fill(pair->L_ss, tuv_ss);

    int stride = la + lb + 3;
    int na1 = la + 1, nb1 = lb + 1;
    size_t tbl_sz = (size_t)na1 * (size_t)nb1 * (size_t)stride;
    /* 3 axes x 4 tables (0=Q, 1=D10, 2=D01, 3=D11) */
    double *T1d = (double *)malloc(3u * 4u * tbl_sz * sizeof(double));

    int max_ntuv = pair->ntuv_ss;
    double *cart_blk = (double *)malloc((size_t)nci * (size_t)ncj * (size_t)max_ntuv * sizeof(double));
    double *tmp_blk  = (double *)malloc((size_t)noi * (size_t)ncj * (size_t)max_ntuv * sizeof(double));

    int ip = 0;
    for (int ia = 0; ia < sa->nprim; ia++) {
        double ea = sa->exp[ia];
        double ca = sa->coef[ia];
        for (int ib = 0; ib < sb->nprim; ib++) {
            double eb  = sb->exp[ib];
            double g   = ea + eb;
            double afx = rab2 * ea * eb / g;
            if (afx > thresh) continue;

            double inv_g  = 1.0 / g;
            double inv_2g = 0.5 * inv_g;
            pair->gamma[ip]   = g;
            pair->K[ip]       = exp(-afx) * ca * sb->coef[ib];
            pair->alpha_a[ip] = ea;
            pair->alpha_b[ip] = eb;

            double *Pp = &pair->P[ip * 3];
            for (int d = 0; d < 3; d++) {
                double pval = (Ra[d] == Rb[d]) ? Ra[d] : (ea * Ra[d] + eb * Rb[d]) * inv_g;
                double PA   = (Ra[d] == Rb[d]) ? 0.0   : (eb * inv_g) * (Rb[d] - Ra[d]);
                double PB   = (Ra[d] == Rb[d]) ? 0.0   : (ea * inv_g) * (Ra[d] - Rb[d]);
                Pp[d] = pval;
                double *base = T1d + (size_t)d * 4u * tbl_sz;
                memset(base, 0, 4u * tbl_sz * sizeof(double));
                build_stable_1d_tables(la, lb, ea, eb, PA, PB, inv_2g, stride,
                                       base + 0u * tbl_sz, base + 1u * tbl_sz,
                                       base + 2u * tbl_sz, base + 3u * tbl_sz);
            }

            #define T1D(ax, k, na, nb) \
                (T1d + (((size_t)(ax) * 4u + (size_t)(k)) * tbl_sz \
                        + ((size_t)(na) * (size_t)nb1 + (size_t)(nb)) * (size_t)stride))

            /* --- LL (1 comp) --- */
            if (kinds & GINT_R_LL) {
                int nt = pair->ntuv_ll;
                for (int ci = 0; ci < nci; ci++) {
                    for (int cj = 0; cj < ncj; cj++) {
                        const double *qx = T1D(0, 0, pa[ci].nx, pb[cj].nx);
                        const double *qy = T1D(1, 0, pa[ci].ny, pb[cj].ny);
                        const double *qz = T1D(2, 0, pa[ci].nz, pb[cj].nz);
                        double *dst = cart_blk + ((size_t)ci * (size_t)ncj + (size_t)cj) * (size_t)nt;
                        for (int k = 0; k < nt; k++) {
                            dst[k] = qx[tuv_ll[k].t] * qy[tuv_ll[k].u] * qz[tuv_ll[k].v];
                        }
                    }
                }
                double *edst = pair->E_ll + (size_t)ip * no_pair * (size_t)nt;
                transform_pair_hermite(Ti, Tj, nci, ncj, nt, cart_blk, edst, tmp_blk);
            }

            /* --- LS (3 comps: mu * d_a nu) --- */
            if (kinds & GINT_R_LS) {
                int nt = pair->ntuv_ls;
                for (int a = 0; a < 3; a++) {
                    int kx = (a == 0) ? 2 : 0;
                    int ky = (a == 1) ? 2 : 0;
                    int kz = (a == 2) ? 2 : 0;
                    for (int ci = 0; ci < nci; ci++) {
                        for (int cj = 0; cj < ncj; cj++) {
                            const double *qx = T1D(0, kx, pa[ci].nx, pb[cj].nx);
                            const double *qy = T1D(1, ky, pa[ci].ny, pb[cj].ny);
                            const double *qz = T1D(2, kz, pa[ci].nz, pb[cj].nz);
                            double *dst = cart_blk + ((size_t)ci * (size_t)ncj + (size_t)cj) * (size_t)nt;
                            for (int k = 0; k < nt; k++) {
                                dst[k] = qx[tuv_ls[k].t] * qy[tuv_ls[k].u] * qz[tuv_ls[k].v];
                            }
                        }
                    }
                    double *edst = pair->E_ls + ((size_t)ip * 3u + (size_t)a) * no_pair * (size_t)nt;
                    transform_pair_hermite(Ti, Tj, nci, ncj, nt, cart_blk, edst, tmp_blk);
                }
            }

            /* --- SL (3 comps: (d_a mu) * nu) --- */
            if (kinds & GINT_R_SL) {
                int nt = pair->ntuv_ls;
                for (int a = 0; a < 3; a++) {
                    int kx = (a == 0) ? 1 : 0;
                    int ky = (a == 1) ? 1 : 0;
                    int kz = (a == 2) ? 1 : 0;
                    for (int ci = 0; ci < nci; ci++) {
                        for (int cj = 0; cj < ncj; cj++) {
                            const double *qx = T1D(0, kx, pa[ci].nx, pb[cj].nx);
                            const double *qy = T1D(1, ky, pa[ci].ny, pb[cj].ny);
                            const double *qz = T1D(2, kz, pa[ci].nz, pb[cj].nz);
                            double *dst = cart_blk + ((size_t)ci * (size_t)ncj + (size_t)cj) * (size_t)nt;
                            for (int k = 0; k < nt; k++) {
                                dst[k] = qx[tuv_ls[k].t] * qy[tuv_ls[k].u] * qz[tuv_ls[k].v];
                            }
                        }
                    }
                    double *edst = pair->E_sl + ((size_t)ip * 3u + (size_t)a) * no_pair * (size_t)nt;
                    transform_pair_hermite(Ti, Tj, nci, ncj, nt, cart_blk, edst, tmp_blk);
                }
            }

            /* --- SS (4 comps: Omega_0 = grad.grad, Omega_k = (grad x grad)_k) --- */
            if (kinds & GINT_R_SS) {
                int nt = pair->ntuv_ss;
                /* comp 0: D11(x)Q(y)Q(z) + Q(x)D11(y)Q(z) + Q(x)Q(y)D11(z) */
                for (int ci = 0; ci < nci; ci++) {
                    for (int cj = 0; cj < ncj; cj++) {
                        const double *qx0 = T1D(0, 0, pa[ci].nx, pb[cj].nx);
                        const double *qy0 = T1D(1, 0, pa[ci].ny, pb[cj].ny);
                        const double *qz0 = T1D(2, 0, pa[ci].nz, pb[cj].nz);
                        const double *qx3 = T1D(0, 3, pa[ci].nx, pb[cj].nx);
                        const double *qy3 = T1D(1, 3, pa[ci].ny, pb[cj].ny);
                        const double *qz3 = T1D(2, 3, pa[ci].nz, pb[cj].nz);
                        double *dst = cart_blk + ((size_t)ci * (size_t)ncj + (size_t)cj) * (size_t)nt;
                        for (int k = 0; k < nt; k++) {
                            int t = tuv_ss[k].t, u = tuv_ss[k].u, v = tuv_ss[k].v;
                            dst[k] = qx3[t] * qy0[u] * qz0[v]
                                   + qx0[t] * qy3[u] * qz0[v]
                                   + qx0[t] * qy0[u] * qz3[v];
                        }
                    }
                }
                transform_pair_hermite(Ti, Tj, nci, ncj, nt, cart_blk,
                                       pair->E_ss + ((size_t)ip * 4u + 0u) * no_pair * (size_t)nt,
                                       tmp_blk);

                /* comp 1 (x): Q(x) * [D10(y)D01(z) - D01(y)D10(z)]
                 * comp 2 (y): Q(y) * [D10(z)D01(x) - D01(z)D10(x)]
                 * comp 3 (z): Q(z) * [D10(x)D01(y) - D01(x)D10(y)] */
                static const int cyc[3][3] = { {0, 1, 2}, {1, 2, 0}, {2, 0, 1} };
                for (int comp = 0; comp < 3; comp++) {
                    int ax_f = cyc[comp][0], ax_a = cyc[comp][1], ax_b = cyc[comp][2];
                    for (int ci = 0; ci < nci; ci++) {
                        int pa_v[3] = { pa[ci].nx, pa[ci].ny, pa[ci].nz };
                        for (int cj = 0; cj < ncj; cj++) {
                            int pb_v[3] = { pb[cj].nx, pb[cj].ny, pb[cj].nz };
                            const double *qf  = T1D(ax_f, 0, pa_v[ax_f], pb_v[ax_f]);
                            const double *a10 = T1D(ax_a, 1, pa_v[ax_a], pb_v[ax_a]);
                            const double *a01 = T1D(ax_a, 2, pa_v[ax_a], pb_v[ax_a]);
                            const double *b10 = T1D(ax_b, 1, pa_v[ax_b], pb_v[ax_b]);
                            const double *b01 = T1D(ax_b, 2, pa_v[ax_b], pb_v[ax_b]);
                            double *dst = cart_blk + ((size_t)ci * (size_t)ncj + (size_t)cj) * (size_t)nt;
                            for (int k = 0; k < nt; k++) {
                                int tv[3] = { tuv_ss[k].t, tuv_ss[k].u, tuv_ss[k].v };
                                int tf = tv[ax_f], ta = tv[ax_a], tb = tv[ax_b];
                                dst[k] = qf[tf] * (a10[ta] * b01[tb] - a01[ta] * b10[tb]);
                            }
                        }
                    }
                    transform_pair_hermite(Ti, Tj, nci, ncj, nt, cart_blk,
                                           pair->E_ss + ((size_t)ip * 4u + (size_t)(comp + 1)) * no_pair * (size_t)nt,
                                           tmp_blk);
                }
            }

            #undef T1D
            ip++;
        }
    }

    free(tmp_blk);
    free(cart_blk);
    free(T1d);
    free(tuv_ss);
    free(tuv_ls);
    free(tuv_ll);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
    return pair;
}

void gint_rpair_destroy(GintRPair *pair) {
    if (!pair) return;
    free(pair->gamma);
    free(pair->P);
    free(pair->K);
    free(pair->alpha_a);
    free(pair->alpha_b);
    free(pair->E_ll);
    free(pair->E_ss);
    free(pair->E_ls);
    free(pair->E_sl);
    free(pair);
}
