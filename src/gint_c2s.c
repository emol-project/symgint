/*
 * ============================================================================
 * gint_c2s.c  --  Analytical Cartesian-to-Real-Spherical-Harmonic transforms
 * ============================================================================
 * Dynamically generates exact real solid harmonic expansion coefficients for
 * ANY angular momentum l >= 0 on bare Cartesian monomials x^a y^b z^c:
 *
 *   r^l * S_{l,m}(theta, phi) = sum_{a+b+c=l} C_{l,m; a,b,c} x^a y^b z^c
 *
 * Normalized so int |S_{l,m}(Omega)|^2 dOmega = 1, matching libcint / PySCF /
 * EMOL phase and sign conventions (no Condon-Shortley (-1)^m factor).
 *
 * Ordering options:
 *   GINT_SPH_LIBCINT: l=1 -> (px, py, pz); l!=1 -> m = -l, -l+1, ..., +l
 *   GINT_SPH_STD_M  : all l >= 0 -> strictly m = -l, -l+1, ..., +l
 *
 * Abstracted as GintAngTransform so future linear-molecule (complex e^{im phi}
 * or cylindrical) and high-symmetry SALC transforms plug into the same layer.
 * ============================================================================
 */
#include "gint.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static int find_cart_idx(const GintCartPow *cl, int ncart, int ax, int ay, int az) {
    for (int i = 0; i < ncart; i++) {
        if (cl[i].nx == ax && cl[i].ny == ay && cl[i].nz == az) return i;
    }
    return -1;
}

/* Fill one row mat_row[0..ncart-1] for real solid harmonic (l, m) */
static void fill_solid_harmonic_row(const GintContext *ctx, int l, int m,
                                    const GintCartPow *cl, int ncart,
                                    double *row) {
    memset(row, 0, (size_t)ncart * sizeof(double));
    const double *fact = ctx->fact;
    int am = (m >= 0) ? m : -m;

    double pref = sqrt(((double)(2 * l + 1) / (4.0 * M_PI))
                       * (am > 0 ? 2.0 : 1.0)
                       * (fact[l - am] / fact[l + am]))
                / ldexp(1.0, l); /* divide by 2^l */

    int max_t = (l - am) / 2;
    for (int t = 0; t <= max_t; t++) {
        double sgn_t = (t & 1) ? -1.0 : 1.0;
        double c_t   = sgn_t * fact[2 * l - 2 * t]
                     / (fact[t] * fact[l - t] * fact[l - 2 * t - am]);
        int az0 = l - 2 * t - am;

        /* Expand r^{2t} = (x^2 + y^2 + z^2)^t */
        for (int u = 0; u <= t; u++) {
            for (int v = 0; v <= t - u; v++) {
                int w = t - u - v;
                double c_uvw = c_t * fact[t] / (fact[u] * fact[v] * fact[w]);

                if (m >= 0) {
                    /* rho^am cos(am phi) = sum_{j=0}^{am/2} (-1)^j C(am, 2j) x^{am-2j} y^{2j} */
                    for (int j = 0; j <= am / 2; j++) {
                        double sgn_j = (j & 1) ? -1.0 : 1.0;
                        double c_j = c_uvw * sgn_j * fact[am]
                                   / (fact[2 * j] * fact[am - 2 * j]);
                        int ax = 2 * u + (am - 2 * j);
                        int ay = 2 * v + 2 * j;
                        int az = 2 * w + az0;
                        int idx = find_cart_idx(cl, ncart, ax, ay, az);
                        if (idx >= 0) row[idx] += pref * c_j;
                    }
                } else {
                    /* rho^am sin(am phi) = sum_{j=0}^{(am-1)/2} (-1)^j C(am, 2j+1) x^{am-2j-1} y^{2j+1} */
                    for (int j = 0; j <= (am - 1) / 2; j++) {
                        double sgn_j = (j & 1) ? -1.0 : 1.0;
                        double c_j = c_uvw * sgn_j * fact[am]
                                   / (fact[2 * j + 1] * fact[am - 2 * j - 1]);
                        int ax = 2 * u + (am - 2 * j - 1);
                        int ay = 2 * v + (2 * j + 1);
                        int az = 2 * w + az0;
                        int idx = find_cart_idx(cl, ncart, ax, ay, az);
                        if (idx >= 0) row[idx] += pref * c_j;
                    }
                }
            }
        }
    }
}

int gint_c2s_build(const GintContext *ctx, int l, GintSphOrder order,
                   GintAngTransform *out) {
    int ncart = gint_ncart(l);
    int nout  = gint_nsph(l);

    out->l       = l;
    out->n_cart  = ncart;
    out->n_out   = nout;
    out->mat     = (double *)calloc((size_t)nout * (size_t)ncart, sizeof(double));
    out->m_label = (int    *)calloc((size_t)nout, sizeof(int));
    if (!out->mat || !out->m_label) {
        free(out->mat);
        free(out->m_label);
        out->mat = NULL;
        out->m_label = NULL;
        return -1;
    }

    GintCartPow *cl = (GintCartPow *)malloc((size_t)ncart * sizeof(GintCartPow));
    if (!cl) return -1;
    gint_cart_powers(l, cl);

    if (l == 1 && order == GINT_SPH_LIBCINT) {
        /* libcint / PySCF / EMOL convention for p-shell: px(m=+1), py(m=-1), pz(m=0) */
        static const int m_p[3] = { +1, -1, 0 };
        for (int row = 0; row < 3; row++) {
            out->m_label[row] = m_p[row];
            fill_solid_harmonic_row(ctx, 1, m_p[row], cl, ncart,
                                    out->mat + (size_t)row * (size_t)ncart);
        }
    } else if (order == GINT_SPH_LEANFS) {
        /* LeanFS SE 24.1 convention: m = 0, +1 (1c), -1 (1s), +2 (2c), -2 (2s), ... */
        int row = 0;
        out->m_label[row] = 0;
        fill_solid_harmonic_row(ctx, l, 0, cl, ncart,
                                out->mat + (size_t)row * (size_t)ncart);
        row++;
        for (int m = 1; m <= l; m++) {
            out->m_label[row] = +m;
            fill_solid_harmonic_row(ctx, l, +m, cl, ncart,
                                    out->mat + (size_t)row * (size_t)ncart);
            row++;
            out->m_label[row] = -m;
            fill_solid_harmonic_row(ctx, l, -m, cl, ncart,
                                    out->mat + (size_t)row * (size_t)ncart);
            row++;
        }
    } else {
        for (int row = 0; row < nout; row++) {
            int m = -l + row;
            out->m_label[row] = m;
            fill_solid_harmonic_row(ctx, l, m, cl, ncart,
                                    out->mat + (size_t)row * (size_t)ncart);
        }
    }

    free(cl);
    return 0;
}

void gint_ang_transform_free(GintAngTransform *tr) {
    if (!tr) return;
    free(tr->mat);
    free(tr->m_label);
    tr->mat     = NULL;
    tr->m_label = NULL;
}

const GintAngTransform *gint_get_c2s(const GintContext *ctx, int l, GintSphOrder order) {
    if (!ctx || l < 0 || l > ctx->max_l) return NULL;
    if (order == GINT_SPH_STD_M)  return &ctx->c2s_std_m[l];
    if (order == GINT_SPH_LEANFS) return &ctx->c2s_leanfs[l];
    return &ctx->c2s_libcint[l];
}

/* dst(n_out, ncols) = T(n_out, n_cart) * src(n_cart, ncols), both column-major */
void gint_ang_transform_left(const GintAngTransform *T, int ncols,
                             const double *src, double *dst) {
    int nc = T->n_cart;
    int no = T->n_out;
    const double *mat = T->mat;

    for (int col = 0; col < ncols; col++) {
        const double *scol = src + (size_t)col * (size_t)nc;
        double       *dcol = dst + (size_t)col * (size_t)no;
        for (int m = 0; m < no; m++) {
            const double *mrow = mat + (size_t)m * (size_t)nc;
            double sum = 0.0;
            for (int c = 0; c < nc; c++) {
                sum += mrow[c] * scol[c];
            }
            dcol[m] = sum;
        }
    }
}

/* Transform 1E block (nci x ncj) -> (noi x noj), column-major */
void gint_ang_transform_1e(const GintAngTransform *Ti, const GintAngTransform *Tj,
                           const double *src, double *dst) {
    int ncj = Tj->n_cart;
    int noi = Ti->n_out,  noj = Tj->n_out;

    double tmp_stack[256];
    size_t tmp_sz = (size_t)noi * (size_t)ncj;
    double *tmp = (tmp_sz <= 256) ? tmp_stack : (double *)malloc(tmp_sz * sizeof(double));

    /* Step 1: transform bra i -> tmp(noi, ncj) */
    gint_ang_transform_left(Ti, ncj, src, tmp);

    /* Step 2: transform ket j -> dst(noi, noj): dst[mj*noi + mi] = sum_cj Tj[mj,cj]*tmp[cj*noi + mi] */
    for (int mj = 0; mj < noj; mj++) {
        const double *jrow = Tj->mat + (size_t)mj * (size_t)ncj;
        double *dcol = dst + (size_t)mj * (size_t)noi;
        for (int mi = 0; mi < noi; mi++) dcol[mi] = 0.0;
        for (int cj = 0; cj < ncj; cj++) {
            double w = jrow[cj];
            if (w == 0.0) continue;
            const double *tcol = tmp + (size_t)cj * (size_t)noi;
            for (int mi = 0; mi < noi; mi++) {
                dcol[mi] += w * tcol[mi];
            }
        }
    }

    if (tmp != tmp_stack) free(tmp);
}

/* Transform 2E block (nci x ncj x nck x ncl) -> (noi x noj x nok x nol), col-major */
void gint_ang_transform_2e(const GintAngTransform *Ti, const GintAngTransform *Tj,
                           const GintAngTransform *Tk, const GintAngTransform *Tl,
                           const double *src, double *dst) {
    int ncj = Tj->n_cart, nck = Tk->n_cart, ncl = Tl->n_cart;
    int noi = Ti->n_out,  noj = Tj->n_out,  nok = Tk->n_out,  nol = Tl->n_out;

    size_t sz1 = (size_t)noi * (size_t)ncj * (size_t)nck * (size_t)ncl;
    size_t sz2 = (size_t)noi * (size_t)noj * (size_t)nck * (size_t)ncl;
    size_t sz3 = (size_t)noi * (size_t)noj * (size_t)nok * (size_t)ncl;

    double *w1 = (double *)malloc(sz1 * sizeof(double));
    double *w2 = (double *)malloc(sz2 * sizeof(double));
    double *w3 = (double *)malloc(sz3 * sizeof(double));

    /* Step 1: index i (fastest): (nci, ncj*nck*ncl) -> w1(noi, ncj*nck*ncl) */
    gint_ang_transform_left(Ti, ncj * nck * ncl, src, w1);

    /* Step 2: index j: w1(noi, ncj, nck*ncl) -> w2(noi, noj, nck*ncl) */
    int nkl_c = nck * ncl;
    for (int kl = 0; kl < nkl_c; kl++) {
        const double *in_blk  = w1 + (size_t)kl * (size_t)(noi * ncj);
        double       *out_blk = w2 + (size_t)kl * (size_t)(noi * noj);
        memset(out_blk, 0, (size_t)(noi * noj) * sizeof(double));
        for (int mj = 0; mj < noj; mj++) {
            const double *jrow = Tj->mat + (size_t)mj * (size_t)ncj;
            double *dcol = out_blk + (size_t)mj * (size_t)noi;
            for (int cj = 0; cj < ncj; cj++) {
                double w = jrow[cj];
                if (w == 0.0) continue;
                const double *scol = in_blk + (size_t)cj * (size_t)noi;
                for (int mi = 0; mi < noi; mi++) dcol[mi] += w * scol[mi];
            }
        }
    }

    /* Step 3: index k: w2(noi*noj, nck, ncl) -> w3(noi*noj, nok, ncl) */
    int nij_o = noi * noj;
    for (int cl = 0; cl < ncl; cl++) {
        const double *in_blk  = w2 + (size_t)cl * (size_t)(nij_o * nck);
        double       *out_blk = w3 + (size_t)cl * (size_t)(nij_o * nok);
        memset(out_blk, 0, (size_t)(nij_o * nok) * sizeof(double));
        for (int mk = 0; mk < nok; mk++) {
            const double *krow = Tk->mat + (size_t)mk * (size_t)nck;
            double *dcol = out_blk + (size_t)mk * (size_t)nij_o;
            for (int ck = 0; ck < nck; ck++) {
                double w = krow[ck];
                if (w == 0.0) continue;
                const double *scol = in_blk + (size_t)ck * (size_t)nij_o;
                for (int ij = 0; ij < nij_o; ij++) dcol[ij] += w * scol[ij];
            }
        }
    }

    /* Step 4: index l: w3(noi*noj*nok, ncl) -> dst(noi*noj*nok, nol) */
    int nijk_o = nij_o * nok;
    memset(dst, 0, (size_t)nijk_o * (size_t)nol * sizeof(double));
    for (int ml = 0; ml < nol; ml++) {
        const double *lrow = Tl->mat + (size_t)ml * (size_t)ncl;
        double *dcol = dst + (size_t)ml * (size_t)nijk_o;
        for (int cl = 0; cl < ncl; cl++) {
            double w = lrow[cl];
            if (w == 0.0) continue;
            const double *scol = w3 + (size_t)cl * (size_t)nijk_o;
            for (int ijk = 0; ijk < nijk_o; ijk++) dcol[ijk] += w * scol[ijk];
        }
    }

    free(w3);
    free(w2);
    free(w1);
}
