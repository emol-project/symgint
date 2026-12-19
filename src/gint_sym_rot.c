/*
 * ============================================================================
 * gint_sym_rot.c  --  LeanFS real spherical harmonics & SO(3)/O(3) rotations
 * ============================================================================
 * References:
 *   - [LeanFS SE 24.1]  Real spherical harmonics in order m = 0, 1c, 1s, ...
 *   - [LeanFS SE 16.4]  Real harmonic rotation matrix R^(l)(A) satisfying
 *                       Y_l(A^T r) = Y_l(r) R^(l)(A) for any A in O(3).
 *
 * Separating this module from gint_sym_orb.c keeps geometric / angular
 * rotation logic independent of SALC projection and orbital-shell construction.
 * ============================================================================
 */
#include "gint_sym.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * 1. LeanFS-ordered real spherical harmonics [LeanFS SE 24.1]
 *    Order: m = 0, +1 (1c), -1 (1s), +2 (2c), -2 (2s), ... (l=1: z, x, y)
 *    Reorders GINT_SPH_STD_M (whose signs & norms match real_harmonics.json
 *    to 1.8e-15 for all l <= 6).
 * ============================================================================ */
int gint_sym_c2s_build(const GintContext *ctx, int l, GintAngTransform *out) {
    const GintAngTransform *std = gint_get_c2s(ctx, l, GINT_SPH_STD_M);
    if (!std) return -1;

    int nc = std->n_cart;
    int ns = std->n_out; /* 2*l + 1 */
    out->l       = l;
    out->n_cart  = nc;
    out->n_out   = ns;
    out->mat     = (double *)malloc((size_t)ns * (size_t)nc * sizeof(double));
    out->m_label = (int    *)malloc((size_t)ns * sizeof(int));
    if (!out->mat || !out->m_label) {
        free(out->mat);
        free(out->m_label);
        out->mat     = NULL;
        out->m_label = NULL;
        return -1;
    }

    /* Row 0 -> m = 0 (index l in STD_M); then for m=1..l: +m (c), -m (s) */
    int row = 0;
    out->m_label[row] = 0;
    memcpy(out->mat + (size_t)row * (size_t)nc,
           std->mat + (size_t)l   * (size_t)nc, (size_t)nc * sizeof(double));
    row++;
    for (int m = 1; m <= l; m++) {
        out->m_label[row] = +m;
        memcpy(out->mat + (size_t)row     * (size_t)nc,
               std->mat + (size_t)(l + m) * (size_t)nc, (size_t)nc * sizeof(double));
        row++;
        out->m_label[row] = -m;
        memcpy(out->mat + (size_t)row     * (size_t)nc,
               std->mat + (size_t)(l - m) * (size_t)nc, (size_t)nc * sizeof(double));
        row++;
    }
    return 0;
}

/* ============================================================================
 * 2. Real harmonic rotation matrix R^(l)(A) satisfying Y_l(A^T r) = Y_l(r) R
 *    [LeanFS SE 16.4]
 * ============================================================================ */

/* Deterministic unit vectors on S^2 (golden spiral + phase offset) */
static void make_sphere_samples(int nsamp, double *u) {
    const double ga = 2.39996322972865332223; /* pi * (3 - sqrt(5)) */
    for (int i = 0; i < nsamp; i++) {
        double z   = 1.0 - 2.0 * ((double)i + 0.5) / (double)nsamp;
        double rad = sqrt(fmax(0.0, 1.0 - z * z));
        double phi = ga * (double)i + 0.173;
        u[i * 3 + 0] = rad * cos(phi);
        u[i * 3 + 1] = rad * sin(phi);
        u[i * 3 + 2] = z;
    }
}

/* Evaluate Y_l(r_p) for p=0..nsamp-1 -> out[p * ns + m] (row-major) */
static void eval_yl_batch(const GintAngTransform *T, int nsamp,
                          const double *pts, double *out) {
    int l  = T->l;
    int nc = T->n_cart;
    int ns = T->n_out;
    GintCartPow pw_stack[64];
    GintCartPow *pw = (nc <= 64)
        ? pw_stack
        : (GintCartPow *)malloc((size_t)nc * sizeof(GintCartPow));
    gint_cart_powers(l, pw);

    double mono_stack[64];
    double *mono = (nc <= 64)
        ? mono_stack
        : (double *)malloc((size_t)nc * sizeof(double));

    double xp_s[32], yp_s[32], zp_s[32];
    double *xp = (l < 32) ? xp_s : (double *)malloc((size_t)(l + 1) * sizeof(double));
    double *yp = (l < 32) ? yp_s : (double *)malloc((size_t)(l + 1) * sizeof(double));
    double *zp = (l < 32) ? zp_s : (double *)malloc((size_t)(l + 1) * sizeof(double));

    for (int p = 0; p < nsamp; p++) {
        double x = pts[p * 3 + 0];
        double y = pts[p * 3 + 1];
        double z = pts[p * 3 + 2];
        xp[0] = yp[0] = zp[0] = 1.0;
        for (int k = 1; k <= l; k++) {
            xp[k] = xp[k - 1] * x;
            yp[k] = yp[k - 1] * y;
            zp[k] = zp[k - 1] * z;
        }
        for (int c = 0; c < nc; c++) {
            mono[c] = xp[pw[c].nx] * yp[pw[c].ny] * zp[pw[c].nz];
        }
        double *orow = out + (size_t)p * (size_t)ns;
        for (int m = 0; m < ns; m++) {
            const double *trow = T->mat + (size_t)m * (size_t)nc;
            double sum = 0.0;
            for (int c = 0; c < nc; c++) sum += trow[c] * mono[c];
            orow[m] = sum;
        }
    }

    if (xp != xp_s) free(xp);
    if (yp != yp_s) free(yp);
    if (zp != zp_s) free(zp);
    if (mono != mono_stack) free(mono);
    if (pw   != pw_stack)   free(pw);
}

/* Compute (2l+1) x (2l+1) matrix R (row-major) such that Y_l(A^T r) = Y_l(r) R */
int gint_sym_yl_rot(const GintAngTransform *T, const double A[9], double *R) {
    int d = T->n_out;
    if (d == 1) {
        R[0] = 1.0;
        return 0;
    }

    int nsamp = (4 * d > 48) ? (4 * d) : 48;
    double *u   = (double *)malloc((size_t)nsamp * 3u * sizeof(double));
    double *uA  = (double *)malloc((size_t)nsamp * 3u * sizeof(double));
    double *Y   = (double *)malloc((size_t)nsamp * (size_t)d * sizeof(double));
    double *YA  = (double *)malloc((size_t)nsamp * (size_t)d * sizeof(double));
    double *G   = (double *)calloc((size_t)d * (size_t)d, sizeof(double));
    double *RHS = (double *)calloc((size_t)d * (size_t)d, sizeof(double));

    make_sphere_samples(nsamp, u);
    /* uA[p] = A^T * u[p] (same as u @ A in row-vector notation) */
    for (int p = 0; p < nsamp; p++) {
        double x = u[p * 3 + 0];
        double y = u[p * 3 + 1];
        double z = u[p * 3 + 2];
        uA[p * 3 + 0] = A[0] * x + A[3] * y + A[6] * z;
        uA[p * 3 + 1] = A[1] * x + A[4] * y + A[7] * z;
        uA[p * 3 + 2] = A[2] * x + A[5] * y + A[8] * z;
    }

    eval_yl_batch(T, nsamp, u,  Y);
    eval_yl_batch(T, nsamp, uA, YA);

    /* Normal equations: (Y^T Y) R = Y^T YA */
    for (int p = 0; p < nsamp; p++) {
        const double *yp  = Y  + (size_t)p * (size_t)d;
        const double *yap = YA + (size_t)p * (size_t)d;
        for (int i = 0; i < d; i++) {
            double yi = yp[i];
            for (int j = 0; j < d; j++) {
                G[i * d + j]   += yi * yp[j];
                RHS[i * d + j] += yi * yap[j];
            }
        }
    }

    int rc = gint_sym_solve(d, d, G, RHS, R);
    free(RHS);
    free(G);
    free(YA);
    free(Y);
    free(uA);
    free(u);
    return rc;
}
