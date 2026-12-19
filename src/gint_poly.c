/*
 * ============================================================================
 * gint_poly.c  --  Sasaki's 1D polynomial algebraic kernels
 * ============================================================================
 * Direct C11 realization of the three core routines in F. Sasaki's GINT:
 *   1. gint_glad_step  (original FIAD) : (x - C) * Q(d/dP) -> Q'(d/dP)
 *   2. gint_poly_mul   (original FIAB) : 1D polynomial product
 *   3. gint_ginta_to_H (original FFNTA): Q(d/ds_a) -> H((1/s) d/ds) via A_{n,p}
 *
 * Preserves Sasaki's axis-separated 1D design, and exploits s_comp == 0.0
 * (linear molecules C_infv/D_infh and symmetry planes) for exact parity pruning.
 * ============================================================================
 */
#include "gint.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/*
 * Single GLAD recurrence step (gint_appendix.tex Eq. 37-40, original FIAD):
 *   q'_k = (k + 1) q_{k+1} + shift * q_k + inv_2gamma * q_{k-1}
 * where shift = P - C, inv_2gamma = 1 / (2 * gamma).
 */
void gint_glad_step(double *q, int deg, double shift, double inv_2gamma) {
    q[deg + 1] = q[deg] * inv_2gamma;
    double t = 0.0;
    for (int k = deg; k >= 1; k--) {
        double b = (double)k * q[k];
        q[k] = q[k - 1] * inv_2gamma + q[k] * shift + t;
        t = b;
    }
    q[0] = q[0] * shift + t;
}

/*
 * Build all 1D GLAD polynomials Q^{(a, b)}[0..a+b] for 0 <= a <= la, 0 <= b <= lb.
 * Stored in flat array Q with stride = la + lb + 1:
 *   Q[(a * (lb + 1) + b) * stride + k],  k = 0..a+b
 */
void gint_glad_table_1d(double *Q, int la, int lb,
                        double PA, double PB, double inv_2gamma) {
    const int stride = la + lb + 1;
    const int nb_dim = lb + 1;

    /* (a=0, b=0): constant polynomial 1 */
    Q[0] = 1.0;

    /* Build (a, 0) for a = 1..la */
    for (int a = 1; a <= la; a++) {
        const double *prev = Q + (size_t)((a - 1) * nb_dim) * (size_t)stride;
        double       *curr = Q + (size_t)(a * nb_dim) * (size_t)stride;
        memcpy(curr, prev, (size_t)a * sizeof(double));
        gint_glad_step(curr, a - 1, PA, inv_2gamma);
    }

    /* For each a, build (a, b) for b = 1..lb */
    for (int a = 0; a <= la; a++) {
        for (int b = 1; b <= lb; b++) {
            const double *prev = Q + (size_t)(a * nb_dim + (b - 1)) * (size_t)stride;
            double       *curr = Q + (size_t)(a * nb_dim + b)       * (size_t)stride;
            int prev_deg = a + b - 1;
            memcpy(curr, prev, (size_t)(prev_deg + 1) * sizeof(double));
            gint_glad_step(curr, prev_deg, PB, inv_2gamma);
        }
    }
}

/* 1D polynomial multiplication (original FIAB): out[0..da+db] = a * b */
void gint_poly_mul(const double *a, int da,
                   const double *b, int db, double *out) {
    if (db == 0) {
        double b0 = b[0];
        for (int i = 0; i <= da; i++) out[i] = a[i] * b0;
        return;
    }
    if (da == 0) {
        double a0 = a[0];
        for (int j = 0; j <= db; j++) out[j] = a0 * b[j];
        return;
    }

    int dout = da + db;
    for (int k = 0; k <= dout; k++) out[k] = 0.0;

    for (int i = 0; i <= da; i++) {
        double ai = a[i];
        if (ai == 0.0) continue;
        for (int j = 0; j <= db; j++) {
            out[i + j] += ai * b[j];
        }
    }
}

/* 1D polynomial product with d/dX_cd = -d/ds: out(t) = a(t) * b(-t) */
void gint_poly_mul_neg(const double *a, int da,
                       const double *b, int db, double *out) {
    if (db == 0) {
        double b0 = b[0];
        for (int i = 0; i <= da; i++) out[i] = a[i] * b0;
        return;
    }
    if (da == 0) {
        double a0 = a[0];
        double sgn = 1.0;
        for (int j = 0; j <= db; j++) {
            out[j] = a0 * sgn * b[j];
            sgn = -sgn;
        }
        return;
    }

    int dout = da + db;
    for (int k = 0; k <= dout; k++) out[k] = 0.0;

    for (int i = 0; i <= da; i++) {
        double ai = a[i];
        if (ai == 0.0) continue;
        double sgn = 1.0;
        for (int j = 0; j <= db; j++) {
            out[i + j] += ai * sgn * b[j];
            sgn = -sgn;
        }
    }
}

/*
 * Sasaki GINTA 1D transform (gint_formulation.tex, original FFNTA):
 *   Q(d/ds_a) = sum_{n=0}^{deg} q[n] (d/ds_a)^n
 *   -> H(D_s) = sum_{k=0}^{eff_deg} h[k] D_s^k,   D_s = (1/s) d/ds
 *
 * Returns effective degree of H (>= 0), or -1 if H is identically zero.
 */
int gint_ginta_to_H(const GintContext *ctx,
                    const double *q, int deg, double s_comp, double *h) {
    /* Fast path for s_comp == 0 (exact on symmetry axes / planes, e.g. linear molecules):
     *   Only even n = 2p survive with p = n/2 -> h[p] = q[2p] * A_{2p, p} = q[2p] * (2p-1)!!
     */
    if (s_comp == 0.0) {
        int max_p = deg / 2;
        int eff   = -1;
        for (int p = 0; p <= max_p; p++) {
            double v = q[2 * p] * ctx->dfac[p]; /* A_{2p, p} == (2p-1)!! == dfac[p] */
            h[p] = v;
            if (v != 0.0) eff = p;
        }
        return eff;
    }

    /* General path: exact Sasaki A_{n,p} expansion */
    /* Compute powers sp[k] = s_comp^k on stack (or heap for extreme deg) */
    double sp_stack[64];
    double *sp = (deg < 64) ? sp_stack : (double *)malloc((size_t)(deg + 1) * sizeof(double));
    sp[0] = 1.0;
    for (int k = 1; k <= deg; k++) {
        sp[k] = sp[k - 1] * s_comp;
    }

    for (int n = 0; n <= deg; n++) {
        double qn = q[n];
        /* p = 0: A_{n,0} = 1, exponent of D_s is n, initializes h[n] */
        h[n] = qn * sp[n];
        if (qn != 0.0 && n >= 2) {
            const double *anp_row = ctx->anp + ctx->anp_offset[n];
            int max_p = n / 2;
            for (int p = 1; p <= max_p; p++) {
                h[n - p] += qn * sp[n - 2 * p] * anp_row[p];
            }
        }
    }

    if (sp != sp_stack) free(sp);

    int eff = deg;
    while (eff >= 0 && h[eff] == 0.0) eff--;
    return eff;
}

/*
 * Build Sasaki's 1D GINTA matrix G[n * stride + k] for 0 <= n <= nmax,
 * mapping (d/ds_a)^n -> sum_{k=kmin[n]}^{kmax[n]} G[n, k] * D_s^k.
 * Exploits s_comp == 0.0 for exact single-term even parity pruning.
 */
void gint_ginta_matrix_1d(const GintContext *ctx, int nmax, double s_comp,
                          int stride, double *G, int *kmin, int *kmax) {
    if (s_comp == 0.0) {
        for (int n = 0; n <= nmax; n++) {
            if ((n & 1) == 0) {
                int r = n >> 1;
                kmin[n] = r;
                kmax[n] = r;
                G[n * stride + r] = ctx->dfac[r];
            } else {
                kmin[n] = 1;
                kmax[n] = 0;
            }
        }
        return;
    }

    double sp_s[64];
    double *sp = (nmax < 64) ? sp_s : (double *)malloc((size_t)(nmax + 1) * sizeof(double));
    sp[0] = 1.0;
    for (int k = 1; k <= nmax; k++) sp[k] = sp[k - 1] * s_comp;

    for (int n = 0; n <= nmax; n++) {
        int rmax = n >> 1;
        int kl   = n - rmax;
        kmin[n] = kl;
        kmax[n] = n;
        double *row = G + n * stride;
        row[n] = sp[n]; /* r = 0: A_{n,0} = 1 */
        if (n >= 2) {
            const double *anp_row = ctx->anp + ctx->anp_offset[n];
            for (int r = 1; r <= rmax; r++) {
                row[n - r] = anp_row[r] * sp[n - 2 * r];
            }
        }
    }

    if (sp != sp_s) free(sp);
}
