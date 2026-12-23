/*
 * ============================================================================
 * gint_tables.c  --  Context creation & dynamic Sasaki tables
 * ============================================================================
 * Builds for arbitrary max_l:
 *   - Double factorials: dfac[n] = (2n - 1)!!  (dfac[0] = 1)
 *   - Factorials:        fact[n] = n!
 *   - Sasaki A_{n,p} coefficients:
 *       A_{0,0} = 1
 *       A_{n+1, p} = A_{n, p} + (n - 2p + 2) * A_{n, p-1}   (0 <= p <= (n+1)/2)
 *   - Boys function table F_0..F_{max_n}
 *   - Real spherical harmonic C2S transformation tables for l = 0..max_l
 * ============================================================================
 */
#include "gint.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Internal initializers implemented in gint_boys.c and gint_c2s.c */
int  gint_boys_table_init(GintBoysTable *bt, int max_m);
void gint_boys_table_free(GintBoysTable *bt);
int  gint_c2s_build(const GintContext *ctx, int l, GintSphOrder order,
                    GintAngTransform *out);
void gint_ang_transform_free(GintAngTransform *tr);

static int build_anp_table(GintContext *ctx) {
    int max_n = ctx->max_n;
    ctx->anp_offset = (int *)calloc((size_t)(max_n + 1), sizeof(int));
    if (!ctx->anp_offset) return -1;

    int total = 0;
    for (int n = 0; n <= max_n; n++) {
        ctx->anp_offset[n] = total;
        total += (n / 2) + 1;
    }

    ctx->anp = (double *)calloc((size_t)total, sizeof(double));
    if (!ctx->anp) return -1;

    /* Base case: A_{0,0} = 1 */
    ctx->anp[0] = 1.0;

    /* Recurrence from gint_formulation.tex:
     *   A_{n+1, p} = A_{n, p} + (n - 2p + 2) * A_{n, p-1}
     */
    for (int n = 0; n < max_n; n++) {
        const double *prev = ctx->anp + ctx->anp_offset[n];
        double       *curr = ctx->anp + ctx->anp_offset[n + 1];
        int max_p_prev = n / 2;
        int max_p_curr = (n + 1) / 2;

        for (int p = 0; p <= max_p_curr; p++) {
            double v = 0.0;
            if (p <= max_p_prev) {
                v += prev[p];
            }
            if (p >= 1 && (p - 1) <= max_p_prev) {
                v += (double)(n - 2 * p + 2) * prev[p - 1];
            }
            curr[p] = v;
        }
    }
    return 0;
}

GintContext *gint_ctx_create(int max_l) {
    if (max_l < 0) max_l = 0;

    GintContext *ctx = (GintContext *)calloc(1, sizeof(GintContext));
    if (!ctx) return NULL;

    ctx->max_l       = max_l;
    ctx->max_n       = 4 * max_l + 4; /* covers (LL|LL) + 2nd derivs / kinetic */
    ctx->pair_thresh = 100.0;         /* matches original GINT AFX > 100.0 screening */

    /* Double factorials dfac[n] = (2n - 1)!! for n = 0..max_n+1 */
    ctx->dfac = (double *)calloc((size_t)(ctx->max_n + 2), sizeof(double));
    if (!ctx->dfac) { gint_ctx_destroy(ctx); return NULL; }
    ctx->dfac[0] = 1.0;
    for (int n = 1; n <= ctx->max_n + 1; n++) {
        ctx->dfac[n] = ctx->dfac[n - 1] * (double)(2 * n - 1);
    }

    /* Factorials fact[n] = n! for n = 0..2*max_n+1 */
    int max_fact = 2 * ctx->max_n + 1;
    ctx->fact = (double *)calloc((size_t)(max_fact + 1), sizeof(double));
    if (!ctx->fact) { gint_ctx_destroy(ctx); return NULL; }
    ctx->fact[0] = 1.0;
    for (int n = 1; n <= max_fact; n++) {
        ctx->fact[n] = ctx->fact[n - 1] * (double)n;
    }

    /* Sasaki A_{n,p} table */
    if (build_anp_table(ctx) != 0) {
        gint_ctx_destroy(ctx);
        return NULL;
    }

    /* Boys function table up to max_n */
    if (gint_boys_table_init(&ctx->boys, ctx->max_n) != 0) {
        gint_ctx_destroy(ctx);
        return NULL;
    }

    /* Real spherical harmonic transforms for l = 0..max_l */
    ctx->c2s_libcint = (GintAngTransform *)calloc((size_t)(max_l + 1), sizeof(GintAngTransform));
    ctx->c2s_std_m   = (GintAngTransform *)calloc((size_t)(max_l + 1), sizeof(GintAngTransform));
    ctx->c2s_leanfs  = (GintAngTransform *)calloc((size_t)(max_l + 1), sizeof(GintAngTransform));
    if (!ctx->c2s_libcint || !ctx->c2s_std_m || !ctx->c2s_leanfs) {
        gint_ctx_destroy(ctx);
        return NULL;
    }
    for (int l = 0; l <= max_l; l++) {
        if (gint_c2s_build(ctx, l, GINT_SPH_LIBCINT, &ctx->c2s_libcint[l]) != 0 ||
            gint_c2s_build(ctx, l, GINT_SPH_STD_M,   &ctx->c2s_std_m[l])   != 0 ||
            gint_c2s_build(ctx, l, GINT_SPH_LEANFS,  &ctx->c2s_leanfs[l])  != 0) {
            gint_ctx_destroy(ctx);
            return NULL;
        }
    }

    return ctx;
}

void gint_ctx_destroy(GintContext *ctx) {
    if (!ctx) return;
    if (ctx->c2s_libcint) {
        for (int l = 0; l <= ctx->max_l; l++) {
            gint_ang_transform_free(&ctx->c2s_libcint[l]);
        }
        free(ctx->c2s_libcint);
    }
    if (ctx->c2s_std_m) {
        for (int l = 0; l <= ctx->max_l; l++) {
            gint_ang_transform_free(&ctx->c2s_std_m[l]);
        }
        free(ctx->c2s_std_m);
    }
    if (ctx->c2s_leanfs) {
        for (int l = 0; l <= ctx->max_l; l++) {
            gint_ang_transform_free(&ctx->c2s_leanfs[l]);
        }
        free(ctx->c2s_leanfs);
    }
    gint_boys_table_free(&ctx->boys);
    free(ctx->anp);
    free(ctx->anp_offset);
    free(ctx->fact);
    free(ctx->dfac);
    free(ctx);
}

/* Canonical GINT/libcint Cartesian ordering: descending nx, then descending ny */
void gint_cart_powers(int l, GintCartPow *out) {
    int idx = 0;
    for (int nx = l; nx >= 0; nx--) {
        for (int ny = l - nx; ny >= 0; ny--) {
            out[idx].nx = nx;
            out[idx].ny = ny;
            out[idx].nz = l - nx - ny;
            idx++;
        }
    }
}

/* Radial GTO normalization (PySCF / libcint gto_norm):
 *   N_rad(l, alpha) = 1 / sqrt( Gamma(l + 3/2) / (2 * (2*alpha)^(l + 3/2)) ) */
double gint_norm_radial(int l, double alpha) {
    double n1 = l + 1.5;
    double gi = tgamma(n1) / (2.0 * pow(2.0 * alpha, n1));
    return 1.0 / sqrt(gi);
}

/* Unit-normalized Cartesian primitive GTO (nx, ny, nz, alpha) */
double gint_norm_cart(int nx, int ny, int nz, double alpha) {
    int l = nx + ny + nz;
    double df = 1.0;
    for (int k = 1; k <= nx; k++) df *= (double)(2 * k - 1);
    for (int k = 1; k <= ny; k++) df *= (double)(2 * k - 1);
    for (int k = 1; k <= nz; k++) df *= (double)(2 * k - 1);
    return pow(2.0 * alpha / M_PI, 0.75) * pow(4.0 * alpha, 0.5 * (double)l) / sqrt(df);
}

/* Axial Cartesian GTO norm N_cart(l, 0, 0, alpha) = N_rad(l, alpha) * sqrt((2l+1)/(4pi)) */
double gint_norm_axial(int l, double alpha) {
    return gint_norm_cart(l, 0, 0, alpha);
}
