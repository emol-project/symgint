/*
 * ============================================================================
 * gint_pair.c  --  Stage 1 of Sasaki's GINT: Overlap charge distribution rho_ab
 * ============================================================================
 * Computes and caches for a shell pair (ish, jsh):
 *   - Gaussian Product Theorem parameters (gamma_ab, P = R_ab, K_ab)
 *   - Exponential pair screening (AFX > ctx->pair_thresh)
 *   - 1D GLAD polynomial tables Q_{axis}^{(na, nb)} shared across all Cartesian
 *     components of the shell pair (and up to la+2 when kinetic energy is needed)
 *   - Axis alignment flags (for linear molecule & symmetry plane exploitation)
 * ============================================================================
 */
#include "gint.h"
#include <stdlib.h>
#include <math.h>

GintPair *gint_pair_create2(const GintContext *ctx, const GintMol *mol,
                            int ish, int jsh, int extra_la, int extra_lb) {
    if (!ctx || !mol || ish < 0 || ish >= mol->nshell || jsh < 0 || jsh >= mol->nshell) {
        return NULL;
    }
    if (extra_la < 0) extra_la = 0;
    if (extra_lb < 0) extra_lb = 0;

    const GintShell *sa = &mol->shells[ish];
    const GintShell *sb = &mol->shells[jsh];

    GintPair *pair = (GintPair *)calloc(1, sizeof(GintPair));
    if (!pair) return NULL;

    pair->ish      = ish;
    pair->jsh      = jsh;
    pair->la       = sa->l;
    pair->lb       = sb->l;
    pair->la_q     = sa->l + extra_la;
    pair->lb_q     = sb->l + extra_lb;
    pair->q_stride = pair->la_q + pair->lb_q + 1;

    const double *Ra = &mol->atm_xyz[sa->atm_idx * 3];
    const double *Rb = &mol->atm_xyz[sb->atm_idx * 3];
    double rab2 = 0.0;
    unsigned int flags = 0u;

    for (int d = 0; d < 3; d++) {
        pair->Ra[d] = Ra[d];
        pair->Rb[d] = Rb[d];
        double diff = Ra[d] - Rb[d];
        rab2 += diff * diff;
        if (Ra[d] == Rb[d]) {
            flags |= (GINT_AXIS_X_EQ << d);
            if (Ra[d] == 0.0) {
                flags |= (GINT_AXIS_X_ZERO << d);
            }
        }
    }
    pair->axis_flags = flags;

    /* First pass: count surviving primitive pairs */
    double thresh = ctx->pair_thresh;
    int max_pairs = sa->nprim * sb->nprim;
    int npair = 0;
    for (int ia = 0; ia < sa->nprim; ia++) {
        double ea = sa->exp[ia];
        for (int ib = 0; ib < sb->nprim; ib++) {
            double eb  = sb->exp[ib];
            double g   = ea + eb;
            double afx = rab2 * ea * eb / g;
            if (afx <= thresh) npair++;
        }
    }
    (void)max_pairs;
    pair->npair = npair;
    if (npair == 0) return pair;

    size_t per_axis = (size_t)(pair->la_q + 1) * (size_t)(pair->lb_q + 1) * (size_t)pair->q_stride;
    size_t q_total  = (size_t)npair * 3u * per_axis;

    pair->gamma      = (double *)malloc((size_t)npair * sizeof(double));
    pair->inv_2gamma = (double *)malloc((size_t)npair * sizeof(double));
    pair->P          = (double *)malloc((size_t)npair * 3u * sizeof(double));
    pair->K          = (double *)malloc((size_t)npair * sizeof(double));
    pair->alpha_a    = (double *)malloc((size_t)npair * sizeof(double));
    pair->alpha_b    = (double *)malloc((size_t)npair * sizeof(double));
    pair->Q1d        = (double *)calloc(q_total, sizeof(double));

    if (!pair->gamma || !pair->inv_2gamma || !pair->P ||
        !pair->K || !pair->alpha_a || !pair->alpha_b || !pair->Q1d) {
        gint_pair_destroy(pair);
        return NULL;
    }

    /* Second pass: populate GPT parameters and 1D GLAD tables */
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

            pair->gamma[ip]      = g;
            pair->inv_2gamma[ip] = inv_2g;
            pair->K[ip]          = exp(-afx) * ca * sb->coef[ib];
            pair->alpha_a[ip]    = ea;
            pair->alpha_b[ip]    = eb;

            double *Pp = &pair->P[ip * 3];
            for (int d = 0; d < 3; d++) {
                double p_val = (Ra[d] == Rb[d]) ? Ra[d] : (ea * Ra[d] + eb * Rb[d]) * inv_g;
                double PA    = (Ra[d] == Rb[d]) ? 0.0   : (eb * inv_g) * (Rb[d] - Ra[d]);
                double PB    = (Ra[d] == Rb[d]) ? 0.0   : (ea * inv_g) * (Ra[d] - Rb[d]);
                Pp[d] = p_val;

                double *Q_ax = pair->Q1d + ((size_t)ip * 3u + (size_t)d) * per_axis;
                gint_glad_table_1d(Q_ax, pair->la_q, pair->lb_q, PA, PB, inv_2g);
            }
            ip++;
        }
    }

    return pair;
}

GintPair *gint_pair_create(const GintContext *ctx, const GintMol *mol,
                           int ish, int jsh, int extra_la) {
    return gint_pair_create2(ctx, mol, ish, jsh, extra_la, 0);
}

void gint_pair_destroy(GintPair *pair) {
    if (!pair) return;
    free(pair->gamma);
    free(pair->inv_2gamma);
    free(pair->P);
    free(pair->K);
    free(pair->alpha_a);
    free(pair->alpha_b);
    free(pair->Q1d);
    free(pair);
}
