/*
 * ============================================================================
 * gint_boys.c  --  Arbitrary-order Boys function F_0(T)..F_m(T)
 * ============================================================================
 *   F_m(T) = int_0^1 t^(2m) exp(-T t^2) dt = (-1)^m (d/dT)^m F_0(T)
 *
 * Evaluation strategy (full IEEE-754 double precision ~1e-15 across all m, T):
 *   1. T < 1e-15: 2-term analytical expansion 1/(2k+1) - T/(2k+3)
 *   2. T <= t_cut (and m <= max_m):
 *      6-term Taylor interpolation on uniform grid (step = 1/64, |dt| <= 1/128;
 *      truncation error <= (1/128)^6 / 720 ~ 3.2e-16) for F_m(T), followed by
 *      unconditionally stable downward recurrence:
 *        F_{k-1}(T) = (2 T F_k(T) + exp(-T)) / (2k - 1)
 *   3. T > t_cut (t_cut = 2*max_m + 36):
 *      Exact F_0(T) = 0.5 * sqrt(pi/T) * erf(sqrt(T)) and stable upward recurrence:
 *        F_k(T) = ((2k - 1) F_{k-1}(T) - exp(-T)) / (2 T)
 *   4. Overflow fallback (m > max_m and T <= 2m + 30):
 *      Exact convergent positive-term series for F_m(T) + downward recurrence.
 * ============================================================================
 */
#include "gint.h"
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define GINT_BOYS_STEPS_PER_U 64
#define GINT_BOYS_GUARD       6   /* 6-term Taylor requires F_m .. F_{m+5} */

void gint_boys_table_free(GintBoysTable *bt);

/* Exact single-order Boys evaluation (no cancellation) */
double gint_boys_exact_single(int m, double T) {
    if (m < 0) return 0.0;
    if (T <= 0.0) return 1.0 / (double)(2 * m + 1);

    /* Large T: upward recurrence from erf is stable and exact */
    if (T > 2.0 * (double)m + 30.0) {
        double inv_2t = 0.5 / T;
        double exp_mt = (T < 700.0) ? exp(-T) : 0.0;
        double f = 0.5 * sqrt(M_PI / T) * erf(sqrt(T));
        for (int k = 1; k <= m; k++) {
            f = ((double)(2 * k - 1) * f - exp_mt) * inv_2t;
        }
        return f;
    }

    /* Moderate / small T: strictly positive power series
     *   F_m(T) = exp(-T) * sum_{j=0}^inf (2T)^j / [(2m+1)(2m+3)...(2m+2j+1)]
     */
    double two_t = 2.0 * T;
    double denom = (double)(2 * m + 1);
    double term  = 1.0 / denom;
    double sum   = term;
    for (int j = 1; j < 400; j++) {
        denom += 2.0;
        term *= two_t / denom;
        sum += term;
        if (term <= sum * 1.0e-17) break;
    }
    return sum * exp(-T);
}

int gint_boys_table_init(GintBoysTable *bt, int max_m) {
    if (max_m < 0) max_m = 0;

    bt->max_m       = max_m;
    bt->m_stride    = max_m + GINT_BOYS_GUARD;
    bt->steps_per_u = GINT_BOYS_STEPS_PER_U;
    bt->step_size   = 1.0 / (double)GINT_BOYS_STEPS_PER_U;
    bt->t_cut       = (double)(2 * max_m + 36);
    bt->n_grid      = (int)(bt->t_cut * bt->steps_per_u) + 1;

    bt->f_table   = (double *)malloc((size_t)bt->n_grid * (size_t)bt->m_stride * sizeof(double));
    bt->exp_table = (double *)malloc((size_t)bt->n_grid * sizeof(double));
    if (!bt->f_table || !bt->exp_table) {
        gint_boys_table_free(bt);
        return -1;
    }

    int top_m = bt->m_stride - 1;
    for (int ig = 0; ig < bt->n_grid; ig++) {
        double T = (double)ig * bt->step_size;
        double *row = bt->f_table + (size_t)ig * (size_t)bt->m_stride;
        double exp_mt = exp(-T);
        bt->exp_table[ig] = exp_mt;

        if (ig == 0) {
            for (int k = 0; k <= top_m; k++) {
                row[k] = 1.0 / (double)(2 * k + 1);
            }
        } else {
            row[top_m] = gint_boys_exact_single(top_m, T);
            double two_t = 2.0 * T;
            for (int k = top_m; k >= 1; k--) {
                row[k - 1] = (two_t * row[k] + exp_mt) / (double)(2 * k - 1);
            }
        }
    }
    return 0;
}

void gint_boys_table_free(GintBoysTable *bt) {
    if (!bt) return;
    free(bt->f_table);
    free(bt->exp_table);
    bt->f_table   = NULL;
    bt->exp_table = NULL;
    bt->n_grid    = 0;
}

void gint_boys_eval(const GintContext *ctx, int m, double T, double *out) {
    if (m < 0) return;

    /* Small T limit */
    if (T < 1.0e-15) {
        for (int k = 0; k <= m; k++) {
            out[k] = 1.0 / (double)(2 * k + 1) - T / (double)(2 * k + 3);
        }
        return;
    }

    const GintBoysTable *bt = &ctx->boys;

    /* Table interpolation + downward recurrence */
    if (m <= bt->max_m && T <= bt->t_cut) {
        int ig = (int)(T * (double)bt->steps_per_u + 0.5);
        if (ig >= bt->n_grid) ig = bt->n_grid - 1;

        double dt = (double)ig * bt->step_size - T; /* T = T_ig - dt */
        const double *row = bt->f_table + (size_t)ig * (size_t)bt->m_stride + m;

        /* 6-term Horner Taylor: F_m(T_ig - dt) = sum_{j=0}^5 (dt^j / j!) F_{m+j}(T_ig) */
        out[m] = row[0] + dt * (row[1]
               + dt * (0.5 * row[2]
               + dt * ((1.0 / 6.0) * row[3]
               + dt * ((1.0 / 24.0) * row[4]
               + dt * ((1.0 / 120.0) * row[5])))));

        if (m == 0) return;

        /* exp(-T) = exp(-T_ig) * exp(+dt) via 6-term Horner */
        double exp_mt = bt->exp_table[ig] * (1.0 + dt * (1.0
                      + dt * (0.5
                      + dt * ((1.0 / 6.0)
                      + dt * ((1.0 / 24.0)
                      + dt * (1.0 / 120.0))))));

        double two_t = 2.0 * T;
        for (int k = m; k >= 1; k--) {
            out[k - 1] = (two_t * out[k] + exp_mt) / (double)(2 * k - 1);
        }
        return;
    }

    /* Large T asymptotic / upward recurrence */
    if (T > 2.0 * (double)m + 30.0) {
        double inv_2t = 0.5 / T;
        double exp_mt = (T < 700.0) ? exp(-T) : 0.0;
        double f = 0.5 * sqrt(M_PI / T) * erf(sqrt(T));
        out[0] = f;
        for (int k = 1; k <= m; k++) {
            f = ((double)(2 * k - 1) * f - exp_mt) * inv_2t;
            out[k] = f;
        }
        return;
    }

    /* Fallback for orders exceeding precomputed max_m */
    out[m] = gint_boys_exact_single(m, T);
    double exp_mt = exp(-T);
    double two_t  = 2.0 * T;
    for (int k = m; k >= 1; k--) {
        out[k - 1] = (two_t * out[k] + exp_mt) / (double)(2 * k - 1);
    }
}
