/*
 * ============================================================================
 * gint_rkernel.c  --  Stage 2 of unified 4-component relativistic integrals:
 *                     Single Hermite kernel R[tx, ty, tz] via Sasaki's 1D
 *                     GINTA matrices G and radial weights W_k
 * ============================================================================
 * Implements Section 3.2 of DESIGN_symgint_four_component (2026-12-23):
 *   Given 1D GINTA matrices G_ax[n, k] (with exact s_ax == 0 pruning) and
 *   radial weights W[0..m] (Coulomb 1/r12 or Breit gauge r12), builds the
 *   3D Hermite tensor R[tx, ty, tz] for all tx + ty + tz <= m in O(m^4) via
 *   axis-separated factorization:
 *     Kz[tz, j] = sum_{kz} G_z[tz, kz] * W[j + kz]
 *     R[tx, ty, tz] = pref * sum_{kx, ky} G_x[tx, kx] * G_y[ty, ky] * Kz[tz, kx + ky]
 *
 * Pure C11, zero mutable globals, fully thread-safe (explicit GintRWork).
 * ============================================================================
 */
#include "gint_r4c.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double GINT_R4C_2PI    = 6.28318530717958647692;  /* 2 * pi */
static const double GINT_R4C_2PI_52 = 34.98683665524972569304; /* 2 * pi^(5/2) */

GintRWork *gint_rwork_create(int max_L) {
    if (max_L < 4) max_L = 4;
    GintRWork *w = (GintRWork *)calloc(1, sizeof(GintRWork));
    if (!w) return NULL;
    int m1 = max_L + 1;
    w->cap_L   = max_L;
    w->cap_tuv = gint_rtuv_count(max_L);
    w->R_c     = (double *)malloc((size_t)m1 * (size_t)m1 * (size_t)m1 * sizeof(double));
    w->R_r     = (double *)malloc((size_t)m1 * (size_t)m1 * (size_t)m1 * sizeof(double));
    w->G_ax    = (double *)malloc(3u * (size_t)m1 * (size_t)m1 * sizeof(double));
    w->W       = (double *)malloc((size_t)(max_L + 2) * sizeof(double));
    w->F       = (double *)malloc((size_t)(max_L + 2) * sizeof(double));
    w->Kz      = (double *)malloc((size_t)m1 * (size_t)m1 * sizeof(double));
    w->cap_tmp = 4096u;
    w->T_tmp   = (double *)malloc(w->cap_tmp * sizeof(double));
    if (!w->R_c || !w->R_r || !w->G_ax || !w->W || !w->F || !w->Kz || !w->T_tmp) {
        gint_rwork_destroy(w);
        return NULL;
    }
    return w;
}

void gint_rwork_destroy(GintRWork *work) {
    if (!work) return;
    free(work->R_c);
    free(work->R_r);
    free(work->G_ax);
    free(work->W);
    free(work->F);
    free(work->Kz);
    free(work->T_tmp);
    free(work);
}

/* Assemble R[tx, ty, tz] for tx + ty + tz <= m from precomputed weights W[0..m] and pref */
static void assemble_R_from_weights(const GintContext *ctx, GintRWork *work,
                                    int m, const double s[3],
                                    double pref, const double *W,
                                    double *R_out) {
    int m1 = m + 1;
    int kmin[3][64], kmax[3][64];
    int *kmin_p[3], *kmax_p[3];
    int *kbuf = NULL;
    if (m1 <= 64) {
        for (int d = 0; d < 3; d++) { kmin_p[d] = kmin[d]; kmax_p[d] = kmax[d]; }
    } else {
        kbuf = (int *)malloc(6u * (size_t)m1 * sizeof(int));
        for (int d = 0; d < 3; d++) {
            kmin_p[d] = kbuf + (size_t)(2 * d)     * (size_t)m1;
            kmax_p[d] = kbuf + (size_t)(2 * d + 1) * (size_t)m1;
        }
    }

    size_t g_stride = (size_t)m1 * (size_t)m1;
    for (int d = 0; d < 3; d++) {
        gint_ginta_matrix_1d(ctx, m, s[d], m1,
                             work->G_ax + (size_t)d * g_stride,
                             kmin_p[d], kmax_p[d]);
    }

    const double *Gx = work->G_ax + 0u * g_stride;
    const double *Gy = work->G_ax + 1u * g_stride;
    const double *Gz = work->G_ax + 2u * g_stride;
    double *Kz = work->Kz;

    /* Step 1: Kz[tz * m1 + j] = sum_{kz = kmin_z[tz]}^{kmax_z[tz]} Gz[tz, kz] * W[j + kz]
     * for tz = 0..m and j = 0..m - tz. */
    for (int tz = 0; tz <= m; tz++) {
        int kz0 = kmin_p[2][tz];
        int kz1 = kmax_p[2][tz];
        int jmax = m - tz;
        double *krow = Kz + (size_t)tz * (size_t)m1;
        if (kz0 > kz1) {
            for (int j = 0; j <= jmax; j++) krow[j] = 0.0;
            continue;
        }
        const double *gz_row = Gz + (size_t)tz * (size_t)m1;
        for (int j = 0; j <= jmax; j++) {
            double sum = 0.0;
            int lim = (kz1 <= m - j) ? kz1 : (m - j);
            for (int kz = kz0; kz <= lim; kz++) {
                sum += gz_row[kz] * W[j + kz];
            }
            krow[j] = sum;
        }
    }

    /* Step 2: R[(tx*m1 + ty)*m1 + tz] = pref * sum_{kx, ky} Gx[tx, kx] * Gy[ty, ky] * Kz[tz, kx+ky] */
    double *Hxy = work->F; /* reuse work->F[0..m] as temporary for 1D convolution of Gx_row and Gy_row */
    for (int tx = 0; tx <= m; tx++) {
        int kx0 = kmin_p[0][tx], kx1 = kmax_p[0][tx];
        const double *gx_row = Gx + (size_t)tx * (size_t)m1;

        for (int ty = 0; ty <= m - tx; ty++) {
            int ky0 = kmin_p[1][ty], ky1 = kmax_p[1][ty];
            int tz_max = m - tx - ty;
            double *r_xy = R_out + ((size_t)tx * (size_t)m1 + (size_t)ty) * (size_t)m1;

            if (kx0 > kx1 || ky0 > ky1) {
                for (int tz = 0; tz <= tz_max; tz++) r_xy[tz] = 0.0;
                continue;
            }

            const double *gy_row = Gy + (size_t)ty * (size_t)m1;
            int j0 = kx0 + ky0;
            int j1 = kx1 + ky1;
            if (j1 > m) j1 = m;
            for (int j = j0; j <= j1; j++) Hxy[j] = 0.0;
            for (int kx = kx0; kx <= kx1; kx++) {
                double gxv = gx_row[kx];
                if (gxv == 0.0) continue;
                int lim_y = (ky1 <= m - kx) ? ky1 : (m - kx);
                for (int ky = ky0; ky <= lim_y; ky++) {
                    Hxy[kx + ky] += gxv * gy_row[ky];
                }
            }

            for (int tz = 0; tz <= tz_max; tz++) {
                if (kmin_p[2][tz] > kmax_p[2][tz]) {
                    r_xy[tz] = 0.0;
                    continue;
                }
                const double *krow = Kz + (size_t)tz * (size_t)m1;
                int lim_j = (j1 <= m - tz) ? j1 : (m - tz);
                double sum = 0.0;
                for (int j = j0; j <= lim_j; j++) {
                    sum += Hxy[j] * krow[j];
                }
                r_xy[tz] = pref * sum;
            }
        }
    }

    free(kbuf);
}

void gint_rkernel_build(const GintContext *ctx, GintRWork *work,
                        Gint2eOp op, int m,
                        double g1, const double P1[3],
                        double g2, const double P2[3],
                        double *R_out) {
    double gsum = g1 + g2;
    double mu   = (g1 * g2) / gsum;
    double s[3] = { P1[0] - P2[0], P1[1] - P2[1], P1[2] - P2[2] };
    double T    = mu * (s[0] * s[0] + s[1] * s[1] + s[2] * s[2]);
    double pref = GINT_R4C_2PI_52 / (g1 * g2 * sqrt(gsum));
    double m2mu = -2.0 * mu;

    if (op == GINT_2E_R12) {
        int fm = (m < 1) ? 1 : m;
        gint_boys_eval(ctx, fm, T, work->F);
        work->W[0] = ((1.0 + T) * work->F[0] - T * work->F[1]) / mu;
        double ws = 1.0;
        for (int k = 1; k <= m; k++) {
            work->W[k] = ws * (work->F[k - 1] - work->F[k]);
            ws *= m2mu;
        }
    } else {
        gint_boys_eval(ctx, m, T, work->W);
        double ws = 1.0;
        for (int k = 0; k <= m; k++) {
            work->W[k] *= ws;
            ws *= m2mu;
        }
    }

    assemble_R_from_weights(ctx, work, m, s, pref, work->W, R_out);
}

void gint_rkernel_build_nuc(const GintContext *ctx, GintRWork *work,
                            int m, double g1, const double P1[3],
                            const double Rc[3], double xi,
                            double *R_out) {
    double s[3] = { P1[0] - Rc[0], P1[1] - Rc[1], P1[2] - Rc[2] };
    double s2   = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];
    double mu, pref;
    if (xi > 0.0) {
        double gpxi = g1 + xi;
        mu   = (g1 * xi) / gpxi;
        pref = (GINT_R4C_2PI / g1) * sqrt(xi / gpxi);
    } else {
        mu   = g1;
        pref = GINT_R4C_2PI / g1;
    }

    double T = mu * s2;
    gint_boys_eval(ctx, m, T, work->W);
    double ws   = 1.0;
    double m2mu = -2.0 * mu;
    for (int k = 0; k <= m; k++) {
        work->W[k] *= ws;
        ws *= m2mu;
    }

    assemble_R_from_weights(ctx, work, m, s, pref, work->W, R_out);
}
