/*
 * ============================================================================
 * gint_2e.c  --  Two-electron integrals via Sasaki's GINT method
 * ============================================================================
 * Implements Stage 2 of Sasaki's GINT algorithm (original FINTB + FYCLE):
 *
 *   For each surviving primitive quartet (ip in pair_ab, iq in pair_cd):
 *     1. mu = gamma_ab * gamma_cd / (gamma_ab + gamma_cd),  s = R_ab - R_cd
 *     2. W_k = (-2*mu)^k * F_k(mu s^2)            [GINT_2E_COULOMB]
 *            = (-2*mu)^k * (mu/(2*pi)) exp(-mu s^2) [GINT_2E_CONTACT, old WOCI]
 *     3. Per axis (x, y, z), for all 1D index 4-tuples (na, nb, nc, nd):
 *          Q_ax = Q_{ax,ab}(d/ds) * Q_{ax,cd}(-d/ds)
 *          H_ax = GINTA(Q_ax, s_ax)               [auto-pruned when s_ax == 0]
 *     4. For every Cartesian component quartet (ia, ib, ic, id):
 *          H_xy = H_x * H_y
 *          I   += pref * sum_{kz} H_z[kz] * sum_{kxy} H_xy[kxy] * W_{kxy+kz}
 *
 * Sharing the 1D H_ax table across all Cartesian components keeps the pure
 * Sasaki 1D-polynomial algebra while eliminating redundant 1D work (e.g., 625
 * 1D transforms instead of 50,625 for a (gg|gg) shell quartet).
 * ============================================================================
 */
#include "gint.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double GINT_2PI_52 = 34.98683665524972569304; /* 2 * pi^(5/2) */
static const double GINT_INV_2PI = 0.15915494309189533577; /* 1 / (2 * pi) */

void gint_2e_pair_quartet(const GintContext *ctx,
                          const GintPair *pair_ab, const GintPair *pair_cd,
                          Gint2eOp op, double *buf) {
    int la = pair_ab->la, lb = pair_ab->lb;
    int lc = pair_cd->la, ld = pair_cd->lb;
    int nca = gint_ncart(la), ncb = gint_ncart(lb);
    int ncc = gint_ncart(lc), ncd = gint_ncart(ld);
    size_t ntot = (size_t)nca * (size_t)ncb * (size_t)ncc * (size_t)ncd;

    memset(buf, 0, ntot * sizeof(double));
    if (pair_ab->npair == 0 || pair_cd->npair == 0) return;

    GintCartPow pa_s[64], pb_s[64], pc_s[64], pd_s[64];
    GintCartPow *pa = (nca <= 64) ? pa_s : (GintCartPow *)malloc((size_t)nca * sizeof(GintCartPow));
    GintCartPow *pb = (ncb <= 64) ? pb_s : (GintCartPow *)malloc((size_t)ncb * sizeof(GintCartPow));
    GintCartPow *pc = (ncc <= 64) ? pc_s : (GintCartPow *)malloc((size_t)ncc * sizeof(GintCartPow));
    GintCartPow *pd = (ncd <= 64) ? pd_s : (GintCartPow *)malloc((size_t)ncd * sizeof(GintCartPow));
    gint_cart_powers(la, pa);
    gint_cart_powers(lb, pb);
    gint_cart_powers(lc, pc);
    gint_cart_powers(ld, pd);

    int na1 = la + 1, nb1 = lb + 1, nc1 = lc + 1, nd1 = ld + 1;
    int nab_max  = la + lb;
    int ncd_max  = lc + ld;
    int m_max    = nab_max + ncd_max;
    int h_stride = m_max + 1;

    size_t n4d      = (size_t)na1 * (size_t)nb1 * (size_t)nc1 * (size_t)nd1;
    size_t h_ax_len = n4d * (size_t)h_stride;

    double *H1d   = (double *)malloc(3u * h_ax_len * sizeof(double));
    int    *Hdeg  = (int    *)malloc(3u * n4d * sizeof(int));
    double *Qtmp  = (double *)malloc((size_t)h_stride * sizeof(double));
    double *Wboys = (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy   = (double *)malloc((size_t)(m_max + 1) * sizeof(double));

    /* Strides for 4D index (na, nb, nc, nd) */
    size_t s_nc = (size_t)nd1;
    size_t s_nb = (size_t)nc1 * s_nc;
    size_t s_na = (size_t)nb1 * s_nb;

    for (int ip = 0; ip < pair_ab->npair; ip++) {
        double g1 = pair_ab->gamma[ip];
        double k1 = pair_ab->K[ip];
        const double *P1 = &pair_ab->P[ip * 3];

        for (int iq = 0; iq < pair_cd->npair; iq++) {
            double g2   = pair_cd->gamma[iq];
            double gsum = g1 + g2;
            double mu   = (g1 * g2) / gsum;
            const double *P2 = &pair_cd->P[iq * 3];

            double s[3] = { P1[0] - P2[0], P1[1] - P2[1], P1[2] - P2[2] };
            double s2   = s[0]*s[0] + s[1]*s[1] + s[2]*s[2];
            double T    = mu * s2;

            /* Contact operator screening when exp(-T) underflows */
            if (op == GINT_2E_CONTACT && T > 176.0) continue;

            double pref = (GINT_2PI_52 / (g1 * g2 * sqrt(gsum))) * k1 * pair_cd->K[iq];

            /* Build weighted radial basis W_k for COULOMB, CONTACT, or R12 */
            double m2mu = -2.0 * mu;
            if (op == GINT_2E_COULOMB) {
                gint_boys_eval(ctx, m_max, T, Wboys);
                double ws = 1.0;
                for (int k = 0; k <= m_max; k++) {
                    Wboys[k] *= ws;
                    ws *= m2mu;
                }
            } else if (op == GINT_2E_R12) {
                int fm = (m_max < 1) ? 1 : m_max;
                double f_stack[64];
                double *F = (fm + 1 <= 64) ? f_stack : (double *)malloc((size_t)(fm + 1) * sizeof(double));
                gint_boys_eval(ctx, fm, T, F);
                Wboys[0] = ((1.0 + T) * F[0] - T * F[1]) / mu;
                double ws = 1.0;
                for (int k = 1; k <= m_max; k++) {
                    Wboys[k] = ws * (F[k - 1] - F[k]);
                    ws *= m2mu;
                }
                if (F != f_stack) free(F);
            } else {
                double base = mu * GINT_INV_2PI * exp(-T);
                double ws = base;
                for (int k = 0; k <= m_max; k++) {
                    Wboys[k] = ws;
                    ws *= m2mu;
                }
            }

            /* Stage 2a: Precompute 1D H_axis for all (na, nb, nc, nd) per axis */
            for (int ax = 0; ax < 3; ax++) {
                double sax    = s[ax];
                double *Hax   = H1d  + (size_t)ax * h_ax_len;
                int    *Dax   = Hdeg + (size_t)ax * n4d;

                for (int na = 0; na <= la; na++) {
                    for (int nb = 0; nb <= lb; nb++) {
                        const double *q_ab = gint_pair_q1d(pair_ab, ip, ax, na, nb);
                        int dab = na + nb;
                        size_t off_ab = (size_t)na * s_na + (size_t)nb * s_nb;

                        for (int nc = 0; nc <= lc; nc++) {
                            for (int nd = 0; nd <= ld; nd++) {
                                const double *q_cd = gint_pair_q1d(pair_cd, iq, ax, nc, nd);
                                int dcd = nc + nd;
                                size_t idx4 = off_ab + (size_t)nc * s_nc + (size_t)nd;

                                gint_poly_mul_neg(q_ab, dab, q_cd, dcd, Qtmp);
                                Dax[idx4] = gint_ginta_to_H(ctx, Qtmp, dab + dcd, sax,
                                                            Hax + idx4 * (size_t)h_stride);
                            }
                        }
                    }
                }
            }

            /* Stage 2b: Contract H_x * H_y * H_z with Wboys for all Cartesian quartets */
            const double *Hx_base = H1d + 0u * h_ax_len;
            const double *Hy_base = H1d + 1u * h_ax_len;
            const double *Hz_base = H1d + 2u * h_ax_len;
            const int    *Dx_base = Hdeg + 0u * n4d;
            const int    *Dy_base = Hdeg + 1u * n4d;
            const int    *Dz_base = Hdeg + 2u * n4d;

            for (int id = 0; id < ncd; id++) {
                int dx_d = pd[id].nx, dy_d = pd[id].ny, dz_d = pd[id].nz;
                size_t b_d = (size_t)id * (size_t)ncc;
                for (int ic = 0; ic < ncc; ic++) {
                    size_t off_x_cd = (size_t)pc[ic].nx * s_nc + (size_t)dx_d;
                    size_t off_y_cd = (size_t)pc[ic].ny * s_nc + (size_t)dy_d;
                    size_t off_z_cd = (size_t)pc[ic].nz * s_nc + (size_t)dz_d;
                    size_t b_cd = (b_d + (size_t)ic) * (size_t)ncb;

                    for (int ib = 0; ib < ncb; ib++) {
                        size_t off_x_bcd = (size_t)pb[ib].nx * s_nb + off_x_cd;
                        size_t off_y_bcd = (size_t)pb[ib].ny * s_nb + off_y_cd;
                        size_t off_z_bcd = (size_t)pb[ib].nz * s_nb + off_z_cd;
                        size_t b_bcd = (b_cd + (size_t)ib) * (size_t)nca;

                        for (int ia = 0; ia < nca; ia++) {
                            size_t ix = (size_t)pa[ia].nx * s_na + off_x_bcd;
                            int ex = Dx_base[ix];
                            if (ex < 0) continue;

                            size_t iy = (size_t)pa[ia].ny * s_na + off_y_bcd;
                            int ey = Dy_base[iy];
                            if (ey < 0) continue;

                            size_t iz = (size_t)pa[ia].nz * s_na + off_z_bcd;
                            int ez = Dz_base[iz];
                            if (ez < 0) continue;

                            const double *Hx = Hx_base + ix * (size_t)h_stride;
                            const double *Hy = Hy_base + iy * (size_t)h_stride;
                            const double *Hz = Hz_base + iz * (size_t)h_stride;

                            gint_poly_mul(Hx, ex, Hy, ey, Hxy);
                            int exy = ex + ey;

                            double val = 0.0;
                            for (int kz = 0; kz <= ez; kz++) {
                                double hzk = Hz[kz];
                                if (hzk == 0.0) continue;
                                double inner = 0.0;
                                for (int kxy = 0; kxy <= exy; kxy++) {
                                    inner += Hxy[kxy] * Wboys[kxy + kz];
                                }
                                val += hzk * inner;
                            }
                            buf[b_bcd + (size_t)ia] += pref * val;
                        }
                    }
                }
            }
        }
    }

    free(Hxy);
    free(Wboys);
    free(Qtmp);
    free(Hdeg);
    free(H1d);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
    if (pc != pc_s) free(pc);
    if (pd != pd_s) free(pd);
}

void gint_2e_shell_quartet(const GintContext *ctx, const GintMol *mol,
                           int ish, int jsh, int ksh, int lsh,
                           Gint2eOp op, double *buf) {
    GintPair *pab = gint_pair_create(ctx, mol, ish, jsh, 0);
    GintPair *pcd = gint_pair_create(ctx, mol, ksh, lsh, 0);
    if (pab && pcd) {
        gint_2e_pair_quartet(ctx, pab, pcd, op, buf);
    }
    gint_pair_destroy(pab);
    gint_pair_destroy(pcd);
}
