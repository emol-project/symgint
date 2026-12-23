/*
 * ============================================================================
 * gint_rel_1e.c  --  Relativistic 1-electron integrals (P1: finite Gaussian
 *                    nucleus and small-component W = (sigma.p) V (sigma.p))
 * ============================================================================
 * Pure C11, zero mutable globals, thread-safe.
 *
 * Mathematical basis:
 *   1. Finite Gaussian nucleus rho_C(r) = (xi/pi)^(3/2) exp(-xi |r - R_C|^2):
 *      Retaining delta_2 = xi instead of taking delta_2 -> infinity in Sasaki's
 *      2-electron Coulomb formula gives:
 *        mu'  = gamma * xi / (gamma + xi)
 *        pref = K_ab * (2*pi / gamma) * sqrt(xi / (xi + gamma))
 *        W_k  = (-2 * mu')^k * F_k(mu' * |P - R_C|^2)
 *   2. Electronic coordinate derivative on bare primitive Cartesian monomials:
 *        d_x [(x-Xa)^n exp(-a(x-Xa)^2)] = n (x-Xa)^(n-1) - 2a (x-Xa)^(n+1)
 *      Applied linearly on the 1D Sasaki GINTA polynomials H_ax(na, nb) built
 *      for 0 <= na <= la+1, 0 <= nb <= lb+1, yielding all 9 <d_i mu|v_C|d_j nu>
 *      blocks and immediately contracting them into the 4 real Pauli quaternion
 *      components W_0, W_x, W_y, W_z.
 * ============================================================================
 */
#include "gint_rel.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double GINT_REL_2PI = 6.28318530717958647692; /* 2*pi */

/* ============================================================================
 * Helper: compute 1-center potential prefactor & weighted Boys array W_k
 *         for point nucleus (xi <= 0) or Gaussian nucleus (xi > 0)
 * ============================================================================ */
static inline void fill_1e_nuc_weights(const GintContext *ctx, int m_max,
                                       double g, double s2, double xi,
                                       double *out_pref_factor, double *Wboys) {
    double mu, factor;
    if (xi > 0.0) {
        double gpxi = g + xi;
        mu     = (g * xi) / gpxi;
        factor = (GINT_REL_2PI / g) * sqrt(xi / gpxi);
    } else {
        mu     = g;
        factor = GINT_REL_2PI / g;
    }
    *out_pref_factor = factor;

    double T = mu * s2;
    gint_boys_eval(ctx, m_max, T, Wboys);
    double ws   = 1.0;
    double m2mu = -2.0 * mu;
    for (int k = 0; k <= m_max; k++) {
        Wboys[k] *= ws;
        ws *= m2mu;
    }
}

/* ============================================================================
 * 1. Finite Gaussian Nucleus Potential & Arbitrary Derivatives (V, E, EFG)
 * ============================================================================ */
static void gint_1e_pot_deriv_gauss_accum(const GintContext *ctx, const GintPair *pair,
                                          const double Rc[3], double xi,
                                          int dx, int dy, int dz,
                                          double scale, double *buf) {
    int nci = gint_ncart(pair->la);
    int ncj = gint_ncart(pair->lb);
    if (pair->npair == 0 || scale == 0.0) return;

    int dvec[3] = { dx, dy, dz };
    int na1 = pair->la + 1;
    int nb1 = pair->lb + 1;
    int max_d = dx;
    if (dy > max_d) max_d = dy;
    if (dz > max_d) max_d = dz;

    int h_stride = pair->la + pair->lb + max_d + 1;
    int m_max    = pair->la + pair->lb + dx + dy + dz;

    GintCartPow pa_s[64], pb_s[64];
    GintCartPow *pa = (nci <= 64) ? pa_s : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pb_s : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(pair->la, pa);
    gint_cart_powers(pair->lb, pb);

    size_t h_per_axis = (size_t)na1 * (size_t)nb1 * (size_t)h_stride;
    double *H1d   = (double *)malloc(3u * h_per_axis * sizeof(double));
    int    *Hdeg  = (int    *)malloc(3u * (size_t)na1 * (size_t)nb1 * sizeof(int));
    double *qshft = (double *)malloc((size_t)h_stride * sizeof(double));
    double *Wboys = (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy   = (double *)malloc((size_t)(m_max + 1) * sizeof(double));

    for (int ip = 0; ip < pair->npair; ip++) {
        double g = pair->gamma[ip];
        const double *Pp = &pair->P[ip * 3];

        double s[3] = { Pp[0] - Rc[0], Pp[1] - Rc[1], Pp[2] - Rc[2] };
        double s2   = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];

        double nuc_factor = 0.0;
        fill_1e_nuc_weights(ctx, m_max, g, s2, xi, &nuc_factor, Wboys);
        double pref = scale * pair->K[ip] * nuc_factor;

        for (int ax = 0; ax < 3; ax++) {
            int da = dvec[ax];
            for (int na = 0; na <= pair->la; na++) {
                for (int nb = 0; nb <= pair->lb; nb++) {
                    const double *qsrc = gint_pair_q1d(pair, ip, ax, na, nb);
                    int deg = na + nb;
                    double *hdst = H1d + ((size_t)ax * (size_t)na1 + (size_t)na) * (size_t)nb1 * (size_t)h_stride
                                       + (size_t)nb * (size_t)h_stride;
                    int eff;
                    if (da == 0) {
                        eff = gint_ginta_to_H(ctx, qsrc, deg, s[ax], hdst);
                    } else {
                        for (int k = 0; k < da; k++) qshft[k] = 0.0;
                        memcpy(qshft + da, qsrc, (size_t)(deg + 1) * sizeof(double));
                        eff = gint_ginta_to_H(ctx, qshft, deg + da, s[ax], hdst);
                    }
                    Hdeg[(ax * na1 + na) * nb1 + nb] = eff;
                }
            }
        }

        for (int j = 0; j < ncj; j++) {
            int bx = pb[j].nx, by = pb[j].ny, bz = pb[j].nz;
            for (int i = 0; i < nci; i++) {
                int ax = pa[i].nx, ay = pa[i].ny, az = pa[i].nz;
                int ex = Hdeg[(0 * na1 + ax) * nb1 + bx];
                if (ex < 0) continue;
                int ey = Hdeg[(1 * na1 + ay) * nb1 + by];
                if (ey < 0) continue;
                int ez = Hdeg[(2 * na1 + az) * nb1 + bz];
                if (ez < 0) continue;

                const double *Hx = H1d + ((size_t)0 * (size_t)na1 + (size_t)ax) * (size_t)nb1 * (size_t)h_stride + (size_t)bx * (size_t)h_stride;
                const double *Hy = H1d + ((size_t)1 * (size_t)na1 + (size_t)ay) * (size_t)nb1 * (size_t)h_stride + (size_t)by * (size_t)h_stride;
                const double *Hz = H1d + ((size_t)2 * (size_t)na1 + (size_t)az) * (size_t)nb1 * (size_t)h_stride + (size_t)bz * (size_t)h_stride;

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
                buf[j * nci + i] += pref * val;
            }
        }
    }

    free(Hxy);
    free(Wboys);
    free(qshft);
    free(Hdeg);
    free(H1d);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
}

void gint_1e_pot_deriv_gauss(const GintContext *ctx, const GintPair *pair,
                             const double Rc[3], double xi,
                             int dx, int dy, int dz, double *buf) {
    int ntot = gint_ncart(pair->la) * gint_ncart(pair->lb);
    memset(buf, 0, (size_t)ntot * sizeof(double));
    gint_1e_pot_deriv_gauss_accum(ctx, pair, Rc, xi, dx, dy, dz, 1.0, buf);
}

void gint_1e_pot_center_gauss(const GintContext *ctx, const GintPair *pair,
                              const double Rc[3], double xi, double *vbuf) {
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 0, 0, 0, vbuf);
}

void gint_1e_nuc_gauss(const GintContext *ctx, const GintMol *mol,
                       const GintPair *pair, const double *atm_xi, double *vbuf) {
    int ntot = gint_ncart(pair->la) * gint_ncart(pair->lb);
    memset(vbuf, 0, (size_t)ntot * sizeof(double));
    for (int iatm = 0; iatm < mol->natm; iatm++) {
        double z = mol->atm_charge[iatm];
        if (z == 0.0) continue;
        double xi = atm_xi ? atm_xi[iatm] : 0.0;
        gint_1e_pot_deriv_gauss_accum(ctx, pair, &mol->atm_xyz[iatm * 3], xi,
                                      0, 0, 0, -z, vbuf);
    }
}

void gint_1e_nuc_raw_gauss(const GintContext *ctx, const GintMol *mol,
                           const GintPair *pair, const double *atm_xi, double *vbuf) {
    int block = gint_ncart(pair->la) * gint_ncart(pair->lb);
    for (int iatm = 0; iatm < mol->natm; iatm++) {
        double xi = atm_xi ? atm_xi[iatm] : 0.0;
        gint_1e_pot_center_gauss(ctx, pair, &mol->atm_xyz[iatm * 3], xi,
                                 vbuf + (size_t)iatm * (size_t)block);
    }
}

void gint_1e_efield_gauss(const GintContext *ctx, const GintPair *pair,
                          const double Rc[3], double xi, double *ebuf) {
    int block = gint_ncart(pair->la) * gint_ncart(pair->lb);
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 1, 0, 0, ebuf + 0 * block);
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 0, 1, 0, ebuf + 1 * block);
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 0, 0, 1, ebuf + 2 * block);
}

void gint_1e_efg_gauss(const GintContext *ctx, const GintPair *pair,
                       const double Rc[3], double xi, double *gbuf) {
    int block = gint_ncart(pair->la) * gint_ncart(pair->lb);
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 2, 0, 0, gbuf + 0 * block);
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 1, 1, 0, gbuf + 1 * block);
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 1, 0, 1, gbuf + 2 * block);
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 0, 2, 0, gbuf + 3 * block);
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 0, 1, 1, gbuf + 4 * block);
    gint_1e_pot_deriv_gauss(ctx, pair, Rc, xi, 0, 0, 2, gbuf + 5 * block);
}

/* ============================================================================
 * 2. Small-Component Potential W = (sigma.p) v_C (sigma.p)
 * ============================================================================ */

/* Contract three 1D H polynomials (Hx, Hy, Hz) with Wboys */
static inline double contract_3d_H(const double *Hx, int ex,
                                   const double *Hy, int ey,
                                   const double *Hz, int ez,
                                   const double *Wboys, double *Hxy) {
    if (ex < 0 || ey < 0 || ez < 0) return 0.0;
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
    return val;
}

/* Compute effective degree of a polynomial after linear combination */
static inline int trim_poly_deg(const double *h, int max_d) {
    int d = max_d;
    while (d >= 0 && h[d] == 0.0) d--;
    return d;
}

/* Accumulate scale * W_p(Rc, xi) (p=0..3) into buf[4 * nci * ncj] */
static void gint_1e_spvsp_accum(const GintContext *ctx, const GintPair *pair,
                                const double Rc[3], double xi,
                                double scale, double *buf) {
    int la = pair->la;
    int lb = pair->lb;
    int nci = gint_ncart(la);
    int ncj = gint_ncart(lb);
    size_t block = (size_t)nci * (size_t)ncj;
    if (pair->npair == 0 || scale == 0.0) return;

    int la1 = la + 1;
    int lb1 = lb + 1;
    int na_tot = la + 2;  /* 0..la+1 */
    int nb_tot = lb + 2;  /* 0..lb+1 */
    int m_max    = la + lb + 2;
    int h_stride = m_max + 1;

    GintCartPow pa_s[64], pb_s[64];
    GintCartPow *pa = (nci <= 64) ? pa_s : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pb_s : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(la, pa);
    gint_cart_powers(lb, pb);

    /* Fallback local GLAD table if caller passed pair with extra_la < 1 or extra_lb < 1 */
    bool have_extra = (pair->la_q >= la1 && pair->lb_q >= lb1);
    int  loc_stride = la1 + lb1 + 1;
    size_t loc_per_ax = (size_t)na_tot * (size_t)nb_tot * (size_t)loc_stride;
    double *loc_Q = have_extra ? NULL : (double *)malloc(3u * loc_per_ax * sizeof(double));

    /* Raw 1D GINTA table H_raw[3][na_tot][nb_tot][h_stride] */
    size_t raw_per_ax = (size_t)na_tot * (size_t)nb_tot;
    double *Hraw  = (double *)malloc(3u * raw_per_ax * (size_t)h_stride * sizeof(double));
    int    *Draw  = (int    *)malloc(3u * raw_per_ax * sizeof(int));

    /* Derived 1D GINTA tables for each axis and derivative type:
     *   dt = 0: (0,0) undifferentiated
     *   dt = 1: (1,0) bra differentiated
     *   dt = 2: (0,1) ket differentiated
     *   dt = 3: (1,1) both differentiated
     * Indexed by [3][4][la+1][lb+1][h_stride] */
    size_t drv_per_dt = (size_t)(la + 1) * (size_t)(lb + 1);
    double *Hdrv  = (double *)malloc(3u * 4u * drv_per_dt * (size_t)h_stride * sizeof(double));
    int    *Ddrv  = (int    *)malloc(3u * 4u * drv_per_dt * sizeof(int));

    double *Wboys = (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy   = (double *)malloc((size_t)(m_max + 1) * sizeof(double));

    double *buf0 = buf + 0u * block;
    double *buf1 = buf + 1u * block;
    double *buf2 = buf + 2u * block;
    double *buf3 = buf + 3u * block;

    for (int ip = 0; ip < pair->npair; ip++) {
        double g  = pair->gamma[ip];
        double ea = pair->alpha_a[ip];
        double eb = pair->alpha_b[ip];
        double m2ea = -2.0 * ea;
        double m2eb = -2.0 * eb;
        const double *Pp = &pair->P[ip * 3];

        double s[3] = { Pp[0] - Rc[0], Pp[1] - Rc[1], Pp[2] - Rc[2] };
        double s2   = s[0] * s[0] + s[1] * s[1] + s[2] * s[2];

        double nuc_factor = 0.0;
        fill_1e_nuc_weights(ctx, m_max, g, s2, xi, &nuc_factor, Wboys);
        double pref = scale * pair->K[ip] * nuc_factor;

        if (!have_extra) {
            for (int ax = 0; ax < 3; ax++) {
                double *Qd = loc_Q + (size_t)ax * loc_per_ax;
                memset(Qd, 0, loc_per_ax * sizeof(double));
                gint_glad_table_1d(Qd, la1, lb1,
                                   Pp[ax] - pair->Ra[ax], Pp[ax] - pair->Rb[ax],
                                   pair->inv_2gamma[ip]);
            }
        }

        /* Step 1: Build raw H_raw[ax][na][nb] for 0 <= na <= la+1, 0 <= nb <= lb+1 */
        for (int ax = 0; ax < 3; ax++) {
            double sax = s[ax];
            for (int na = 0; na <= la1; na++) {
                for (int nb = 0; nb <= lb1; nb++) {
                    const double *qsrc = have_extra
                        ? gint_pair_q1d(pair, ip, ax, na, nb)
                        : (loc_Q + (size_t)ax * loc_per_ax
                           + ((size_t)na * (size_t)nb_tot + (size_t)nb) * (size_t)loc_stride);
                    size_t ridx = (size_t)ax * raw_per_ax + (size_t)na * (size_t)nb_tot + (size_t)nb;
                    Draw[ridx] = gint_ginta_to_H(ctx, qsrc, na + nb, sax,
                                                 Hraw + ridx * (size_t)h_stride);
                }
            }
        }

        /* Step 2: Build derived H_drv[ax][dt][na][nb] for 0 <= na <= la, 0 <= nb <= lb */
        for (int ax = 0; ax < 3; ax++) {
            size_t rax_off = (size_t)ax * raw_per_ax;
            for (int na = 0; na <= la; na++) {
                for (int nb = 0; nb <= lb; nb++) {
                    size_t ab_idx = (size_t)na * (size_t)(lb + 1) + (size_t)nb;

                    /* Helper macro to fetch raw entry (ra, rb) */
                    #define RAW_D(ra, rb) Draw[rax_off + (size_t)(ra) * (size_t)nb_tot + (size_t)(rb)]
                    #define RAW_H(ra, rb) (Hraw + (rax_off + (size_t)(ra) * (size_t)nb_tot + (size_t)(rb)) * (size_t)h_stride)
                    #define DRV_IDX(dt) (((size_t)ax * 4u + (size_t)(dt)) * drv_per_dt + ab_idx)

                    /* dt = 0: (0,0) */
                    {
                        int d00 = RAW_D(na, nb);
                        size_t didx = DRV_IDX(0);
                        Ddrv[didx] = d00;
                        if (d00 >= 0) {
                            memcpy(Hdrv + didx * (size_t)h_stride, RAW_H(na, nb),
                                   (size_t)(d00 + 1) * sizeof(double));
                        }
                    }

                    /* dt = 1: (1,0) = na * H(na-1, nb) - 2*ea * H(na+1, nb) */
                    {
                        size_t didx = DRV_IDX(1);
                        double *dst = Hdrv + didx * (size_t)h_stride;
                        int dp = RAW_D(na + 1, nb);
                        int dm = (na > 0) ? RAW_D(na - 1, nb) : -1;
                        int dmax = (dp > dm) ? dp : dm;
                        if (dmax < 0) {
                            Ddrv[didx] = -1;
                        } else {
                            for (int k = 0; k <= dmax; k++) dst[k] = 0.0;
                            if (dp >= 0) {
                                const double *hp = RAW_H(na + 1, nb);
                                for (int k = 0; k <= dp; k++) dst[k] += m2ea * hp[k];
                            }
                            if (dm >= 0) {
                                const double *hm = RAW_H(na - 1, nb);
                                double cna = (double)na;
                                for (int k = 0; k <= dm; k++) dst[k] += cna * hm[k];
                            }
                            Ddrv[didx] = trim_poly_deg(dst, dmax);
                        }
                    }

                    /* dt = 2: (0,1) = nb * H(na, nb-1) - 2*eb * H(na, nb+1) */
                    {
                        size_t didx = DRV_IDX(2);
                        double *dst = Hdrv + didx * (size_t)h_stride;
                        int dp = RAW_D(na, nb + 1);
                        int dm = (nb > 0) ? RAW_D(na, nb - 1) : -1;
                        int dmax = (dp > dm) ? dp : dm;
                        if (dmax < 0) {
                            Ddrv[didx] = -1;
                        } else {
                            for (int k = 0; k <= dmax; k++) dst[k] = 0.0;
                            if (dp >= 0) {
                                const double *hp = RAW_H(na, nb + 1);
                                for (int k = 0; k <= dp; k++) dst[k] += m2eb * hp[k];
                            }
                            if (dm >= 0) {
                                const double *hm = RAW_H(na, nb - 1);
                                double cnb = (double)nb;
                                for (int k = 0; k <= dm; k++) dst[k] += cnb * hm[k];
                            }
                            Ddrv[didx] = trim_poly_deg(dst, dmax);
                        }
                    }

                    /* dt = 3: (1,1) = na*nb*H(na-1,nb-1) - 2*eb*na*H(na-1,nb+1)
                     *               - 2*ea*nb*H(na+1,nb-1) + 4*ea*eb*H(na+1,nb+1) */
                    {
                        size_t didx = DRV_IDX(3);
                        double *dst = Hdrv + didx * (size_t)h_stride;
                        int dpp = RAW_D(na + 1, nb + 1);
                        int dpm = (nb > 0) ? RAW_D(na + 1, nb - 1) : -1;
                        int dmp = (na > 0) ? RAW_D(na - 1, nb + 1) : -1;
                        int dmm = (na > 0 && nb > 0) ? RAW_D(na - 1, nb - 1) : -1;
                        int dmax = dpp;
                        if (dpm > dmax) dmax = dpm;
                        if (dmp > dmax) dmax = dmp;
                        if (dmm > dmax) dmax = dmm;
                        if (dmax < 0) {
                            Ddrv[didx] = -1;
                        } else {
                            for (int k = 0; k <= dmax; k++) dst[k] = 0.0;
                            if (dpp >= 0) {
                                const double *h = RAW_H(na + 1, nb + 1);
                                double c = 4.0 * ea * eb;
                                for (int k = 0; k <= dpp; k++) dst[k] += c * h[k];
                            }
                            if (dpm >= 0) {
                                const double *h = RAW_H(na + 1, nb - 1);
                                double c = m2ea * (double)nb;
                                for (int k = 0; k <= dpm; k++) dst[k] += c * h[k];
                            }
                            if (dmp >= 0) {
                                const double *h = RAW_H(na - 1, nb + 1);
                                double c = m2eb * (double)na;
                                for (int k = 0; k <= dmp; k++) dst[k] += c * h[k];
                            }
                            if (dmm >= 0) {
                                const double *h = RAW_H(na - 1, nb - 1);
                                double c = (double)(na * nb);
                                for (int k = 0; k <= dmm; k++) dst[k] += c * h[k];
                            }
                            Ddrv[didx] = trim_poly_deg(dst, dmax);
                        }
                    }

                    #undef RAW_D
                    #undef RAW_H
                    #undef DRV_IDX
                }
            }
        }

        /* Step 3: Contract all 9 <d_a mu | v_C | d_b nu> into W_0, W_x, W_y, W_z */
        for (int j = 0; j < ncj; j++) {
            int bx = pb[j].nx, by = pb[j].ny, bz = pb[j].nz;
            for (int i = 0; i < nci; i++) {
                size_t ix_ab = (size_t)pa[i].nx * (size_t)(lb + 1) + (size_t)bx;
                size_t iy_ab = (size_t)pa[i].ny * (size_t)(lb + 1) + (size_t)by;
                size_t iz_ab = (size_t)pa[i].nz * (size_t)(lb + 1) + (size_t)bz;

                #define GET_D(ax, dt, ab) Ddrv[(((size_t)(ax) * 4u + (size_t)(dt)) * drv_per_dt + (ab))]
                #define GET_H(ax, dt, ab) (Hdrv + (((size_t)(ax) * 4u + (size_t)(dt)) * drv_per_dt + (ab)) * (size_t)h_stride)

                double M[3][3];
                /* Diagonal (di == dj) */
                M[0][0] = contract_3d_H(GET_H(0, 3, ix_ab), GET_D(0, 3, ix_ab),
                                        GET_H(1, 0, iy_ab), GET_D(1, 0, iy_ab),
                                        GET_H(2, 0, iz_ab), GET_D(2, 0, iz_ab), Wboys, Hxy);
                M[1][1] = contract_3d_H(GET_H(0, 0, ix_ab), GET_D(0, 0, ix_ab),
                                        GET_H(1, 3, iy_ab), GET_D(1, 3, iy_ab),
                                        GET_H(2, 0, iz_ab), GET_D(2, 0, iz_ab), Wboys, Hxy);
                M[2][2] = contract_3d_H(GET_H(0, 0, ix_ab), GET_D(0, 0, ix_ab),
                                        GET_H(1, 0, iy_ab), GET_D(1, 0, iy_ab),
                                        GET_H(2, 3, iz_ab), GET_D(2, 3, iz_ab), Wboys, Hxy);

                /* Off-diagonal (di != dj) */
                M[0][1] = contract_3d_H(GET_H(0, 1, ix_ab), GET_D(0, 1, ix_ab),
                                        GET_H(1, 2, iy_ab), GET_D(1, 2, iy_ab),
                                        GET_H(2, 0, iz_ab), GET_D(2, 0, iz_ab), Wboys, Hxy);
                M[1][0] = contract_3d_H(GET_H(0, 2, ix_ab), GET_D(0, 2, ix_ab),
                                        GET_H(1, 1, iy_ab), GET_D(1, 1, iy_ab),
                                        GET_H(2, 0, iz_ab), GET_D(2, 0, iz_ab), Wboys, Hxy);
                M[0][2] = contract_3d_H(GET_H(0, 1, ix_ab), GET_D(0, 1, ix_ab),
                                        GET_H(1, 0, iy_ab), GET_D(1, 0, iy_ab),
                                        GET_H(2, 2, iz_ab), GET_D(2, 2, iz_ab), Wboys, Hxy);
                M[2][0] = contract_3d_H(GET_H(0, 2, ix_ab), GET_D(0, 2, ix_ab),
                                        GET_H(1, 0, iy_ab), GET_D(1, 0, iy_ab),
                                        GET_H(2, 1, iz_ab), GET_D(2, 1, iz_ab), Wboys, Hxy);
                M[1][2] = contract_3d_H(GET_H(0, 0, ix_ab), GET_D(0, 0, ix_ab),
                                        GET_H(1, 1, iy_ab), GET_D(1, 1, iy_ab),
                                        GET_H(2, 2, iz_ab), GET_D(2, 2, iz_ab), Wboys, Hxy);
                M[2][1] = contract_3d_H(GET_H(0, 0, ix_ab), GET_D(0, 0, ix_ab),
                                        GET_H(1, 2, iy_ab), GET_D(1, 2, iy_ab),
                                        GET_H(2, 1, iz_ab), GET_D(2, 1, iz_ab), Wboys, Hxy);

                #undef GET_D
                #undef GET_H

                size_t out_idx = (size_t)j * (size_t)nci + (size_t)i;
                buf0[out_idx] += pref * (M[0][0] + M[1][1] + M[2][2]);
                buf1[out_idx] += pref * (M[1][2] - M[2][1]);
                buf2[out_idx] += pref * (M[2][0] - M[0][2]);
                buf3[out_idx] += pref * (M[0][1] - M[1][0]);
            }
        }
    }

    free(Hxy);
    free(Wboys);
    free(Ddrv);
    free(Hdrv);
    free(Draw);
    free(Hraw);
    free(loc_Q);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
}

void gint_1e_spvsp_center(const GintContext *ctx, const GintPair *pair,
                          const double Rc[3], double xi, double *buf) {
    size_t block = (size_t)gint_ncart(pair->la) * (size_t)gint_ncart(pair->lb);
    memset(buf, 0, 4u * block * sizeof(double));
    gint_1e_spvsp_accum(ctx, pair, Rc, xi, 1.0, buf);
}

void gint_1e_spvsp_nuc(const GintContext *ctx, const GintMol *mol,
                       const GintPair *pair, const double *atm_xi, double *buf) {
    size_t block = (size_t)gint_ncart(pair->la) * (size_t)gint_ncart(pair->lb);
    memset(buf, 0, 4u * block * sizeof(double));
    for (int iatm = 0; iatm < mol->natm; iatm++) {
        double z = mol->atm_charge[iatm];
        if (z == 0.0) continue;
        double xi = atm_xi ? atm_xi[iatm] : 0.0;
        gint_1e_spvsp_accum(ctx, pair, &mol->atm_xyz[iatm * 3], xi, -z, buf);
    }
}

void gint_1e_spvsp_nuc_raw(const GintContext *ctx, const GintMol *mol,
                           const GintPair *pair, const double *atm_xi, double *buf) {
    size_t block4 = 4u * (size_t)gint_ncart(pair->la) * (size_t)gint_ncart(pair->lb);
    for (int iatm = 0; iatm < mol->natm; iatm++) {
        double xi = atm_xi ? atm_xi[iatm] : 0.0;
        gint_1e_spvsp_center(ctx, pair, &mol->atm_xyz[iatm * 3], xi,
                             buf + (size_t)iatm * block4);
    }
}

/* ============================================================================
 * P6. Relativistic One-Electron Property Integrals
 * ============================================================================ */

/* P6a. Nuclear magnetic: <mu | (r - R_N)_a / |r - R_N|^3 | d_j nu> (9 comps)
 * Since (r - R_N)_a / |r - R_N|^3 = -d/ds_a [1 / |r - R_N|] (s = P - R_N),
 * we shift Q along axis a by +1 (multiplying by -1) and apply ket derivative d_j. */
void gint_1e_nuc_mag_center(const GintContext *ctx, const GintPair *pair,
                            const double Rn[3], double xi, double *buf) {
    int la = pair->la, lb = pair->lb;
    int nci = gint_ncart(la), ncj = gint_ncart(lb);
    size_t block = (size_t)nci * (size_t)ncj;
    memset(buf, 0, 9u * block * sizeof(double));
    if (pair->npair == 0) return;

    int lb1    = lb + 1;
    int na_tot = la + 1;
    int nb_tot = lb + 2; /* 0..lb+1 */
    int m_max  = la + lb + 2; /* +1 ket deriv, +1 d/ds_a */
    int h_stride = m_max + 1;

    GintCartPow pa_s[64], pb_s[64];
    GintCartPow *pa = (nci <= 64) ? pa_s : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pb_s : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(la, pa);
    gint_cart_powers(lb, pb);

    bool have_extra = (pair->lb_q >= lb1);
    int  loc_stride = la + lb1 + 1;
    size_t loc_per_ax = (size_t)na_tot * (size_t)nb_tot * (size_t)loc_stride;
    double *loc_Q = have_extra ? NULL : (double *)malloc(3u * loc_per_ax * sizeof(double));

    /* Hdrv[ax][dt*2 + sh][na][nb][h_stride]: dt in {0=(0,0), 1=(0,1)}, sh in {0, 1} */
    size_t ab_tot = (size_t)(la + 1) * (size_t)(lb + 1);
    double *Hdrv  = (double *)malloc(3u * 4u * ab_tot * (size_t)h_stride * sizeof(double));
    int    *Ddrv  = (int    *)malloc(3u * 4u * ab_tot * sizeof(int));
    double *qtmp  = (double *)malloc((size_t)h_stride * sizeof(double));
    double *qshft = (double *)malloc((size_t)h_stride * sizeof(double));
    double *Wboys = (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy   = (double *)malloc((size_t)(m_max + 1) * sizeof(double));

    for (int ip = 0; ip < pair->npair; ip++) {
        double g    = pair->gamma[ip];
        double eb   = pair->alpha_b[ip];
        double m2eb = -2.0 * eb;
        const double *Pp = &pair->P[ip * 3];

        double s[3] = { Pp[0] - Rn[0], Pp[1] - Rn[1], Pp[2] - Rn[2] };
        double s2   = s[0]*s[0] + s[1]*s[1] + s[2]*s[2];

        double nuc_factor = 0.0;
        fill_1e_nuc_weights(ctx, m_max, g, s2, xi, &nuc_factor, Wboys);
        /* Minus sign: (r - R_N)_a / |r - R_N|^3 = -d/ds_a (1 / |r - R_N|) */
        double pref = -pair->K[ip] * nuc_factor;

        if (!have_extra) {
            for (int ax = 0; ax < 3; ax++) {
                double *Qd = loc_Q + (size_t)ax * loc_per_ax;
                memset(Qd, 0, loc_per_ax * sizeof(double));
                gint_glad_table_1d(Qd, la, lb1,
                                   Pp[ax] - pair->Ra[ax], Pp[ax] - pair->Rb[ax],
                                   pair->inv_2gamma[ip]);
            }
        }

        #define FETCH_Q(ax, ra, rb) \
            (have_extra ? gint_pair_q1d(pair, ip, (ax), (ra), (rb)) \
                        : (loc_Q + (size_t)(ax) * loc_per_ax \
                           + ((size_t)(ra) * (size_t)nb_tot + (size_t)(rb)) * (size_t)loc_stride))

        for (int ax = 0; ax < 3; ax++) {
            double sax = s[ax];
            for (int na = 0; na <= la; na++) {
                for (int nb = 0; nb <= lb; nb++) {
                    size_t ab = (size_t)na * (size_t)(lb + 1) + (size_t)nb;

                    /* dt = 0: undifferentiated (0,0) */
                    {
                        const double *q0 = FETCH_Q(ax, na, nb);
                        int deg = na + nb;
                        size_t i0 = ((size_t)ax * 4u + 0u) * ab_tot + ab;
                        size_t i1 = ((size_t)ax * 4u + 1u) * ab_tot + ab;
                        Ddrv[i0] = gint_ginta_to_H(ctx, q0, deg, sax, Hdrv + i0 * (size_t)h_stride);
                        qshft[0] = 0.0;
                        memcpy(qshft + 1, q0, (size_t)(deg + 1) * sizeof(double));
                        Ddrv[i1] = gint_ginta_to_H(ctx, qshft, deg + 1, sax, Hdrv + i1 * (size_t)h_stride);
                    }

                    /* dt = 1: ket differentiated (0,1) */
                    {
                        int dmax = na + nb + 1;
                        const double *qp = FETCH_Q(ax, na, nb + 1);
                        for (int k = 0; k <= dmax; k++) qtmp[k] = m2eb * qp[k];
                        if (nb > 0) {
                            const double *qm = FETCH_Q(ax, na, nb - 1);
                            int dm = na + nb - 1;
                            double c = (double)nb;
                            for (int k = 0; k <= dm; k++) qtmp[k] += c * qm[k];
                        }
                        int deg = trim_poly_deg(qtmp, dmax);
                        size_t i0 = ((size_t)ax * 4u + 2u) * ab_tot + ab;
                        size_t i1 = ((size_t)ax * 4u + 3u) * ab_tot + ab;
                        if (deg < 0) {
                            Ddrv[i0] = -1;
                            Ddrv[i1] = -1;
                        } else {
                            Ddrv[i0] = gint_ginta_to_H(ctx, qtmp, deg, sax, Hdrv + i0 * (size_t)h_stride);
                            qshft[0] = 0.0;
                            memcpy(qshft + 1, qtmp, (size_t)(deg + 1) * sizeof(double));
                            Ddrv[i1] = gint_ginta_to_H(ctx, qshft, deg + 1, sax, Hdrv + i1 * (size_t)h_stride);
                        }
                    }
                }
            }
        }
        #undef FETCH_Q

        #define GD(ax, dt, sh, ab) Ddrv[((size_t)(ax)*4u + (size_t)(dt)*2u + (size_t)(sh)) * ab_tot + (ab)]
        #define GH(ax, dt, sh, ab) (Hdrv + (((size_t)(ax)*4u + (size_t)(dt)*2u + (size_t)(sh)) * ab_tot + (ab)) * (size_t)h_stride)

        for (int j_ao = 0; j_ao < ncj; j_ao++) {
            int bx = pb[j_ao].nx, by = pb[j_ao].ny, bz = pb[j_ao].nz;
            for (int i_ao = 0; i_ao < nci; i_ao++) {
                size_t ix = (size_t)pa[i_ao].nx * (size_t)(lb + 1) + (size_t)bx;
                size_t iy = (size_t)pa[i_ao].ny * (size_t)(lb + 1) + (size_t)by;
                size_t iz = (size_t)pa[i_ao].nz * (size_t)(lb + 1) + (size_t)bz;
                size_t oidx = (size_t)j_ao * (size_t)nci + (size_t)i_ao;

                for (int a = 0; a < 3; a++) {
                    int s0 = (a == 0), s1 = (a == 1), s2_ = (a == 2);
                    for (int j = 0; j < 3; j++) {
                        int d0 = (j == 0), d1 = (j == 1), d2 = (j == 2);
                        double v = contract_3d_H(
                            GH(0, d0, s0, ix), GD(0, d0, s0, ix),
                            GH(1, d1, s1, iy), GD(1, d1, s1, iy),
                            GH(2, d2, s2_, iz), GD(2, d2, s2_, iz),
                            Wboys, Hxy);
                        buf[((size_t)a * 3u + (size_t)j) * block + oidx] += pref * v;
                    }
                }
            }
        }
        #undef GD
        #undef GH
    }

    free(Hxy);
    free(Wboys);
    free(qshft);
    free(qtmp);
    free(Ddrv);
    free(Hdrv);
    free(loc_Q);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
}

/* Helper for P6b / P6c: 1D overlap coefficient q[0] and 1st-moment coefficient
 * (multiplying by (x - O) via one GLAD step: q_mom[0] = shift * q[0] + q[1]) */
static inline double q1d_mom0(const double *q, int deg) {
    return (deg >= 0) ? q[0] : 0.0;
}

static inline double q1d_mom1(const double *q, int deg, double shift) {
    if (deg < 0) return 0.0;
    /* gint_glad_step(q, deg, shift, inv_2g) sets out[0] = shift * q[0] + q[1] */
    return shift * q[0] + ((deg >= 1) ? q[1] : 0.0);
}

static const double GINT_REL_PI_32 = 5.56832799683170784528; /* pi^(3/2) */

/* P6b. Magnetic dipole: <mu | (r - O)_a | d_j nu> (9 comps: buf[(a*3 + j)*block + oidx]) */
void gint_1e_mag_dip(const GintPair *pair, const double origin[3], double *buf) {
    int la = pair->la, lb = pair->lb;
    int nci = gint_ncart(la), ncj = gint_ncart(lb);
    size_t block = (size_t)nci * (size_t)ncj;
    memset(buf, 0, 9u * block * sizeof(double));
    if (pair->npair == 0) return;

    int lb1 = lb + 1;
    int nb_tot = lb + 2;
    GintCartPow pa_s[64], pb_s[64];
    GintCartPow *pa = (nci <= 64) ? pa_s : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pb_s : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(la, pa);
    gint_cart_powers(lb, pb);

    bool have_extra = (pair->lb_q >= lb1);
    int  loc_stride = la + lb1 + 1;
    size_t loc_per_ax = (size_t)(la + 1) * (size_t)nb_tot * (size_t)loc_stride;
    double *loc_Q = have_extra ? NULL : (double *)malloc(3u * loc_per_ax * sizeof(double));

    /* M[ax][dt*2 + m][na][nb]: dt in {0=(0,0), 1=(0,1)}, m in {0=ovl, 1=(r-O)} */
    size_t ab_tot = (size_t)(la + 1) * (size_t)(lb + 1);
    double *M1d = (double *)malloc(3u * 4u * ab_tot * sizeof(double));

    for (int ip = 0; ip < pair->npair; ip++) {
        double g    = pair->gamma[ip];
        double eb   = pair->alpha_b[ip];
        double m2eb = -2.0 * eb;
        double pref = pair->K[ip] * GINT_REL_PI_32 / (g * sqrt(g));
        const double *Pp = &pair->P[ip * 3];

        if (!have_extra) {
            for (int ax = 0; ax < 3; ax++) {
                double *Qd = loc_Q + (size_t)ax * loc_per_ax;
                memset(Qd, 0, loc_per_ax * sizeof(double));
                gint_glad_table_1d(Qd, la, lb1,
                                   Pp[ax] - pair->Ra[ax], Pp[ax] - pair->Rb[ax],
                                   pair->inv_2gamma[ip]);
            }
        }

        #define FETCH_Q(ax, ra, rb) \
            (have_extra ? gint_pair_q1d(pair, ip, (ax), (ra), (rb)) \
                        : (loc_Q + (size_t)(ax) * loc_per_ax \
                           + ((size_t)(ra) * (size_t)nb_tot + (size_t)(rb)) * (size_t)loc_stride))

        for (int ax = 0; ax < 3; ax++) {
            double shift = Pp[ax] - origin[ax];
            for (int na = 0; na <= la; na++) {
                for (int nb = 0; nb <= lb; nb++) {
                    size_t ab = (size_t)na * (size_t)(lb + 1) + (size_t)nb;
                    const double *q0 = FETCH_Q(ax, na, nb);
                    int d0 = na + nb;
                    M1d[((size_t)ax * 4u + 0u) * ab_tot + ab] = q1d_mom0(q0, d0);
                    M1d[((size_t)ax * 4u + 1u) * ab_tot + ab] = q1d_mom1(q0, d0, shift);

                    const double *qp = FETCH_Q(ax, na, nb + 1);
                    double m0 = m2eb * q1d_mom0(qp, d0 + 1);
                    double m1 = m2eb * q1d_mom1(qp, d0 + 1, shift);
                    if (nb > 0) {
                        const double *qm = FETCH_Q(ax, na, nb - 1);
                        m0 += (double)nb * q1d_mom0(qm, d0 - 1);
                        m1 += (double)nb * q1d_mom1(qm, d0 - 1, shift);
                    }
                    M1d[((size_t)ax * 4u + 2u) * ab_tot + ab] = m0;
                    M1d[((size_t)ax * 4u + 3u) * ab_tot + ab] = m1;
                }
            }
        }
        #undef FETCH_Q

        #define MV(ax, dt, m, ab) M1d[((size_t)(ax)*4u + (size_t)(dt)*2u + (size_t)(m)) * ab_tot + (ab)]
        for (int j_ao = 0; j_ao < ncj; j_ao++) {
            int bx = pb[j_ao].nx, by = pb[j_ao].ny, bz = pb[j_ao].nz;
            for (int i_ao = 0; i_ao < nci; i_ao++) {
                size_t ix = (size_t)pa[i_ao].nx * (size_t)(lb + 1) + (size_t)bx;
                size_t iy = (size_t)pa[i_ao].ny * (size_t)(lb + 1) + (size_t)by;
                size_t iz = (size_t)pa[i_ao].nz * (size_t)(lb + 1) + (size_t)bz;
                size_t oidx = (size_t)j_ao * (size_t)nci + (size_t)i_ao;

                for (int a = 0; a < 3; a++) {
                    int m0 = (a == 0), m1 = (a == 1), m2 = (a == 2);
                    for (int j = 0; j < 3; j++) {
                        int d0 = (j == 0), d1 = (j == 1), d2 = (j == 2);
                        double v = MV(0, d0, m0, ix) * MV(1, d1, m1, iy) * MV(2, d2, m2, iz);
                        buf[((size_t)a * 3u + (size_t)j) * block + oidx] += pref * v;
                    }
                }
            }
        }
        #undef MV
    }

    free(M1d);
    free(loc_Q);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
}

/* P6c. Electric dipole SS: <d_i mu | (r - O)_a | d_j nu> contracted into Omega^S_p
 *      12 comps: buf[(a * 4 + p) * block + oidx]  (a = 0,1,2; p = 0,1,2,3) */
void gint_1e_dip_ss(const GintPair *pair, const double origin[3], double *buf) {
    int la = pair->la, lb = pair->lb;
    int nci = gint_ncart(la), ncj = gint_ncart(lb);
    size_t block = (size_t)nci * (size_t)ncj;
    memset(buf, 0, 12u * block * sizeof(double));
    if (pair->npair == 0) return;

    int la1 = la + 1, lb1 = lb + 1;
    int na_tot = la + 2, nb_tot = lb + 2;
    GintCartPow pa_s[64], pb_s[64];
    GintCartPow *pa = (nci <= 64) ? pa_s : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pb_s : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(la, pa);
    gint_cart_powers(lb, pb);

    bool have_extra = (pair->la_q >= la1 && pair->lb_q >= lb1);
    int  loc_stride = la1 + lb1 + 1;
    size_t loc_per_ax = (size_t)na_tot * (size_t)nb_tot * (size_t)loc_stride;
    double *loc_Q = have_extra ? NULL : (double *)malloc(3u * loc_per_ax * sizeof(double));

    /* M[ax][dt*2 + m][na][nb]: dt in {0=(0,0), 1=(1,0), 2=(0,1), 3=(1,1)}, m in {0, 1} */
    size_t ab_tot = (size_t)(la + 1) * (size_t)(lb + 1);
    double *M1d = (double *)malloc(3u * 8u * ab_tot * sizeof(double));

    for (int ip = 0; ip < pair->npair; ip++) {
        double g    = pair->gamma[ip];
        double ea   = pair->alpha_a[ip];
        double eb   = pair->alpha_b[ip];
        double m2ea = -2.0 * ea;
        double m2eb = -2.0 * eb;
        double pref = pair->K[ip] * GINT_REL_PI_32 / (g * sqrt(g));
        const double *Pp = &pair->P[ip * 3];

        if (!have_extra) {
            for (int ax = 0; ax < 3; ax++) {
                double *Qd = loc_Q + (size_t)ax * loc_per_ax;
                memset(Qd, 0, loc_per_ax * sizeof(double));
                gint_glad_table_1d(Qd, la1, lb1,
                                   Pp[ax] - pair->Ra[ax], Pp[ax] - pair->Rb[ax],
                                   pair->inv_2gamma[ip]);
            }
        }

        #define FETCH_Q(ax, ra, rb) \
            (have_extra ? gint_pair_q1d(pair, ip, (ax), (ra), (rb)) \
                        : (loc_Q + (size_t)(ax) * loc_per_ax \
                           + ((size_t)(ra) * (size_t)nb_tot + (size_t)(rb)) * (size_t)loc_stride))

        for (int ax = 0; ax < 3; ax++) {
            double shift = Pp[ax] - origin[ax];
            for (int na = 0; na <= la; na++) {
                for (int nb = 0; nb <= lb; nb++) {
                    size_t ab = (size_t)na * (size_t)(lb + 1) + (size_t)nb;
                    int d0 = na + nb;

                    /* dt = 0: (0,0) */
                    {
                        const double *q = FETCH_Q(ax, na, nb);
                        M1d[((size_t)ax * 8u + 0u) * ab_tot + ab] = q1d_mom0(q, d0);
                        M1d[((size_t)ax * 8u + 1u) * ab_tot + ab] = q1d_mom1(q, d0, shift);
                    }
                    /* dt = 1: (1,0) */
                    {
                        const double *qp = FETCH_Q(ax, na + 1, nb);
                        double m0 = m2ea * q1d_mom0(qp, d0 + 1);
                        double m1 = m2ea * q1d_mom1(qp, d0 + 1, shift);
                        if (na > 0) {
                            const double *qm = FETCH_Q(ax, na - 1, nb);
                            m0 += (double)na * q1d_mom0(qm, d0 - 1);
                            m1 += (double)na * q1d_mom1(qm, d0 - 1, shift);
                        }
                        M1d[((size_t)ax * 8u + 2u) * ab_tot + ab] = m0;
                        M1d[((size_t)ax * 8u + 3u) * ab_tot + ab] = m1;
                    }
                    /* dt = 2: (0,1) */
                    {
                        const double *qp = FETCH_Q(ax, na, nb + 1);
                        double m0 = m2eb * q1d_mom0(qp, d0 + 1);
                        double m1 = m2eb * q1d_mom1(qp, d0 + 1, shift);
                        if (nb > 0) {
                            const double *qm = FETCH_Q(ax, na, nb - 1);
                            m0 += (double)nb * q1d_mom0(qm, d0 - 1);
                            m1 += (double)nb * q1d_mom1(qm, d0 - 1, shift);
                        }
                        M1d[((size_t)ax * 8u + 4u) * ab_tot + ab] = m0;
                        M1d[((size_t)ax * 8u + 5u) * ab_tot + ab] = m1;
                    }
                    /* dt = 3: (1,1) */
                    {
                        const double *qpp = FETCH_Q(ax, na + 1, nb + 1);
                        double m0 = 4.0 * ea * eb * q1d_mom0(qpp, d0 + 2);
                        double m1 = 4.0 * ea * eb * q1d_mom1(qpp, d0 + 2, shift);
                        if (nb > 0) {
                            const double *qpm = FETCH_Q(ax, na + 1, nb - 1);
                            m0 += m2ea * (double)nb * q1d_mom0(qpm, d0);
                            m1 += m2ea * (double)nb * q1d_mom1(qpm, d0, shift);
                        }
                        if (na > 0) {
                            const double *qmp = FETCH_Q(ax, na - 1, nb + 1);
                            m0 += m2eb * (double)na * q1d_mom0(qmp, d0);
                            m1 += m2eb * (double)na * q1d_mom1(qmp, d0, shift);
                        }
                        if (na > 0 && nb > 0) {
                            const double *qmm = FETCH_Q(ax, na - 1, nb - 1);
                            m0 += (double)(na * nb) * q1d_mom0(qmm, d0 - 2);
                            m1 += (double)(na * nb) * q1d_mom1(qmm, d0 - 2, shift);
                        }
                        M1d[((size_t)ax * 8u + 6u) * ab_tot + ab] = m0;
                        M1d[((size_t)ax * 8u + 7u) * ab_tot + ab] = m1;
                    }
                }
            }
        }
        #undef FETCH_Q

        #define MV8(ax, dt, m, ab) M1d[((size_t)(ax)*8u + (size_t)(dt)*2u + (size_t)(m)) * ab_tot + (ab)]
        for (int j_ao = 0; j_ao < ncj; j_ao++) {
            int bx = pb[j_ao].nx, by = pb[j_ao].ny, bz = pb[j_ao].nz;
            for (int i_ao = 0; i_ao < nci; i_ao++) {
                size_t ix = (size_t)pa[i_ao].nx * (size_t)(lb + 1) + (size_t)bx;
                size_t iy = (size_t)pa[i_ao].ny * (size_t)(lb + 1) + (size_t)by;
                size_t iz = (size_t)pa[i_ao].nz * (size_t)(lb + 1) + (size_t)bz;
                size_t oidx = (size_t)j_ao * (size_t)nci + (size_t)i_ao;

                for (int a = 0; a < 3; a++) {
                    int m0 = (a == 0), m1 = (a == 1), m2 = (a == 2);
                    double M[3][3];
                    M[0][0] = MV8(0,3,m0,ix) * MV8(1,0,m1,iy) * MV8(2,0,m2,iz);
                    M[1][1] = MV8(0,0,m0,ix) * MV8(1,3,m1,iy) * MV8(2,0,m2,iz);
                    M[2][2] = MV8(0,0,m0,ix) * MV8(1,0,m1,iy) * MV8(2,3,m2,iz);
                    M[0][1] = MV8(0,1,m0,ix) * MV8(1,2,m1,iy) * MV8(2,0,m2,iz);
                    M[1][0] = MV8(0,2,m0,ix) * MV8(1,1,m1,iy) * MV8(2,0,m2,iz);
                    M[0][2] = MV8(0,1,m0,ix) * MV8(1,0,m1,iy) * MV8(2,2,m2,iz);
                    M[2][0] = MV8(0,2,m0,ix) * MV8(1,0,m1,iy) * MV8(2,1,m2,iz);
                    M[1][2] = MV8(0,0,m0,ix) * MV8(1,1,m1,iy) * MV8(2,2,m2,iz);
                    M[2][1] = MV8(0,0,m0,ix) * MV8(1,2,m1,iy) * MV8(2,1,m2,iz);

                    buf[((size_t)a * 4u + 0u) * block + oidx] += pref * (M[0][0] + M[1][1] + M[2][2]);
                    buf[((size_t)a * 4u + 1u) * block + oidx] += pref * (M[1][2] - M[2][1]);
                    buf[((size_t)a * 4u + 2u) * block + oidx] += pref * (M[2][0] - M[0][2]);
                    buf[((size_t)a * 4u + 3u) * block + oidx] += pref * (M[0][1] - M[1][0]);
                }
            }
        }
        #undef MV8
    }

    free(M1d);
    free(loc_Q);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
}

/* ============================================================================
 * 3. Multi-Component Spherical Harmonic Transforms (original shell l)
 * ============================================================================ */
void gint_rel_transform_1e(const GintContext *ctx, int la, int lb,
                           GintSphOrder order, int ncomp,
                           const double *src_cart, double *dst_sph) {
    const GintAngTransform *Ti = gint_get_c2s(ctx, la, order);
    const GintAngTransform *Tj = gint_get_c2s(ctx, lb, order);
    if (!Ti || !Tj) return;
    size_t c_blk = (size_t)Ti->n_cart * (size_t)Tj->n_cart;
    size_t s_blk = (size_t)Ti->n_out  * (size_t)Tj->n_out;
    for (int comp = 0; comp < ncomp; comp++) {
        gint_ang_transform_1e(Ti, Tj,
                              src_cart + (size_t)comp * c_blk,
                              dst_sph  + (size_t)comp * s_blk);
    }
}

void gint_rel_transform_2e(const GintContext *ctx, int la, int lb, int lc, int ld,
                           GintSphOrder order, int ncomp,
                           const double *src_cart, double *dst_sph) {
    const GintAngTransform *Ti = gint_get_c2s(ctx, la, order);
    const GintAngTransform *Tj = gint_get_c2s(ctx, lb, order);
    const GintAngTransform *Tk = gint_get_c2s(ctx, lc, order);
    const GintAngTransform *Tl = gint_get_c2s(ctx, ld, order);
    if (!Ti || !Tj || !Tk || !Tl) return;
    size_t c_blk = (size_t)Ti->n_cart * (size_t)Tj->n_cart
                 * (size_t)Tk->n_cart * (size_t)Tl->n_cart;
    size_t s_blk = (size_t)Ti->n_out  * (size_t)Tj->n_out
                 * (size_t)Tk->n_out  * (size_t)Tl->n_out;
    for (int comp = 0; comp < ncomp; comp++) {
        gint_ang_transform_2e(Ti, Tj, Tk, Tl,
                              src_cart + (size_t)comp * c_blk,
                              dst_sph  + (size_t)comp * s_blk);
    }
}
