/*
 * ============================================================================
 * gint_1e.c  --  One-electron molecular integrals via Sasaki's GINT method
 * ============================================================================
 * All integrals operate on bare Cartesian monomials and a prebuilt GintPair:
 *   - Overlap <a|b> : Q_{x,ab}(0) * Q_{y,ab}(0) * Q_{z,ab}(0) * (pi/gamma)^(3/2)
 *   - Kinetic <a|-1/2 nabla^2|b> : exact Sasaki combination of (na +/- 2) and alpha_a*S
 *   - Multipole moments <a|(r - O)^m|b> : additional GLAD steps on Q_{ab}
 *   - Nuclear potential / E-field / EFG / arbitrary derivatives at R_C :
 *       exact analytic delta_2 -> infinity limit (no G2 = 2e40 hack!)
 *       using Sasaki's 1D GINTA A_{n,p} transform H_x, H_y, H_z and Boys F_k.
 * ============================================================================
 */
#include "gint.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double GINT_PI_32 = 5.56832799683170784528; /* pi^(3/2) */
static const double GINT_2PI   = 6.28318530717958647692; /* 2*pi */

/* ============================================================================
 * 1. Overlap <a|b>
 * ============================================================================ */
void gint_1e_ovl(const GintContext *ctx, const GintPair *pair, double *sbuf) {
    (void)ctx;
    int nci = gint_ncart(pair->la);
    int ncj = gint_ncart(pair->lb);
    int ntot = nci * ncj;
    memset(sbuf, 0, (size_t)ntot * sizeof(double));
    if (pair->npair == 0) return;

    GintCartPow pow_a_stack[64], pow_b_stack[64];
    GintCartPow *pa = (nci <= 64) ? pow_a_stack : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pow_b_stack : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(pair->la, pa);
    gint_cart_powers(pair->lb, pb);

    for (int ip = 0; ip < pair->npair; ip++) {
        double g    = pair->gamma[ip];
        double pref = pair->K[ip] * GINT_PI_32 / (g * sqrt(g));

        for (int j = 0; j < ncj; j++) {
            int bx = pb[j].nx, by = pb[j].ny, bz = pb[j].nz;
            for (int i = 0; i < nci; i++) {
                double qx0 = gint_pair_q1d(pair, ip, 0, pa[i].nx, bx)[0];
                double qy0 = gint_pair_q1d(pair, ip, 1, pa[i].ny, by)[0];
                double qz0 = gint_pair_q1d(pair, ip, 2, pa[i].nz, bz)[0];
                sbuf[j * nci + i] += pref * qx0 * qy0 * qz0;
            }
        }
    }

    if (pa != pow_a_stack) free(pa);
    if (pb != pow_b_stack) free(pb);
}

/* ============================================================================
 * 2. Overlap <a|b> and Kinetic <a|-1/2 nabla^2|b>
 *
 * Uses Sasaki's exact formula (original FVALUE lines 165-185):
 *   -1/2 d^2/dx^2 [(x-Xa)^n exp(-a(x-Xa)^2)]
 *     = a*(2n+1) chi(n) - 1/2 * n(n-1) chi(n-2) - 2*a^2 chi(n+2)
 * Because Q1d is built up to la+2 (when pair->la_q >= la+2), all three terms
 * are read directly from Q1d[0] in a single pass with zero extra GLAD work!
 * ============================================================================ */
void gint_1e_ovl_kin(const GintContext *ctx, const GintPair *pair,
                     double *sbuf, double *tbuf) {
    (void)ctx;
    int nci  = gint_ncart(pair->la);
    int ncj  = gint_ncart(pair->lb);
    int ntot = nci * ncj;
    if (sbuf) memset(sbuf, 0, (size_t)ntot * sizeof(double));
    if (tbuf) memset(tbuf, 0, (size_t)ntot * sizeof(double));
    if (pair->npair == 0) return;

    GintCartPow pow_a_stack[64], pow_b_stack[64];
    GintCartPow *pa = (nci <= 64) ? pow_a_stack : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pow_b_stack : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(pair->la, pa);
    gint_cart_powers(pair->lb, pb);

    bool have_extra = (pair->la_q >= pair->la + 2);
    int  loc_la     = pair->la + 2;
    int  loc_stride = loc_la + pair->lb + 1;
    size_t loc_sz   = (size_t)(loc_la + 1) * (size_t)(pair->lb + 1) * (size_t)loc_stride;
    double *loc_Q   = have_extra ? NULL : (double *)malloc(3u * loc_sz * sizeof(double));

    double mid_factor = (double)(2 * pair->la + 3);

    for (int ip = 0; ip < pair->npair; ip++) {
        double g    = pair->gamma[ip];
        double ea   = pair->alpha_a[ip];
        double pref = pair->K[ip] * GINT_PI_32 / (g * sqrt(g));
        double two_ea2 = 2.0 * ea * ea;

        if (!have_extra) {
            const double *Pp = &pair->P[ip * 3];
            for (int d = 0; d < 3; d++) {
                double *Qd = loc_Q + (size_t)d * loc_sz;
                memset(Qd, 0, loc_sz * sizeof(double));
                gint_glad_table_1d(Qd, loc_la, pair->lb,
                                   Pp[d] - pair->Ra[d], Pp[d] - pair->Rb[d],
                                   pair->inv_2gamma[ip]);
            }
        }

        for (int j = 0; j < ncj; j++) {
            int bx = pb[j].nx, by = pb[j].ny, bz = pb[j].nz;
            for (int i = 0; i < nci; i++) {
                int ax = pa[i].nx, ay = pa[i].ny, az = pa[i].nz;
                double qx0, qy0, qz0;
                double qx_p2, qy_p2, qz_p2;
                double qx_m2 = 0.0, qy_m2 = 0.0, qz_m2 = 0.0;

                if (have_extra) {
                    qx0   = gint_pair_q1d(pair, ip, 0, ax,     bx)[0];
                    qy0   = gint_pair_q1d(pair, ip, 1, ay,     by)[0];
                    qz0   = gint_pair_q1d(pair, ip, 2, az,     bz)[0];
                    qx_p2 = gint_pair_q1d(pair, ip, 0, ax + 2, bx)[0];
                    qy_p2 = gint_pair_q1d(pair, ip, 1, ay + 2, by)[0];
                    qz_p2 = gint_pair_q1d(pair, ip, 2, az + 2, bz)[0];
                    if (ax >= 2) qx_m2 = gint_pair_q1d(pair, ip, 0, ax - 2, bx)[0];
                    if (ay >= 2) qy_m2 = gint_pair_q1d(pair, ip, 1, ay - 2, by)[0];
                    if (az >= 2) qz_m2 = gint_pair_q1d(pair, ip, 2, az - 2, bz)[0];
                } else {
                    int nb1 = pair->lb + 1;
                    const double *Qx = loc_Q + 0u * loc_sz;
                    const double *Qy = loc_Q + 1u * loc_sz;
                    const double *Qz = loc_Q + 2u * loc_sz;
                    qx0   = Qx[(ax     * nb1 + bx) * loc_stride];
                    qy0   = Qy[(ay     * nb1 + by) * loc_stride];
                    qz0   = Qz[(az     * nb1 + bz) * loc_stride];
                    qx_p2 = Qx[((ax+2) * nb1 + bx) * loc_stride];
                    qy_p2 = Qy[((ay+2) * nb1 + by) * loc_stride];
                    qz_p2 = Qz[((az+2) * nb1 + bz) * loc_stride];
                    if (ax >= 2) qx_m2 = Qx[((ax-2) * nb1 + bx) * loc_stride];
                    if (ay >= 2) qy_m2 = Qy[((ay-2) * nb1 + by) * loc_stride];
                    if (az >= 2) qz_m2 = Qz[((az-2) * nb1 + bz) * loc_stride];
                }

                double s_val = pref * qx0 * qy0 * qz0;
                if (sbuf) sbuf[j * nci + i] += s_val;

                if (tbuf) {
                    double t_val = ea * mid_factor * (qx0 * qy0 * qz0)
                                 - two_ea2 * (qx_p2 * qy0 * qz0
                                            + qx0 * qy_p2 * qz0
                                            + qx0 * qy0 * qz_p2);
                    if (ax >= 2) t_val -= 0.5 * (double)(ax * (ax - 1)) * qx_m2 * qy0 * qz0;
                    if (ay >= 2) t_val -= 0.5 * (double)(ay * (ay - 1)) * qx0 * qy_m2 * qz0;
                    if (az >= 2) t_val -= 0.5 * (double)(az * (az - 1)) * qx0 * qy0 * qz_m2;
                    tbuf[j * nci + i] += pref * t_val;
                }
            }
        }
    }

    free(loc_Q);
    if (pa != pow_a_stack) free(pa);
    if (pb != pow_b_stack) free(pb);
}

/* ============================================================================
 * 3. Arbitrary-order Multipole Moments around origin O[3]
 *
 * Uses Sasaki's GLAD recurrence directly: multiplying Q_{axis}^{(na,nb)} by
 * (x - O_axis)^m via m calls to gint_glad_step(shift = P - O, inv_2gamma)
 * and reading the degree-0 coefficient q[0].
 * ============================================================================ */
void gint_1e_moment_single(const GintPair *pair, const double origin[3],
                           int mx, int my, int mz, double *buf) {
    int nci  = gint_ncart(pair->la);
    int ncj  = gint_ncart(pair->lb);
    int ntot = nci * ncj;
    memset(buf, 0, (size_t)ntot * sizeof(double));
    if (pair->npair == 0) return;

    int mvec[3] = { mx, my, mz };
    int max_m = mx;
    if (my > max_m) max_m = my;
    if (mz > max_m) max_m = mz;

    GintCartPow pow_a_stack[64], pow_b_stack[64];
    GintCartPow *pa = (nci <= 64) ? pow_a_stack : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pow_b_stack : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(pair->la, pa);
    gint_cart_powers(pair->lb, pb);

    int na1 = pair->la + 1;
    int nb1 = pair->lb + 1;
    double *M1d = (double *)malloc(3u * (size_t)na1 * (size_t)nb1 * sizeof(double));
    int max_deg = pair->la + pair->lb + max_m;
    double *qtmp = (double *)malloc((size_t)(max_deg + 1) * sizeof(double));

    for (int ip = 0; ip < pair->npair; ip++) {
        double g      = pair->gamma[ip];
        double inv_2g = pair->inv_2gamma[ip];
        double pref   = pair->K[ip] * GINT_PI_32 / (g * sqrt(g));
        const double *Pp = &pair->P[ip * 3];

        /* Precompute 1D shifted moment 0-th coefficients M1d[axis, na, nb] */
        for (int d = 0; d < 3; d++) {
            double shift = Pp[d] - origin[d];
            int md = mvec[d];
            for (int na = 0; na <= pair->la; na++) {
                for (int nb = 0; nb <= pair->lb; nb++) {
                    const double *qsrc = gint_pair_q1d(pair, ip, d, na, nb);
                    int deg = na + nb;
                    if (md == 0) {
                        M1d[(d * na1 + na) * nb1 + nb] = qsrc[0];
                    } else {
                        memcpy(qtmp, qsrc, (size_t)(deg + 1) * sizeof(double));
                        for (int step = 0; step < md; step++) {
                            gint_glad_step(qtmp, deg + step, shift, inv_2g);
                        }
                        M1d[(d * na1 + na) * nb1 + nb] = qtmp[0];
                    }
                }
            }
        }

        for (int j = 0; j < ncj; j++) {
            int bx = pb[j].nx, by = pb[j].ny, bz = pb[j].nz;
            for (int i = 0; i < nci; i++) {
                double vx = M1d[(0 * na1 + pa[i].nx) * nb1 + bx];
                double vy = M1d[(1 * na1 + pa[i].ny) * nb1 + by];
                double vz = M1d[(2 * na1 + pa[i].nz) * nb1 + bz];
                buf[j * nci + i] += pref * vx * vy * vz;
            }
        }
    }

    free(qtmp);
    free(M1d);
    if (pa != pow_a_stack) free(pa);
    if (pb != pow_b_stack) free(pb);
}

void gint_1e_moments(const GintPair *pair, const double origin[3],
                     double *dbuf, double *qbuf) {
    int block = gint_ncart(pair->la) * gint_ncart(pair->lb);
    if (dbuf) {
        gint_1e_moment_single(pair, origin, 1, 0, 0, dbuf + 0 * block);
        gint_1e_moment_single(pair, origin, 0, 1, 0, dbuf + 1 * block);
        gint_1e_moment_single(pair, origin, 0, 0, 1, dbuf + 2 * block);
    }
    if (qbuf) {
        gint_1e_moment_single(pair, origin, 2, 0, 0, qbuf + 0 * block);
        gint_1e_moment_single(pair, origin, 1, 1, 0, qbuf + 1 * block);
        gint_1e_moment_single(pair, origin, 1, 0, 1, qbuf + 2 * block);
        gint_1e_moment_single(pair, origin, 0, 2, 0, qbuf + 3 * block);
        gint_1e_moment_single(pair, origin, 0, 1, 1, qbuf + 4 * block);
        gint_1e_moment_single(pair, origin, 0, 0, 2, qbuf + 5 * block);
    }
}

/* ============================================================================
 * 4. Nuclear Attraction, Electric Field, Field Gradient (exact delta_2 -> inf)
 *
 * Evaluates (d/ds_x)^dx (d/ds_y)^dy (d/ds_z)^dz V(R_C) with s = R_ab - R_C:
 *   V_deriv = (2*pi / gamma) * K_ab * sum_k h_k (-2*gamma)^k F_k(gamma * s^2)
 * where H = H_x H_y H_z is obtained by Sasaki's GINTA transform on the
 * degree-shifted 1D polynomials (d/ds_a)^{d_a} Q_{a,ab}(d/ds_a).
 * ============================================================================ */
static void gint_1e_pot_deriv_accum(const GintContext *ctx, const GintPair *pair,
                                    const double Rc[3], int dx, int dy, int dz,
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

    GintCartPow pow_a_stack[64], pow_b_stack[64];
    GintCartPow *pa = (nci <= 64) ? pow_a_stack : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pow_b_stack : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(pair->la, pa);
    gint_cart_powers(pair->lb, pb);

    /* 1D H_axis table: [3][na1][nb1][h_stride] + effective degree [3][na1][nb1] */
    size_t h_per_axis = (size_t)na1 * (size_t)nb1 * (size_t)h_stride;
    double *H1d   = (double *)malloc(3u * h_per_axis * sizeof(double));
    int    *Hdeg  = (int    *)malloc(3u * (size_t)na1 * (size_t)nb1 * sizeof(int));
    double *qshft = (double *)malloc((size_t)h_stride * sizeof(double));
    double *Wboys = (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy   = (double *)malloc((size_t)(m_max + 1) * sizeof(double));

    for (int ip = 0; ip < pair->npair; ip++) {
        double g    = pair->gamma[ip];
        double pref = scale * pair->K[ip] * (GINT_2PI / g);
        const double *Pp = &pair->P[ip * 3];

        double s[3] = { Pp[0] - Rc[0], Pp[1] - Rc[1], Pp[2] - Rc[2] };
        double s2   = s[0]*s[0] + s[1]*s[1] + s[2]*s[2];
        double T    = g * s2;

        /* Boys function weighted by (-2 * gamma)^k */
        gint_boys_eval(ctx, m_max, T, Wboys);
        double ws    = 1.0;
        double m2g   = -2.0 * g;
        for (int k = 0; k <= m_max; k++) {
            Wboys[k] *= ws;
            ws *= m2g;
        }

        /* Build 1D H_axis polynomials via Sasaki GINTA for all (na, nb) */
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

        /* Contract H_x * H_y * H_z with Wboys for every Cartesian component (i, j) */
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
    if (pa != pow_a_stack) free(pa);
    if (pb != pow_b_stack) free(pb);
}

void gint_1e_pot_deriv(const GintContext *ctx, const GintPair *pair,
                       const double Rc[3], int dx, int dy, int dz, double *buf) {
    int ntot = gint_ncart(pair->la) * gint_ncart(pair->lb);
    memset(buf, 0, (size_t)ntot * sizeof(double));
    gint_1e_pot_deriv_accum(ctx, pair, Rc, dx, dy, dz, 1.0, buf);
}

void gint_1e_pot_center(const GintContext *ctx, const GintPair *pair,
                        const double Rc[3], double *vbuf) {
    gint_1e_pot_deriv(ctx, pair, Rc, 0, 0, 0, vbuf);
}

void gint_1e_nuc(const GintContext *ctx, const GintMol *mol,
                 const GintPair *pair, double *vbuf) {
    int ntot = gint_ncart(pair->la) * gint_ncart(pair->lb);
    memset(vbuf, 0, (size_t)ntot * sizeof(double));
    for (int iatm = 0; iatm < mol->natm; iatm++) {
        double z = mol->atm_charge[iatm];
        if (z == 0.0) continue;
        gint_1e_pot_deriv_accum(ctx, pair, &mol->atm_xyz[iatm * 3],
                                0, 0, 0, -z, vbuf);
    }
}

void gint_1e_nuc_raw(const GintContext *ctx, const GintMol *mol,
                     const GintPair *pair, double *vbuf) {
    int block = gint_ncart(pair->la) * gint_ncart(pair->lb);
    for (int iatm = 0; iatm < mol->natm; iatm++) {
        gint_1e_pot_center(ctx, pair, &mol->atm_xyz[iatm * 3],
                           vbuf + (size_t)iatm * (size_t)block);
    }
}

void gint_1e_efield(const GintContext *ctx, const GintPair *pair,
                    const double Rc[3], double *ebuf) {
    int block = gint_ncart(pair->la) * gint_ncart(pair->lb);
    gint_1e_pot_deriv(ctx, pair, Rc, 1, 0, 0, ebuf + 0 * block);
    gint_1e_pot_deriv(ctx, pair, Rc, 0, 1, 0, ebuf + 1 * block);
    gint_1e_pot_deriv(ctx, pair, Rc, 0, 0, 1, ebuf + 2 * block);
}

void gint_1e_efg(const GintContext *ctx, const GintPair *pair,
                 const double Rc[3], double *gbuf) {
    int block = gint_ncart(pair->la) * gint_ncart(pair->lb);
    gint_1e_pot_deriv(ctx, pair, Rc, 2, 0, 0, gbuf + 0 * block);
    gint_1e_pot_deriv(ctx, pair, Rc, 1, 1, 0, gbuf + 1 * block);
    gint_1e_pot_deriv(ctx, pair, Rc, 1, 0, 1, gbuf + 2 * block);
    gint_1e_pot_deriv(ctx, pair, Rc, 0, 2, 0, gbuf + 3 * block);
    gint_1e_pot_deriv(ctx, pair, Rc, 0, 1, 1, gbuf + 4 * block);
    gint_1e_pot_deriv(ctx, pair, Rc, 0, 0, 2, gbuf + 5 * block);
}
