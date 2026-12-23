/*
 * ============================================================================
 * gint_rel_2e.c  --  Relativistic 2-electron integrals (P2, P3, P4 & Schwarz)
 * ============================================================================
 * Implements bare-Cartesian shell-quartet kernels via Sasaki's 1D GLAD + FIAB
 * + GINTA pipeline:
 *   - P2: gint_2e_ssll     (4  comps: (Omega^S_p | Omega^L))
 *   - P2: gint_2e_ssss     (16 comps: (Omega^S_p | Omega^S_q))
 *   - P3: gint_2e_gaunt    (9  comps: G_{ab} = (mu d_a nu | 1/r12 | lam d_b sig))
 *   - P3: gint_2e_gaunt_16 (16 comps: C_{pq} = sum_{a,j,l} U^p_{aj} U^q_{al} G_{jl})
 *   - P4: gint_2e_gauge    (16 comps: C_{pq} = sum_{a,b,j,l} U^p_{aj} U^q_{bl}
 *                                             (mu d_j nu | d_a d_b r12 | lam d_l sig))
 *   - Schwarz upper bounds: gint_rel_schwarz_{ll, ss, ls}
 *
 * Pure C11, zero mutable globals, fully thread-safe.
 * ============================================================================
 */
#include "gint_rel.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

static const double GINT_REL_2PI_52 = 34.98683665524972569304; /* 2 * pi^(5/2) */

/* ============================================================================
 * Common 1D Helpers
 * ============================================================================ */

static inline int trim_deg(const double *p, int dmax) {
    int d = dmax;
    while (d >= 0 && p[d] == 0.0) d--;
    return d;
}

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

/* Fill weighted radial basis W_k for Coulomb (1/r12) */
static inline void fill_coulomb_weights(const GintContext *ctx, int m_max,
                                        double mu, double T, double *Wboys) {
    gint_boys_eval(ctx, m_max, T, Wboys);
    double ws   = 1.0;
    double m2mu = -2.0 * mu;
    for (int k = 0; k <= m_max; k++) {
        Wboys[k] *= ws;
        ws *= m2mu;
    }
}

/* Fill weighted radial basis W_k for r12 (Breit gauge kernel):
 *   W_0 = [(1 + T) F_0(T) - T F_1(T)] / mu
 *   W_k = (-2*mu)^(k-1) [F_{k-1}(T) - F_k(T)]   (k >= 1) */
static inline void fill_r12_weights(const GintContext *ctx, int m_max,
                                    double mu, double T, double *Wboys) {
    int fm = (m_max < 1) ? 1 : m_max;
    double f_stack[64];
    double *F = (fm + 1 <= 64) ? f_stack : (double *)malloc((size_t)(fm + 1) * sizeof(double));
    gint_boys_eval(ctx, fm, T, F);
    Wboys[0] = ((1.0 + T) * F[0] - T * F[1]) / mu;
    double ws   = 1.0;
    double m2mu = -2.0 * mu;
    for (int k = 1; k <= m_max; k++) {
        Wboys[k] = ws * (F[k - 1] - F[k]);
        ws *= m2mu;
    }
    if (F != f_stack) free(F);
}

/* Build 1D derivative-combined GLAD polynomials for a single primitive pair ip:
 *   need_mask bit 0: dt=0 (0,0) undifferentiated
 *   need_mask bit 1: dt=1 (1,0) bra derivative
 *   need_mask bit 2: dt=2 (0,1) ket derivative
 *   need_mask bit 3: dt=3 (1,1) both derivatives
 * Output Qdrv[ax][dt][na][nb][q_stride], Ddrv[ax][dt][na][nb]. */
static void build_pair_qdrv_1d(const GintPair *pair, int ip,
                               int extra_la, int extra_lb,
                               unsigned int need_mask,
                               int q_stride,
                               double *Qdrv, int *Ddrv,
                               double *loc_Q_scratch) {
    int la = pair->la, lb = pair->lb;
    int la_req = la + extra_la;
    int lb_req = lb + extra_lb;
    bool have_extra = (pair->la_q >= la_req && pair->lb_q >= lb_req);

    int loc_nb1    = lb_req + 1;
    int loc_stride = la_req + lb_req + 1;
    size_t loc_per_ax = (size_t)(la_req + 1) * (size_t)loc_nb1 * (size_t)loc_stride;

    if (!have_extra) {
        const double *Pp = &pair->P[ip * 3];
        for (int ax = 0; ax < 3; ax++) {
            double *Qd = loc_Q_scratch + (size_t)ax * loc_per_ax;
            memset(Qd, 0, loc_per_ax * sizeof(double));
            gint_glad_table_1d(Qd, la_req, lb_req,
                               Pp[ax] - pair->Ra[ax], Pp[ax] - pair->Rb[ax],
                               pair->inv_2gamma[ip]);
        }
    }

    double ea = pair->alpha_a[ip];
    double eb = pair->alpha_b[ip];
    double m2ea = -2.0 * ea;
    double m2eb = -2.0 * eb;
    size_t ab_tot = (size_t)(la + 1) * (size_t)(lb + 1);

    #define FETCH_Q(ax, ra, rb) \
        (have_extra ? gint_pair_q1d(pair, ip, (ax), (ra), (rb)) \
                    : (loc_Q_scratch + (size_t)(ax) * loc_per_ax \
                       + ((size_t)(ra) * (size_t)loc_nb1 + (size_t)(rb)) * (size_t)loc_stride))

    for (int ax = 0; ax < 3; ax++) {
        for (int na = 0; na <= la; na++) {
            for (int nb = 0; nb <= lb; nb++) {
                size_t ab = (size_t)na * (size_t)(lb + 1) + (size_t)nb;

                /* dt = 0: (0,0) */
                if (need_mask & 1u) {
                    size_t idx = ((size_t)ax * 4u + 0u) * ab_tot + ab;
                    int d = na + nb;
                    double *dst = Qdrv + idx * (size_t)q_stride;
                    memcpy(dst, FETCH_Q(ax, na, nb), (size_t)(d + 1) * sizeof(double));
                    Ddrv[idx] = trim_deg(dst, d);
                }

                /* dt = 1: (1,0) */
                if (need_mask & 2u) {
                    size_t idx = ((size_t)ax * 4u + 1u) * ab_tot + ab;
                    int dmax = na + 1 + nb;
                    double *dst = Qdrv + idx * (size_t)q_stride;
                    const double *qp = FETCH_Q(ax, na + 1, nb);
                    for (int k = 0; k <= dmax; k++) dst[k] = m2ea * qp[k];
                    if (na > 0) {
                        const double *qm = FETCH_Q(ax, na - 1, nb);
                        int dm = (na - 1) + nb;
                        double c = (double)na;
                        for (int k = 0; k <= dm; k++) dst[k] += c * qm[k];
                    }
                    Ddrv[idx] = trim_deg(dst, dmax);
                }

                /* dt = 2: (0,1) */
                if (need_mask & 4u) {
                    size_t idx = ((size_t)ax * 4u + 2u) * ab_tot + ab;
                    int dmax = na + nb + 1;
                    double *dst = Qdrv + idx * (size_t)q_stride;
                    const double *qp = FETCH_Q(ax, na, nb + 1);
                    for (int k = 0; k <= dmax; k++) dst[k] = m2eb * qp[k];
                    if (nb > 0) {
                        const double *qm = FETCH_Q(ax, na, nb - 1);
                        int dm = na + (nb - 1);
                        double c = (double)nb;
                        for (int k = 0; k <= dm; k++) dst[k] += c * qm[k];
                    }
                    Ddrv[idx] = trim_deg(dst, dmax);
                }

                /* dt = 3: (1,1) */
                if (need_mask & 8u) {
                    size_t idx = ((size_t)ax * 4u + 3u) * ab_tot + ab;
                    int dmax = na + 1 + nb + 1;
                    double *dst = Qdrv + idx * (size_t)q_stride;
                    const double *qpp = FETCH_Q(ax, na + 1, nb + 1);
                    double cpp = 4.0 * ea * eb;
                    for (int k = 0; k <= dmax; k++) dst[k] = cpp * qpp[k];
                    if (nb > 0) {
                        const double *qpm = FETCH_Q(ax, na + 1, nb - 1);
                        int dpm = (na + 1) + (nb - 1);
                        double cpm = m2ea * (double)nb;
                        for (int k = 0; k <= dpm; k++) dst[k] += cpm * qpm[k];
                    }
                    if (na > 0) {
                        const double *qmp = FETCH_Q(ax, na - 1, nb + 1);
                        int dmp = (na - 1) + (nb + 1);
                        double cmp = m2eb * (double)na;
                        for (int k = 0; k <= dmp; k++) dst[k] += cmp * qmp[k];
                    }
                    if (na > 0 && nb > 0) {
                        const double *qmm = FETCH_Q(ax, na - 1, nb - 1);
                        int dmm = (na - 1) + (nb - 1);
                        double cmm = (double)(na * nb);
                        for (int k = 0; k <= dmm; k++) dst[k] += cmm * qmm[k];
                    }
                    Ddrv[idx] = trim_deg(dst, dmax);
                }
            }
        }
    }
    #undef FETCH_Q
}

/* ============================================================================
 * P2a. (SS|LL) -- 4 real quaternion components: buf[p * ntot + qidx]
 * ============================================================================ */
void gint_2e_ssll(const GintContext *ctx,
                  const GintPair *pair_ab, const GintPair *pair_cd,
                  double *buf) {
    int la = pair_ab->la, lb = pair_ab->lb;
    int lc = pair_cd->la, ld = pair_cd->lb;
    int nca = gint_ncart(la), ncb = gint_ncart(lb);
    int ncc = gint_ncart(lc), ncd = gint_ncart(ld);
    size_t ntot = (size_t)nca * (size_t)ncb * (size_t)ncc * (size_t)ncd;

    memset(buf, 0, 4u * ntot * sizeof(double));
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
    int qab_stride = la + lb + 3;
    int m_max      = la + lb + lc + ld + 2;
    int h_stride   = m_max + 1;

    size_t ab_tot = (size_t)na1 * (size_t)nb1;
    size_t n4d    = ab_tot * (size_t)nc1 * (size_t)nd1;
    size_t s_nc   = (size_t)nd1;
    size_t s_nb   = (size_t)nc1 * s_nc;
    size_t s_na   = (size_t)nb1 * s_nb;

    double *Qab  = (double *)malloc(3u * 4u * ab_tot * (size_t)qab_stride * sizeof(double));
    int    *Dab  = (int    *)malloc(3u * 4u * ab_tot * sizeof(int));
    size_t loc_ab_sz = 3u * (size_t)(la + 2) * (size_t)(lb + 2) * (size_t)(la + lb + 3);
    double *loc_ab = (pair_ab->la_q >= la + 1 && pair_ab->lb_q >= lb + 1)
                   ? NULL : (double *)malloc(loc_ab_sz * sizeof(double));

    /* H1d[ax][dt_ab][idx4][h_stride] */
    size_t h_dt_len = n4d * (size_t)h_stride;
    double *H1d   = (double *)malloc(3u * 4u * h_dt_len * sizeof(double));
    int    *Hdeg  = (int    *)malloc(3u * 4u * n4d * sizeof(int));
    double *Qtmp  = (double *)malloc((size_t)h_stride * sizeof(double));
    double *Wboys = (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy   = (double *)malloc((size_t)(m_max + 1) * sizeof(double));

    double *buf0 = buf + 0u * ntot;
    double *buf1 = buf + 1u * ntot;
    double *buf2 = buf + 2u * ntot;
    double *buf3 = buf + 3u * ntot;

    for (int ip = 0; ip < pair_ab->npair; ip++) {
        double g1 = pair_ab->gamma[ip];
        double k1 = pair_ab->K[ip];
        const double *P1 = &pair_ab->P[ip * 3];

        build_pair_qdrv_1d(pair_ab, ip, 1, 1, 0xFu, qab_stride, Qab, Dab, loc_ab);

        for (int iq = 0; iq < pair_cd->npair; iq++) {
            double g2   = pair_cd->gamma[iq];
            double gsum = g1 + g2;
            double mu   = (g1 * g2) / gsum;
            const double *P2 = &pair_cd->P[iq * 3];

            double s[3] = { P1[0] - P2[0], P1[1] - P2[1], P1[2] - P2[2] };
            double s2   = s[0]*s[0] + s[1]*s[1] + s[2]*s[2];
            double T    = mu * s2;
            double pref = (GINT_REL_2PI_52 / (g1 * g2 * sqrt(gsum))) * k1 * pair_cd->K[iq];

            fill_coulomb_weights(ctx, m_max, mu, T, Wboys);

            /* Build 1D H tables for ax=0..2, dt=0..3 */
            for (int ax = 0; ax < 3; ax++) {
                double sax = s[ax];
                for (int dt = 0; dt < 4; dt++) {
                    double *Hdt = H1d  + ((size_t)ax * 4u + (size_t)dt) * h_dt_len;
                    int    *Ddt = Hdeg + ((size_t)ax * 4u + (size_t)dt) * n4d;
                    size_t q_base = ((size_t)ax * 4u + (size_t)dt) * ab_tot;

                    for (int na = 0; na <= la; na++) {
                        for (int nb = 0; nb <= lb; nb++) {
                            size_t ab_i = (size_t)na * (size_t)nb1 + (size_t)nb;
                            int dab = Dab[q_base + ab_i];
                            const double *q_ab = Qab + (q_base + ab_i) * (size_t)qab_stride;
                            size_t off_ab = (size_t)na * s_na + (size_t)nb * s_nb;

                            for (int nc = 0; nc <= lc; nc++) {
                                for (int nd = 0; nd <= ld; nd++) {
                                    size_t idx4 = off_ab + (size_t)nc * s_nc + (size_t)nd;
                                    if (dab < 0) {
                                        Ddt[idx4] = -1;
                                        continue;
                                    }
                                    const double *q_cd = gint_pair_q1d(pair_cd, iq, ax, nc, nd);
                                    int dcd = nc + nd;
                                    gint_poly_mul_neg(q_ab, dab, q_cd, dcd, Qtmp);
                                    Ddt[idx4] = gint_ginta_to_H(ctx, Qtmp, dab + dcd, sax,
                                                                Hdt + idx4 * (size_t)h_stride);
                                }
                            }
                        }
                    }
                }
            }

            /* Contract into 4 quaternion components per Cartesian quartet */
            #define HD(ax, dt, ix) Hdeg[((size_t)(ax) * 4u + (size_t)(dt)) * n4d + (ix)]
            #define HP(ax, dt, ix) (H1d + (((size_t)(ax) * 4u + (size_t)(dt)) * n4d + (ix)) * (size_t)h_stride)

            for (int id = 0; id < ncd; id++) {
                size_t b_d = (size_t)id * (size_t)ncc;
                for (int ic = 0; ic < ncc; ic++) {
                    size_t ox_cd = (size_t)pc[ic].nx * s_nc + (size_t)pd[id].nx;
                    size_t oy_cd = (size_t)pc[ic].ny * s_nc + (size_t)pd[id].ny;
                    size_t oz_cd = (size_t)pc[ic].nz * s_nc + (size_t)pd[id].nz;
                    size_t b_cd = (b_d + (size_t)ic) * (size_t)ncb;

                    for (int ib = 0; ib < ncb; ib++) {
                        size_t ox_bcd = (size_t)pb[ib].nx * s_nb + ox_cd;
                        size_t oy_bcd = (size_t)pb[ib].ny * s_nb + oy_cd;
                        size_t oz_bcd = (size_t)pb[ib].nz * s_nb + oz_cd;
                        size_t b_bcd = (b_cd + (size_t)ib) * (size_t)nca;

                        for (int ia = 0; ia < nca; ia++) {
                            size_t ix = (size_t)pa[ia].nx * s_na + ox_bcd;
                            size_t iy = (size_t)pa[ia].ny * s_na + oy_bcd;
                            size_t iz = (size_t)pa[ia].nz * s_na + oz_bcd;

                            double M[3][3];
                            M[0][0] = contract_3d_H(HP(0,3,ix), HD(0,3,ix), HP(1,0,iy), HD(1,0,iy), HP(2,0,iz), HD(2,0,iz), Wboys, Hxy);
                            M[1][1] = contract_3d_H(HP(0,0,ix), HD(0,0,ix), HP(1,3,iy), HD(1,3,iy), HP(2,0,iz), HD(2,0,iz), Wboys, Hxy);
                            M[2][2] = contract_3d_H(HP(0,0,ix), HD(0,0,ix), HP(1,0,iy), HD(1,0,iy), HP(2,3,iz), HD(2,3,iz), Wboys, Hxy);

                            M[0][1] = contract_3d_H(HP(0,1,ix), HD(0,1,ix), HP(1,2,iy), HD(1,2,iy), HP(2,0,iz), HD(2,0,iz), Wboys, Hxy);
                            M[1][0] = contract_3d_H(HP(0,2,ix), HD(0,2,ix), HP(1,1,iy), HD(1,1,iy), HP(2,0,iz), HD(2,0,iz), Wboys, Hxy);
                            M[0][2] = contract_3d_H(HP(0,1,ix), HD(0,1,ix), HP(1,0,iy), HD(1,0,iy), HP(2,2,iz), HD(2,2,iz), Wboys, Hxy);
                            M[2][0] = contract_3d_H(HP(0,2,ix), HD(0,2,ix), HP(1,0,iy), HD(1,0,iy), HP(2,1,iz), HD(2,1,iz), Wboys, Hxy);
                            M[1][2] = contract_3d_H(HP(0,0,ix), HD(0,0,ix), HP(1,1,iy), HD(1,1,iy), HP(2,2,iz), HD(2,2,iz), Wboys, Hxy);
                            M[2][1] = contract_3d_H(HP(0,0,ix), HD(0,0,ix), HP(1,2,iy), HD(1,2,iy), HP(2,1,iz), HD(2,1,iz), Wboys, Hxy);

                            size_t qidx = b_bcd + (size_t)ia;
                            buf0[qidx] += pref * (M[0][0] + M[1][1] + M[2][2]);
                            buf1[qidx] += pref * (M[1][2] - M[2][1]);
                            buf2[qidx] += pref * (M[2][0] - M[0][2]);
                            buf3[qidx] += pref * (M[0][1] - M[1][0]);
                        }
                    }
                }
            }
            #undef HD
            #undef HP
        }
    }

    free(Hxy);
    free(Wboys);
    free(Qtmp);
    free(Hdeg);
    free(H1d);
    free(loc_ab);
    free(Dab);
    free(Qab);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
    if (pc != pc_s) free(pc);
    if (pd != pd_s) free(pd);
}

/* ============================================================================
 * P2b. (SS|SS) -- 16 real quaternion components: buf[(q*4 + p) * ntot + qidx]
 * ============================================================================ */
void gint_2e_ssss(const GintContext *ctx,
                  const GintPair *pair_ab, const GintPair *pair_cd,
                  double *buf) {
    int la = pair_ab->la, lb = pair_ab->lb;
    int lc = pair_cd->la, ld = pair_cd->lb;
    int nca = gint_ncart(la), ncb = gint_ncart(lb);
    int ncc = gint_ncart(lc), ncd = gint_ncart(ld);
    size_t ntot = (size_t)nca * (size_t)ncb * (size_t)ncc * (size_t)ncd;

    memset(buf, 0, 16u * ntot * sizeof(double));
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
    int qab_stride = la + lb + 3;
    int qcd_stride = lc + ld + 3;
    int m_max      = la + lb + lc + ld + 4;
    int h_stride   = m_max + 1;

    size_t ab_tot = (size_t)na1 * (size_t)nb1;
    size_t cd_tot = (size_t)nc1 * (size_t)nd1;
    size_t n4d    = ab_tot * cd_tot;
    size_t s_nc   = (size_t)nd1;
    size_t s_nb   = (size_t)nc1 * s_nc;
    size_t s_na   = (size_t)nb1 * s_nb;

    double *Qab = (double *)malloc(3u * 4u * ab_tot * (size_t)qab_stride * sizeof(double));
    int    *Dab = (int    *)malloc(3u * 4u * ab_tot * sizeof(int));
    double *Qcd = (double *)malloc(3u * 4u * cd_tot * (size_t)qcd_stride * sizeof(double));
    int    *Dcd = (int    *)malloc(3u * 4u * cd_tot * sizeof(int));

    size_t loc_ab_sz = 3u * (size_t)(la + 2) * (size_t)(lb + 2) * (size_t)(la + lb + 3);
    size_t loc_cd_sz = 3u * (size_t)(lc + 2) * (size_t)(ld + 2) * (size_t)(lc + ld + 3);
    double *loc_ab = (pair_ab->la_q >= la + 1 && pair_ab->lb_q >= lb + 1)
                   ? NULL : (double *)malloc(loc_ab_sz * sizeof(double));
    double *loc_cd = (pair_cd->la_q >= lc + 1 && pair_cd->lb_q >= ld + 1)
                   ? NULL : (double *)malloc(loc_cd_sz * sizeof(double));

    /* H1d[ax][dt1 * 4 + dt2][idx4][h_stride] */
    size_t h_dt_len = n4d * (size_t)h_stride;
    double *H1d   = (double *)malloc(3u * 16u * h_dt_len * sizeof(double));
    int    *Hdeg  = (int    *)malloc(3u * 16u * n4d * sizeof(int));
    double *Qtmp  = (double *)malloc((size_t)h_stride * sizeof(double));
    double *Wboys = (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy   = (double *)malloc((size_t)(m_max + 1) * sizeof(double));

    /* Mapping from pair-derivative index d in 0..8 -> (di, dj) and per-axis dt in 0..3 */
    static const int pair_dt[9][3] = {
        {3, 0, 0}, {1, 2, 0}, {1, 0, 2},
        {2, 1, 0}, {0, 3, 0}, {0, 1, 2},
        {2, 0, 1}, {0, 2, 1}, {0, 0, 3}
    };

    for (int ip = 0; ip < pair_ab->npair; ip++) {
        double g1 = pair_ab->gamma[ip];
        double k1 = pair_ab->K[ip];
        const double *P1 = &pair_ab->P[ip * 3];

        build_pair_qdrv_1d(pair_ab, ip, 1, 1, 0xFu, qab_stride, Qab, Dab, loc_ab);

        for (int iq = 0; iq < pair_cd->npair; iq++) {
            double g2   = pair_cd->gamma[iq];
            double gsum = g1 + g2;
            double mu   = (g1 * g2) / gsum;
            const double *P2 = &pair_cd->P[iq * 3];

            double s[3] = { P1[0] - P2[0], P1[1] - P2[1], P1[2] - P2[2] };
            double s2   = s[0]*s[0] + s[1]*s[1] + s[2]*s[2];
            double T    = mu * s2;
            double pref = (GINT_REL_2PI_52 / (g1 * g2 * sqrt(gsum))) * k1 * pair_cd->K[iq];

            fill_coulomb_weights(ctx, m_max, mu, T, Wboys);
            build_pair_qdrv_1d(pair_cd, iq, 1, 1, 0xFu, qcd_stride, Qcd, Dcd, loc_cd);

            for (int ax = 0; ax < 3; ax++) {
                double sax = s[ax];
                for (int dt1 = 0; dt1 < 4; dt1++) {
                    size_t q1_base = ((size_t)ax * 4u + (size_t)dt1) * ab_tot;
                    for (int dt2 = 0; dt2 < 4; dt2++) {
                        size_t q2_base = ((size_t)ax * 4u + (size_t)dt2) * cd_tot;
                        size_t slot = (size_t)ax * 16u + (size_t)dt1 * 4u + (size_t)dt2;
                        double *Hdt = H1d  + slot * h_dt_len;
                        int    *Ddt = Hdeg + slot * n4d;

                        for (int na = 0; na <= la; na++) {
                            for (int nb = 0; nb <= lb; nb++) {
                                size_t ab_i = (size_t)na * (size_t)nb1 + (size_t)nb;
                                int dab = Dab[q1_base + ab_i];
                                const double *q_ab = Qab + (q1_base + ab_i) * (size_t)qab_stride;
                                size_t off_ab = (size_t)na * s_na + (size_t)nb * s_nb;

                                for (int nc = 0; nc <= lc; nc++) {
                                    for (int nd = 0; nd <= ld; nd++) {
                                        size_t cd_i = (size_t)nc * (size_t)nd1 + (size_t)nd;
                                        size_t idx4 = off_ab + (size_t)nc * s_nc + (size_t)nd;
                                        int dcd = Dcd[q2_base + cd_i];
                                        if (dab < 0 || dcd < 0) {
                                            Ddt[idx4] = -1;
                                            continue;
                                        }
                                        const double *q_cd = Qcd + (q2_base + cd_i) * (size_t)qcd_stride;
                                        gint_poly_mul_neg(q_ab, dab, q_cd, dcd, Qtmp);
                                        Ddt[idx4] = gint_ginta_to_H(ctx, Qtmp, dab + dcd, sax,
                                                                    Hdt + idx4 * (size_t)h_stride);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            #define HD16(ax, d1, d2, ix) Hdeg[((size_t)(ax)*16u + (size_t)(d1)*4u + (size_t)(d2)) * n4d + (ix)]
            #define HP16(ax, d1, d2, ix) (H1d + (((size_t)(ax)*16u + (size_t)(d1)*4u + (size_t)(d2)) * n4d + (ix)) * (size_t)h_stride)

            for (int id = 0; id < ncd; id++) {
                size_t b_d = (size_t)id * (size_t)ncc;
                for (int ic = 0; ic < ncc; ic++) {
                    size_t ox_cd = (size_t)pc[ic].nx * s_nc + (size_t)pd[id].nx;
                    size_t oy_cd = (size_t)pc[ic].ny * s_nc + (size_t)pd[id].ny;
                    size_t oz_cd = (size_t)pc[ic].nz * s_nc + (size_t)pd[id].nz;
                    size_t b_cd = (b_d + (size_t)ic) * (size_t)ncb;

                    for (int ib = 0; ib < ncb; ib++) {
                        size_t ox_bcd = (size_t)pb[ib].nx * s_nb + ox_cd;
                        size_t oy_bcd = (size_t)pb[ib].ny * s_nb + oy_cd;
                        size_t oz_bcd = (size_t)pb[ib].nz * s_nb + oz_cd;
                        size_t b_bcd = (b_cd + (size_t)ib) * (size_t)nca;

                        for (int ia = 0; ia < nca; ia++) {
                            size_t ix = (size_t)pa[ia].nx * s_na + ox_bcd;
                            size_t iy = (size_t)pa[ia].ny * s_na + oy_bcd;
                            size_t iz = (size_t)pa[ia].nz * s_na + oz_bcd;

                            /* Evaluate 9x9 matrix M[r1][r2], then reduce bra (9->4) & ket (9->4) */
                            double B4x9[4][9];
                            for (int r2 = 0; r2 < 9; r2++) {
                                int c0 = pair_dt[r2][0], c1 = pair_dt[r2][1], c2 = pair_dt[r2][2];
                                double m[9];
                                for (int r1 = 0; r1 < 9; r1++) {
                                    int a0 = pair_dt[r1][0], a1 = pair_dt[r1][1], a2 = pair_dt[r1][2];
                                    m[r1] = contract_3d_H(
                                        HP16(0, a0, c0, ix), HD16(0, a0, c0, ix),
                                        HP16(1, a1, c1, iy), HD16(1, a1, c1, iy),
                                        HP16(2, a2, c2, iz), HD16(2, a2, c2, iz),
                                        Wboys, Hxy);
                                }
                                B4x9[0][r2] = m[0] + m[4] + m[8]; /* xx + yy + zz */
                                B4x9[1][r2] = m[5] - m[7];        /* yz - zy */
                                B4x9[2][r2] = m[6] - m[2];        /* zx - xz */
                                B4x9[3][r2] = m[1] - m[3];        /* xy - yx */
                            }

                            size_t qidx = b_bcd + (size_t)ia;
                            for (int p = 0; p < 4; p++) {
                                const double *b = B4x9[p];
                                buf[(0u * 4u + (size_t)p) * ntot + qidx] += pref * (b[0] + b[4] + b[8]);
                                buf[(1u * 4u + (size_t)p) * ntot + qidx] += pref * (b[5] - b[7]);
                                buf[(2u * 4u + (size_t)p) * ntot + qidx] += pref * (b[6] - b[2]);
                                buf[(3u * 4u + (size_t)p) * ntot + qidx] += pref * (b[1] - b[3]);
                            }
                        }
                    }
                }
            }
            #undef HD16
            #undef HP16
        }
    }

    free(Hxy);
    free(Wboys);
    free(Qtmp);
    free(Hdeg);
    free(H1d);
    free(loc_cd);
    free(loc_ab);
    free(Dcd);
    free(Qcd);
    free(Dab);
    free(Qab);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
    if (pc != pc_s) free(pc);
    if (pd != pd_s) free(pd);
}

/* ============================================================================
 * P3. Gaunt: G_{ab}(mu nu | lam sig) = (mu d_a nu | 1/r12 | lam d_b sig)
 *     9 components: buf[(a * 3 + b) * ntot + qidx]
 * ============================================================================ */
void gint_2e_gaunt(const GintContext *ctx,
                   const GintPair *pair_ab, const GintPair *pair_cd,
                   double *buf) {
    int la = pair_ab->la, lb = pair_ab->lb;
    int lc = pair_cd->la, ld = pair_cd->lb;
    int nca = gint_ncart(la), ncb = gint_ncart(lb);
    int ncc = gint_ncart(lc), ncd = gint_ncart(ld);
    size_t ntot = (size_t)nca * (size_t)ncb * (size_t)ncc * (size_t)ncd;

    memset(buf, 0, 9u * ntot * sizeof(double));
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
    int qab_stride = la + lb + 2;
    int qcd_stride = lc + ld + 2;
    int m_max      = la + lb + lc + ld + 2;
    int h_stride   = m_max + 1;

    size_t ab_tot = (size_t)na1 * (size_t)nb1;
    size_t cd_tot = (size_t)nc1 * (size_t)nd1;
    size_t n4d    = ab_tot * cd_tot;
    size_t s_nc   = (size_t)nd1;
    size_t s_nb   = (size_t)nc1 * s_nc;
    size_t s_na   = (size_t)nb1 * s_nb;

    /* Need dt=0 (0,0) and dt=2 (0,1) only (mask = 0x5) */
    double *Qab = (double *)malloc(3u * 4u * ab_tot * (size_t)qab_stride * sizeof(double));
    int    *Dab = (int    *)malloc(3u * 4u * ab_tot * sizeof(int));
    double *Qcd = (double *)malloc(3u * 4u * cd_tot * (size_t)qcd_stride * sizeof(double));
    int    *Dcd = (int    *)malloc(3u * 4u * cd_tot * sizeof(int));

    size_t loc_ab_sz = 3u * (size_t)(la + 1) * (size_t)(lb + 2) * (size_t)(la + lb + 2);
    size_t loc_cd_sz = 3u * (size_t)(lc + 1) * (size_t)(ld + 2) * (size_t)(lc + ld + 2);
    double *loc_ab = (pair_ab->lb_q >= lb + 1) ? NULL : (double *)malloc(loc_ab_sz * sizeof(double));
    double *loc_cd = (pair_cd->lb_q >= ld + 1) ? NULL : (double *)malloc(loc_cd_sz * sizeof(double));

    /* H1d[ax][b1*2 + b2][idx4][h_stride] where b1,b2 in {0 (undiff), 1 (ket-diff)} */
    size_t h_dt_len = n4d * (size_t)h_stride;
    double *H1d   = (double *)malloc(3u * 4u * h_dt_len * sizeof(double));
    int    *Hdeg  = (int    *)malloc(3u * 4u * n4d * sizeof(int));
    double *Qtmp  = (double *)malloc((size_t)h_stride * sizeof(double));
    double *Wboys = (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy   = (double *)malloc((size_t)(m_max + 1) * sizeof(double));

    static const int dt_map[2] = { 0, 2 }; /* 0 -> (0,0), 1 -> (0,1) */

    for (int ip = 0; ip < pair_ab->npair; ip++) {
        double g1 = pair_ab->gamma[ip];
        double k1 = pair_ab->K[ip];
        const double *P1 = &pair_ab->P[ip * 3];

        build_pair_qdrv_1d(pair_ab, ip, 0, 1, 0x5u, qab_stride, Qab, Dab, loc_ab);

        for (int iq = 0; iq < pair_cd->npair; iq++) {
            double g2   = pair_cd->gamma[iq];
            double gsum = g1 + g2;
            double mu   = (g1 * g2) / gsum;
            const double *P2 = &pair_cd->P[iq * 3];

            double s[3] = { P1[0] - P2[0], P1[1] - P2[1], P1[2] - P2[2] };
            double s2   = s[0]*s[0] + s[1]*s[1] + s[2]*s[2];
            double T    = mu * s2;
            double pref = (GINT_REL_2PI_52 / (g1 * g2 * sqrt(gsum))) * k1 * pair_cd->K[iq];

            fill_coulomb_weights(ctx, m_max, mu, T, Wboys);
            build_pair_qdrv_1d(pair_cd, iq, 0, 1, 0x5u, qcd_stride, Qcd, Dcd, loc_cd);

            for (int ax = 0; ax < 3; ax++) {
                double sax = s[ax];
                for (int b1 = 0; b1 < 2; b1++) {
                    size_t q1_base = ((size_t)ax * 4u + (size_t)dt_map[b1]) * ab_tot;
                    for (int b2 = 0; b2 < 2; b2++) {
                        size_t q2_base = ((size_t)ax * 4u + (size_t)dt_map[b2]) * cd_tot;
                        size_t slot = (size_t)ax * 4u + (size_t)b1 * 2u + (size_t)b2;
                        double *Hdt = H1d  + slot * h_dt_len;
                        int    *Ddt = Hdeg + slot * n4d;

                        for (int na = 0; na <= la; na++) {
                            for (int nb = 0; nb <= lb; nb++) {
                                size_t ab_i = (size_t)na * (size_t)nb1 + (size_t)nb;
                                int dab = Dab[q1_base + ab_i];
                                const double *q_ab = Qab + (q1_base + ab_i) * (size_t)qab_stride;
                                size_t off_ab = (size_t)na * s_na + (size_t)nb * s_nb;

                                for (int nc = 0; nc <= lc; nc++) {
                                    for (int nd = 0; nd <= ld; nd++) {
                                        size_t cd_i = (size_t)nc * (size_t)nd1 + (size_t)nd;
                                        size_t idx4 = off_ab + (size_t)nc * s_nc + (size_t)nd;
                                        int dcd = Dcd[q2_base + cd_i];
                                        if (dab < 0 || dcd < 0) {
                                            Ddt[idx4] = -1;
                                            continue;
                                        }
                                        const double *q_cd = Qcd + (q2_base + cd_i) * (size_t)qcd_stride;
                                        gint_poly_mul_neg(q_ab, dab, q_cd, dcd, Qtmp);
                                        Ddt[idx4] = gint_ginta_to_H(ctx, Qtmp, dab + dcd, sax,
                                                                    Hdt + idx4 * (size_t)h_stride);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            #define HD4(ax, b1, b2, ix) Hdeg[((size_t)(ax)*4u + (size_t)(b1)*2u + (size_t)(b2)) * n4d + (ix)]
            #define HP4(ax, b1, b2, ix) (H1d + (((size_t)(ax)*4u + (size_t)(b1)*2u + (size_t)(b2)) * n4d + (ix)) * (size_t)h_stride)

            for (int id = 0; id < ncd; id++) {
                size_t b_d = (size_t)id * (size_t)ncc;
                for (int ic = 0; ic < ncc; ic++) {
                    size_t ox_cd = (size_t)pc[ic].nx * s_nc + (size_t)pd[id].nx;
                    size_t oy_cd = (size_t)pc[ic].ny * s_nc + (size_t)pd[id].ny;
                    size_t oz_cd = (size_t)pc[ic].nz * s_nc + (size_t)pd[id].nz;
                    size_t b_cd = (b_d + (size_t)ic) * (size_t)ncb;

                    for (int ib = 0; ib < ncb; ib++) {
                        size_t ox_bcd = (size_t)pb[ib].nx * s_nb + ox_cd;
                        size_t oy_bcd = (size_t)pb[ib].ny * s_nb + oy_cd;
                        size_t oz_bcd = (size_t)pb[ib].nz * s_nb + oz_cd;
                        size_t b_bcd = (b_cd + (size_t)ib) * (size_t)nca;

                        for (int ia = 0; ia < nca; ia++) {
                            size_t ix = (size_t)pa[ia].nx * s_na + ox_bcd;
                            size_t iy = (size_t)pa[ia].ny * s_na + oy_bcd;
                            size_t iz = (size_t)pa[ia].nz * s_na + oz_bcd;
                            size_t qidx = b_bcd + (size_t)ia;

                            for (int a = 0; a < 3; a++) {
                                int a0 = (a == 0), a1 = (a == 1), a2 = (a == 2);
                                for (int b = 0; b < 3; b++) {
                                    int c0 = (b == 0), c1 = (b == 1), c2 = (b == 2);
                                    double v = contract_3d_H(
                                        HP4(0, a0, c0, ix), HD4(0, a0, c0, ix),
                                        HP4(1, a1, c1, iy), HD4(1, a1, c1, iy),
                                        HP4(2, a2, c2, iz), HD4(2, a2, c2, iz),
                                        Wboys, Hxy);
                                    buf[((size_t)a * 3u + (size_t)b) * ntot + qidx] += pref * v;
                                }
                            }
                        }
                    }
                }
            }
            #undef HD4
            #undef HP4
        }
    }

    free(Hxy);
    free(Wboys);
    free(Qtmp);
    free(Hdeg);
    free(H1d);
    free(loc_cd);
    free(loc_ab);
    free(Dcd);
    free(Qcd);
    free(Dab);
    free(Qab);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
    if (pc != pc_s) free(pc);
    if (pd != pd_s) free(pd);
}

/* Sparse representation of U^p_{a,j}:
 *   p = 0: (a,j) in {(0,0,+1), (1,1,+1), (2,2,+1)}
 *   p = 1: (a,j) in {(1,2,+1), (2,1,-1)}
 *   p = 2: (a,j) in {(2,0,+1), (0,2,-1)}
 *   p = 3: (a,j) in {(0,1,+1), (1,0,-1)} */
typedef struct { int n; int a[3]; int j[3]; double w[3]; } UTerm;
static const UTerm GINT_U_TABLE[4] = {
    { 3, {0, 1, 2}, {0, 1, 2}, { 1.0,  1.0,  1.0} },
    { 2, {1, 2, 0}, {2, 1, 0}, { 1.0, -1.0,  0.0} },
    { 2, {2, 0, 0}, {0, 2, 0}, { 1.0, -1.0,  0.0} },
    { 2, {0, 1, 0}, {1, 0, 0}, { 1.0, -1.0,  0.0} }
};

void gint_2e_gaunt_16(const GintContext *ctx,
                      const GintPair *pair_ab, const GintPair *pair_cd,
                      double *buf) {
    size_t ntot = (size_t)gint_ncart(pair_ab->la) * (size_t)gint_ncart(pair_ab->lb)
                * (size_t)gint_ncart(pair_cd->la) * (size_t)gint_ncart(pair_cd->lb);
    memset(buf, 0, 16u * ntot * sizeof(double));
    if (pair_ab->npair == 0 || pair_cd->npair == 0) return;

    double *G9 = (double *)malloc(9u * ntot * sizeof(double));
    if (!G9) return;
    gint_2e_gaunt(ctx, pair_ab, pair_cd, G9);

    for (int q = 0; q < 4; q++) {
        const UTerm *uq = &GINT_U_TABLE[q];
        for (int p = 0; p < 4; p++) {
            const UTerm *up = &GINT_U_TABLE[p];
            double *dst = buf + ((size_t)q * 4u + (size_t)p) * ntot;
            for (int iu = 0; iu < up->n; iu++) {
                int a = up->a[iu], j = up->j[iu];
                double wp = up->w[iu];
                for (int ju = 0; ju < uq->n; ju++) {
                    if (uq->a[ju] != a) continue; /* delta_{a,b} for Gaunt */
                    int l = uq->j[ju];
                    double w = wp * uq->w[ju];
                    const double *src = G9 + ((size_t)j * 3u + (size_t)l) * ntot;
                    for (size_t k = 0; k < ntot; k++) {
                        dst[k] += w * src[k];
                    }
                }
            }
        }
    }
    free(G9);
}

/* ============================================================================
 * P4. Breit Gauge: C_{pq} = sum_{a,b,j,l} U^p_{aj} U^q_{bl}
 *                           (mu d_j nu | d_a d_b r12 | lam d_l sig)
 *     16 components: buf[(q * 4 + p) * ntot + qidx]
 * ============================================================================ */
void gint_2e_gauge(const GintContext *ctx,
                   const GintPair *pair_ab, const GintPair *pair_cd,
                   double *buf) {
    int la = pair_ab->la, lb = pair_ab->lb;
    int lc = pair_cd->la, ld = pair_cd->lb;
    int nca = gint_ncart(la), ncb = gint_ncart(lb);
    int ncc = gint_ncart(lc), ncd = gint_ncart(ld);
    size_t ntot = (size_t)nca * (size_t)ncb * (size_t)ncc * (size_t)ncd;

    memset(buf, 0, 16u * ntot * sizeof(double));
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
    int qab_stride = la + lb + 2;
    int qcd_stride = lc + ld + 2;
    int m_max      = la + lb + lc + ld + 4; /* +2 for ket derivs, +2 for d_a d_b */
    int h_stride   = m_max + 1;

    size_t ab_tot = (size_t)na1 * (size_t)nb1;
    size_t cd_tot = (size_t)nc1 * (size_t)nd1;
    size_t n4d    = ab_tot * cd_tot;
    size_t s_nc   = (size_t)nd1;
    size_t s_nb   = (size_t)nc1 * s_nc;
    size_t s_na   = (size_t)nb1 * s_nb;

    double *Qab = (double *)malloc(3u * 4u * ab_tot * (size_t)qab_stride * sizeof(double));
    int    *Dab = (int    *)malloc(3u * 4u * ab_tot * sizeof(int));
    double *Qcd = (double *)malloc(3u * 4u * cd_tot * (size_t)qcd_stride * sizeof(double));
    int    *Dcd = (int    *)malloc(3u * 4u * cd_tot * sizeof(int));

    size_t loc_ab_sz = 3u * (size_t)(la + 1) * (size_t)(lb + 2) * (size_t)(la + lb + 2);
    size_t loc_cd_sz = 3u * (size_t)(lc + 1) * (size_t)(ld + 2) * (size_t)(lc + ld + 2);
    double *loc_ab = (pair_ab->lb_q >= lb + 1) ? NULL : (double *)malloc(loc_ab_sz * sizeof(double));
    double *loc_cd = (pair_cd->lb_q >= ld + 1) ? NULL : (double *)malloc(loc_cd_sz * sizeof(double));

    /* H1d[ax][(b1*2 + b2)*3 + sh][idx4][h_stride], sh in {0, 1, 2} = d_ax^sh shift */
    size_t h_dt_len = n4d * (size_t)h_stride;
    double *H1d   = (double *)malloc(3u * 12u * h_dt_len * sizeof(double));
    int    *Hdeg  = (int    *)malloc(3u * 12u * n4d * sizeof(int));
    double *Qtmp  = (double *)malloc((size_t)h_stride * sizeof(double));
    double *Qshft = (double *)malloc((size_t)h_stride * sizeof(double));
    double *Wboys = (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy   = (double *)malloc((size_t)(m_max + 1) * sizeof(double));

    static const int dt_map[2] = { 0, 2 };
    /* Map symmetric pair (a, b) with a <= b -> index 0..5 */
    static const int ab_sym_idx[3][3] = {
        {0, 1, 2},
        {1, 3, 4},
        {2, 4, 5}
    };
    static const int sym_a[6] = {0, 0, 0, 1, 1, 2};
    static const int sym_b[6] = {0, 1, 2, 1, 2, 2};

    for (int ip = 0; ip < pair_ab->npair; ip++) {
        double g1 = pair_ab->gamma[ip];
        double k1 = pair_ab->K[ip];
        const double *P1 = &pair_ab->P[ip * 3];

        build_pair_qdrv_1d(pair_ab, ip, 0, 1, 0x5u, qab_stride, Qab, Dab, loc_ab);

        for (int iq = 0; iq < pair_cd->npair; iq++) {
            double g2   = pair_cd->gamma[iq];
            double gsum = g1 + g2;
            double mu   = (g1 * g2) / gsum;
            const double *P2 = &pair_cd->P[iq * 3];

            double s[3] = { P1[0] - P2[0], P1[1] - P2[1], P1[2] - P2[2] };
            double s2   = s[0]*s[0] + s[1]*s[1] + s[2]*s[2];
            double T    = mu * s2;
            double pref = (GINT_REL_2PI_52 / (g1 * g2 * sqrt(gsum))) * k1 * pair_cd->K[iq];

            fill_r12_weights(ctx, m_max, mu, T, Wboys);
            build_pair_qdrv_1d(pair_cd, iq, 0, 1, 0x5u, qcd_stride, Qcd, Dcd, loc_cd);

            for (int ax = 0; ax < 3; ax++) {
                double sax = s[ax];
                for (int b1 = 0; b1 < 2; b1++) {
                    size_t q1_base = ((size_t)ax * 4u + (size_t)dt_map[b1]) * ab_tot;
                    for (int b2 = 0; b2 < 2; b2++) {
                        size_t q2_base = ((size_t)ax * 4u + (size_t)dt_map[b2]) * cd_tot;
                        size_t bpair = (size_t)b1 * 2u + (size_t)b2;

                        for (int na = 0; na <= la; na++) {
                            for (int nb = 0; nb <= lb; nb++) {
                                size_t ab_i = (size_t)na * (size_t)nb1 + (size_t)nb;
                                int dab = Dab[q1_base + ab_i];
                                const double *q_ab = Qab + (q1_base + ab_i) * (size_t)qab_stride;
                                size_t off_ab = (size_t)na * s_na + (size_t)nb * s_nb;

                                for (int nc = 0; nc <= lc; nc++) {
                                    for (int nd = 0; nd <= ld; nd++) {
                                        size_t cd_i = (size_t)nc * (size_t)nd1 + (size_t)nd;
                                        size_t idx4 = off_ab + (size_t)nc * s_nc + (size_t)nd;
                                        int dcd = Dcd[q2_base + cd_i];

                                        if (dab < 0 || dcd < 0) {
                                            for (int sh = 0; sh < 3; sh++) {
                                                size_t slot = (size_t)ax * 12u + bpair * 3u + (size_t)sh;
                                                Hdeg[slot * n4d + idx4] = -1;
                                            }
                                            continue;
                                        }
                                        const double *q_cd = Qcd + (q2_base + cd_i) * (size_t)qcd_stride;
                                        int dtot = dab + dcd;
                                        gint_poly_mul_neg(q_ab, dab, q_cd, dcd, Qtmp);

                                        /* sh = 0 */
                                        {
                                            size_t slot = (size_t)ax * 12u + bpair * 3u + 0u;
                                            Hdeg[slot * n4d + idx4] = gint_ginta_to_H(
                                                ctx, Qtmp, dtot, sax,
                                                H1d + (slot * n4d + idx4) * (size_t)h_stride);
                                        }
                                        /* sh = 1: multiply by (d/ds_ax) */
                                        {
                                            size_t slot = (size_t)ax * 12u + bpair * 3u + 1u;
                                            Qshft[0] = 0.0;
                                            memcpy(Qshft + 1, Qtmp, (size_t)(dtot + 1) * sizeof(double));
                                            Hdeg[slot * n4d + idx4] = gint_ginta_to_H(
                                                ctx, Qshft, dtot + 1, sax,
                                                H1d + (slot * n4d + idx4) * (size_t)h_stride);
                                        }
                                        /* sh = 2: multiply by (d/ds_ax)^2 */
                                        {
                                            size_t slot = (size_t)ax * 12u + bpair * 3u + 2u;
                                            Qshft[0] = 0.0;
                                            Qshft[1] = 0.0;
                                            memcpy(Qshft + 2, Qtmp, (size_t)(dtot + 1) * sizeof(double));
                                            Hdeg[slot * n4d + idx4] = gint_ginta_to_H(
                                                ctx, Qshft, dtot + 2, sax,
                                                H1d + (slot * n4d + idx4) * (size_t)h_stride);
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            #define HD12(ax, b1, b2, sh, ix) \
                Hdeg[(((size_t)(ax)*12u + ((size_t)(b1)*2u + (size_t)(b2))*3u + (size_t)(sh)) * n4d) + (ix)]
            #define HP12(ax, b1, b2, sh, ix) \
                (H1d + ((((size_t)(ax)*12u + ((size_t)(b1)*2u + (size_t)(b2))*3u + (size_t)(sh)) * n4d) + (ix)) * (size_t)h_stride)

            for (int id = 0; id < ncd; id++) {
                size_t b_d = (size_t)id * (size_t)ncc;
                for (int ic = 0; ic < ncc; ic++) {
                    size_t ox_cd = (size_t)pc[ic].nx * s_nc + (size_t)pd[id].nx;
                    size_t oy_cd = (size_t)pc[ic].ny * s_nc + (size_t)pd[id].ny;
                    size_t oz_cd = (size_t)pc[ic].nz * s_nc + (size_t)pd[id].nz;
                    size_t b_cd = (b_d + (size_t)ic) * (size_t)ncb;

                    for (int ib = 0; ib < ncb; ib++) {
                        size_t ox_bcd = (size_t)pb[ib].nx * s_nb + ox_cd;
                        size_t oy_bcd = (size_t)pb[ib].ny * s_nb + oy_cd;
                        size_t oz_bcd = (size_t)pb[ib].nz * s_nb + oz_cd;
                        size_t b_bcd = (b_cd + (size_t)ib) * (size_t)nca;

                        for (int ia = 0; ia < nca; ia++) {
                            size_t ix = (size_t)pa[ia].nx * s_na + ox_bcd;
                            size_t iy = (size_t)pa[ia].ny * s_na + oy_bcd;
                            size_t iz = (size_t)pa[ia].nz * s_na + oz_bcd;

                            /* Compute 6 symmetric (a,b) x 9 (j,l) = 54 gauge components */
                            double B54[6][3][3];
                            for (int sab = 0; sab < 6; sab++) {
                                int a = sym_a[sab], b = sym_b[sab];
                                int sh0 = (a == 0) + (b == 0);
                                int sh1 = (a == 1) + (b == 1);
                                int sh2 = (a == 2) + (b == 2);
                                for (int j = 0; j < 3; j++) {
                                    int j0 = (j == 0), j1 = (j == 1), j2 = (j == 2);
                                    for (int l = 0; l < 3; l++) {
                                        int l0 = (l == 0), l1 = (l == 1), l2 = (l == 2);
                                        B54[sab][j][l] = contract_3d_H(
                                            HP12(0, j0, l0, sh0, ix), HD12(0, j0, l0, sh0, ix),
                                            HP12(1, j1, l1, sh1, iy), HD12(1, j1, l1, sh1, iy),
                                            HP12(2, j2, l2, sh2, iz), HD12(2, j2, l2, sh2, iz),
                                            Wboys, Hxy);
                                    }
                                }
                            }

                            /* Contract 54 -> 16 components C_{pq} via sparse U table */
                            size_t qidx = b_bcd + (size_t)ia;
                            for (int q = 0; q < 4; q++) {
                                const UTerm *uq = &GINT_U_TABLE[q];
                                for (int p = 0; p < 4; p++) {
                                    const UTerm *up = &GINT_U_TABLE[p];
                                    double sum = 0.0;
                                    for (int iu = 0; iu < up->n; iu++) {
                                        int a = up->a[iu], j = up->j[iu];
                                        double wp = up->w[iu];
                                        for (int ju = 0; ju < uq->n; ju++) {
                                            int b = uq->a[ju], l = uq->j[ju];
                                            sum += wp * uq->w[ju] * B54[ab_sym_idx[a][b]][j][l];
                                        }
                                    }
                                    buf[((size_t)q * 4u + (size_t)p) * ntot + qidx] += pref * sum;
                                }
                            }
                        }
                    }
                }
            }
            #undef HD12
            #undef HP12
        }
    }

    free(Hxy);
    free(Wboys);
    free(Qshft);
    free(Qtmp);
    free(Hdeg);
    free(H1d);
    free(loc_cd);
    free(loc_ab);
    free(Dcd);
    free(Qcd);
    free(Dab);
    free(Qab);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
    if (pc != pc_s) free(pc);
    if (pd != pd_s) free(pd);
}

/* ============================================================================
 * Shell-Pair Schwarz Upper Bounds
 * ============================================================================ */

double gint_rel_schwarz_ll(const GintContext *ctx, const GintPair *pair_ab) {
    if (!ctx || !pair_ab || pair_ab->npair == 0) return 0.0;
    int nca = gint_ncart(pair_ab->la);
    int ncb = gint_ncart(pair_ab->lb);
    size_t n2 = (size_t)nca * (size_t)ncb;
    double *buf = (double *)malloc(n2 * n2 * sizeof(double));
    if (!buf) return 0.0;
    gint_2e_pair_quartet(ctx, pair_ab, pair_ab, GINT_2E_COULOMB, buf);
    double mx = 0.0;
    for (int j = 0; j < ncb; j++) {
        for (int i = 0; i < nca; i++) {
            size_t ij = (size_t)j * (size_t)nca + (size_t)i;
            double v = fabs(buf[ij * n2 + ij]);
            if (v > mx) mx = v;
        }
    }
    free(buf);
    return sqrt(mx);
}

double gint_rel_schwarz_ss(const GintContext *ctx, const GintPair *pair_ab) {
    if (!ctx || !pair_ab || pair_ab->npair == 0) return 0.0;
    int nca = gint_ncart(pair_ab->la);
    int ncb = gint_ncart(pair_ab->lb);
    size_t n2 = (size_t)nca * (size_t)ncb;
    size_t ntot = n2 * n2;
    double *buf = (double *)malloc(16u * ntot * sizeof(double));
    if (!buf) return 0.0;
    gint_2e_ssss(ctx, pair_ab, pair_ab, buf);
    double mx = 0.0;
    for (int p = 0; p < 4; p++) {
        const double *blk = buf + ((size_t)p * 4u + (size_t)p) * ntot;
        for (int j = 0; j < ncb; j++) {
            for (int i = 0; i < nca; i++) {
                size_t ij = (size_t)j * (size_t)nca + (size_t)i;
                double v = fabs(blk[ij * n2 + ij]);
                if (v > mx) mx = v;
            }
        }
    }
    free(buf);
    return sqrt(mx);
}

double gint_rel_schwarz_ls(const GintContext *ctx, const GintPair *pair_ab) {
    if (!ctx || !pair_ab || pair_ab->npair == 0) return 0.0;
    int nca = gint_ncart(pair_ab->la);
    int ncb = gint_ncart(pair_ab->lb);
    size_t n2 = (size_t)nca * (size_t)ncb;
    size_t ntot = n2 * n2;
    double *buf = (double *)malloc(9u * ntot * sizeof(double));
    if (!buf) return 0.0;
    gint_2e_gaunt(ctx, pair_ab, pair_ab, buf);
    double mx = 0.0;
    for (int a = 0; a < 3; a++) {
        const double *blk = buf + ((size_t)a * 3u + (size_t)a) * ntot;
        for (int j = 0; j < ncb; j++) {
            for (int i = 0; i < nca; i++) {
                size_t ij = (size_t)j * (size_t)nca + (size_t)i;
                double v = fabs(blk[ij * n2 + ij]);
                if (v > mx) mx = v;
            }
        }
    }
    free(buf);
    return sqrt(mx);
}
