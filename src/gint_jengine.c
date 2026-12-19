/*
 * ============================================================================
 * gint_jengine.c  --  Pure-Sasaki 1D GINTA Sum-Factorization J-Engine
 * ============================================================================
 * Computes the exact AO Coulomb matrix
 *   J_{pq} = sum_{rs} (pq | rs) D_{rs}
 * staying 100% within F. Sasaki's (1973) 1D GLAD + 1D GINTA framework
 * (no 3D McMurchie-Davidson R_{T,U,V}^{(m)} recurrence pyramid):
 *
 *   Stage 1 [O(N_sh^2)]: Pre-contract symmetric AO density D into each
 *     primitive pair's 3D GLAD-derivative array d_raw[t, u, v] (t+u+v <= L),
 *     along with per-shell-pair Schwarz bounds Q_{ab} = sqrt(max |(ab|ab)|).
 *     Spherical-to-Cartesian conversion happens once at O(N_sh^2).
 *
 *   Stage 2 [1D GINTA sum-factorization + Schwarz screening]:
 *     For surviving shell-pair pairs (ab >= cd):
 *       - Build 1D GINTA matrices G_x, G_y, G_z [O(L^2) per axis, with exact
 *         s_axis == 0 parity pruning] and Boys radial vector W_m = (-2*mu)^m F_m(T).
 *       - Contract x-axis with W_m -> small 2D table K_x[n_x, k_yz].
 *       - Axis-separated contraction x -> y -> z [O(L^5) scaling] to update
 *         both j_bra[t1, u1, v1] (from cd) and j_ket[t2, u2, v2] (from ab)
 *         simultaneously from a single Boys + 1D GINTA evaluation.
 *
 *   Stage 3 [O(N_sh^2)]: Post-contract j[t, u, v] back through GLAD Q1d
 *     (and spherical C2S once per shell pair) to assemble symmetric J_ao.
 * ============================================================================
 */
#include "gint.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

static const double GINT_2PI_52 = 34.98683665524972569304; /* 2 * pi^(5/2) */

/*
 * Single-direction 1D GINTA axis-separated contraction (x -> y -> z):
 *   Updates j_out[t1, u1, v1] (t1+u1+v1 <= L1) from d_in[t2, u2, v2] (t2+u2+v2 <= L2).
 *   If ket_sign == 1 (forward ab <- cd): multiplies input d_in by (-1)^{t2+u2+v2}.
 *   If ket_sign == 0 (reverse cd <- ab): multiplies output j_out by (-1)^{t2+u2+v2}
 *     (here L1 is cd's total L and L2 is ab's total L, reusing the same Kx, Gy, Gz).
 */
typedef struct {
    double *T1;
    double *T2;
    size_t  cap_t1;
    size_t  cap_t2;
} JEngWork;

static void jeng_work_ensure(JEngWork *w, size_t need1, size_t need2) {
    if (need1 > w->cap_t1) {
        free(w->T1);
        w->T1 = (double *)malloc(need1 * sizeof(double));
        w->cap_t1 = need1;
    }
    if (need2 > w->cap_t2) {
        free(w->T2);
        w->T2 = (double *)malloc(need2 * sizeof(double));
        w->cap_t2 = need2;
    }
}

static void contract_ginta_1d(int L1, int L2,
                              int kx_stride, const double *Kx,
                              int gy_stride, const double *Gy, const int *kminy, const int *kmaxy,
                              int gz_stride, const double *Gz, const int *kminz, const int *kmaxz,
                              double pref,
                              const double *d_in, double *j_out,
                              int ket_sign, JEngWork *wk) {
    /* Fast path for (ss|ss) */
    if (L1 == 0 && L2 == 0) {
        j_out[0] += pref * Kx[0] * d_in[0];
        return;
    }

    int s1   = L1 + 1;
    int s2   = L2 + 1;
    int mmax = L1 + L2;
    int mstr = mmax + 1;

    /* T1[t1, u2, v2, k_yz] : dims s1 * s2 * s2 * mstr */
    size_t n1 = (size_t)s1 * (size_t)s2 * (size_t)s2 * (size_t)mstr;
    /* T2[t1, u1, v2, k_z]  : dims s1 * s1 * s2 * mstr */
    size_t n2 = (size_t)s1 * (size_t)s1 * (size_t)s2 * (size_t)mstr;
    jeng_work_ensure(wk, n1, n2);
    double *T1 = wk->T1;
    double *T2 = wk->T2;

    /* Stage 1 (x-axis): contract t2 with Kx[t1 + t2, k_yz] */
    for (int t1 = 0; t1 <= L1; t1++) {
        int rem1 = L1 - t1;
        for (int u2 = 0; u2 <= L2; u2++) {
            for (int v2 = 0; v2 <= L2 - u2; v2++) {
                int t2_max = L2 - u2 - v2;
                int kyz_max = rem1 + u2 + v2;
                double *t1_vec = T1 + (((size_t)t1 * (size_t)s2 + (size_t)u2) * (size_t)s2 + (size_t)v2) * (size_t)mstr;
                for (int kyz = 0; kyz <= kyz_max; kyz++) t1_vec[kyz] = 0.0;

                for (int t2 = 0; t2 <= t2_max; t2++) {
                    double dv = d_in[(t2 * s2 + u2) * s2 + v2];
                    if (dv == 0.0) continue;
                    if (ket_sign && (((t2 + u2 + v2) & 1) != 0)) dv = -dv;
                    const double *kx_row = Kx + (t1 + t2) * kx_stride;
                    for (int kyz = 0; kyz <= kyz_max; kyz++) {
                        t1_vec[kyz] += kx_row[kyz] * dv;
                    }
                }
            }
        }
    }

    /* Stage 2 (y-axis): contract (u2, k_y) with Gy[u1 + u2, k_y] */
    for (int t1 = 0; t1 <= L1; t1++) {
        for (int u1 = 0; u1 <= L1 - t1; u1++) {
            int rem1_z = L1 - t1 - u1;
            for (int v2 = 0; v2 <= L2; v2++) {
                int u2_max = L2 - v2;
                int kz_max = rem1_z + v2;
                double *t2_vec = T2 + (((size_t)t1 * (size_t)s1 + (size_t)u1) * (size_t)s2 + (size_t)v2) * (size_t)mstr;
                for (int kz = 0; kz <= kz_max; kz++) t2_vec[kz] = 0.0;

                for (int u2 = 0; u2 <= u2_max; u2++) {
                    int ny = u1 + u2;
                    int kl = kminy[ny];
                    int kh = kmaxy[ny];
                    if (kl > kh) continue;
                    const double *gy_row = Gy + ny * gy_stride;
                    const double *t1_vec = T1 + (((size_t)t1 * (size_t)s2 + (size_t)u2) * (size_t)s2 + (size_t)v2) * (size_t)mstr;
                    for (int ky = kl; ky <= kh; ky++) {
                        double gyv = gy_row[ky];
                        if (gyv == 0.0) continue;
                        for (int kz = 0; kz <= kz_max; kz++) {
                            t2_vec[kz] += gyv * t1_vec[ky + kz];
                        }
                    }
                }
            }
        }
    }

    /* Stage 3 (z-axis): contract (v2, k_z) with Gz[v1 + v2, k_z] -> j_out[t1, u1, v1] */
    for (int t1 = 0; t1 <= L1; t1++) {
        for (int u1 = 0; u1 <= L1 - t1; u1++) {
            int v1_max = L1 - t1 - u1;
            for (int v1 = 0; v1 <= v1_max; v1++) {
                double acc = 0.0;
                for (int v2 = 0; v2 <= L2; v2++) {
                    int nz = v1 + v2;
                    int kl = kminz[nz];
                    int kh = kmaxz[nz];
                    if (kl > kh) continue;
                    const double *gz_row = Gz + nz * gz_stride;
                    const double *t2_vec = T2 + (((size_t)t1 * (size_t)s1 + (size_t)u1) * (size_t)s2 + (size_t)v2) * (size_t)mstr;
                    for (int kz = kl; kz <= kh; kz++) {
                        acc += gz_row[kz] * t2_vec[kz];
                    }
                }
                double val = pref * acc;
                if (!ket_sign && (((t1 + u1 + v1) & 1) != 0)) val = -val;
                j_out[(t1 * s1 + u1) * s1 + v1] += val;
            }
        }
    }
}

void gint_mol_jengine(const GintContext *ctx, const GintMol *mol,
                      int sph, double thresh,
                      const double *D_ao, double *J_ao) {
    if (!ctx || !mol || !D_ao || !J_ao) return;
    if (thresh <= 0.0) thresh = 1e-14;

    int nsh = mol->nshell;
    int *sh_off = (int *)malloc((size_t)(nsh + 1) * sizeof(int));
    int nao = 0;
    int max_nc = 1;
    for (int i = 0; i < nsh; i++) {
        int l = mol->shells[i].l;
        int nc = gint_ncart(l);
        if (nc > max_nc) max_nc = nc;
        sh_off[i] = nao;
        nao += sph ? gint_nsph(l) : nc;
    }
    sh_off[nsh] = nao;
    memset(J_ao, 0, (size_t)nao * (size_t)nao * sizeof(double));
    if (nsh == 0) { free(sh_off); return; }

    /* Precompute Cartesian power lists per angular momentum l = 0..max_l */
    int max_l = mol->max_l;
    GintCartPow **pows = (GintCartPow **)calloc((size_t)(max_l + 1), sizeof(GintCartPow *));
    for (int l = 0; l <= max_l; l++) {
        pows[l] = (GintCartPow *)malloc((size_t)gint_ncart(l) * sizeof(GintCartPow));
        gint_cart_powers(l, pows[l]);
    }

    int np_sh = nsh * (nsh + 1) / 2;
    GintPair **pairs = (GintPair **)calloc((size_t)np_sh, sizeof(GintPair *));
    double *Q_schw   = (double *)calloc((size_t)np_sh, sizeof(double));
    double *D_max    = (double *)calloc((size_t)np_sh, sizeof(double));
    double **d_pair  = (double **)calloc((size_t)np_sh, sizeof(double *));
    double **j_pair  = (double **)calloc((size_t)np_sh, sizeof(double *));
    int    *L_pair   = (int *)calloc((size_t)np_sh, sizeof(int));

    double *Dcart = (double *)malloc((size_t)max_nc * (size_t)max_nc * sizeof(double));
    double *tmp1  = (double *)malloc((size_t)max_nc * (size_t)max_nc * sizeof(double));
    double *qbuf  = (double *)malloc((size_t)max_nc * (size_t)max_nc * (size_t)max_nc * (size_t)max_nc * sizeof(double));

    /* ======================================================================
     * Stage 1 [O(N_sh^2)]: Build GintPairs, Schwarz bounds Q_ab, and GLAD
     *                      density pre-contraction d_pair[ab]
     * ====================================================================== */
    for (int a = 0; a < nsh; a++) {
        int la = mol->shells[a].l, nca = gint_ncart(la);
        int da = sph ? gint_nsph(la) : nca;
        const GintAngTransform *ca = sph ? gint_get_c2s(ctx, la, GINT_SPH_STD_M) : NULL;

        for (int b = 0; b <= a; b++) {
            int lb = mol->shells[b].l, ncb = gint_ncart(lb);
            int db = sph ? gint_nsph(lb) : ncb;
            const GintAngTransform *cb = sph ? gint_get_c2s(ctx, lb, GINT_SPH_STD_M) : NULL;

            int ab = a * (a + 1) / 2 + b;
            GintPair *pr = gint_pair_create(ctx, mol, a, b, 0);
            pairs[ab] = pr;
            if (!pr || pr->npair == 0) continue;

            int L = la + lb;
            int s = L + 1;
            L_pair[ab] = L;

            /* Exact Schwarz bound Q_ab = sqrt(max_{i,j} |(ij|ij)|) in Cartesian basis */
            gint_2e_pair_quartet(ctx, pr, pr, GINT_2E_COULOMB, qbuf);
            double qmax = 0.0;
            for (int j = 0; j < ncb; j++) {
                for (int i = 0; i < nca; i++) {
                    size_t idx = (((size_t)j * (size_t)nca + (size_t)i) * (size_t)ncb + (size_t)j) * (size_t)nca + (size_t)i;
                    double v = fabs(qbuf[idx]);
                    if (v > qmax) qmax = v;
                }
            }
            Q_schw[ab] = sqrt(qmax);

            /* Extract density block D_ao[a,b] and transform Sph -> Cart once if sph=1 */
            double w_sym = (a == b) ? 1.0 : 2.0;
            if (sph) {
                /* tmp1(nca x db) = Ca^T * D_sph(da x db) */
                for (int ic = 0; ic < nca; ic++) {
                    for (int mb = 0; mb < db; mb++) {
                        double sum = 0.0;
                        for (int ma = 0; ma < da; ma++) {
                            sum += ca->mat[ma * nca + ic] * D_ao[(sh_off[a] + ma) * nao + (sh_off[b] + mb)];
                        }
                        tmp1[ic * db + mb] = sum;
                    }
                }
                /* Dcart(nca x ncb) = w_sym * tmp1 * Cb */
                for (int ic = 0; ic < nca; ic++) {
                    for (int jc = 0; jc < ncb; jc++) {
                        double sum = 0.0;
                        for (int mb = 0; mb < db; mb++) {
                            sum += tmp1[ic * db + mb] * cb->mat[mb * ncb + jc];
                        }
                        Dcart[ic * ncb + jc] = w_sym * sum;
                    }
                }
            } else {
                for (int ic = 0; ic < nca; ic++) {
                    for (int jc = 0; jc < ncb; jc++) {
                        Dcart[ic * ncb + jc] = w_sym * D_ao[(sh_off[a] + ic) * nao + (sh_off[b] + jc)];
                    }
                }
            }

            double dm = 0.0;
            for (int k = 0; k < nca * ncb; k++) {
                double v = fabs(Dcart[k]);
                if (v > dm) dm = v;
            }
            D_max[ab] = dm;

            size_t blk3 = (size_t)s * (size_t)s * (size_t)s;
            d_pair[ab] = (double *)calloc((size_t)pr->npair * blk3, sizeof(double));
            j_pair[ab] = (double *)calloc((size_t)pr->npair * blk3, sizeof(double));

            if (dm == 0.0) continue;

            /* Pre-contract Dcart into primitive GLAD derivative tensors d_pair[ab] */
            const GintCartPow *pa = pows[la];
            const GintCartPow *pb = pows[lb];
            for (int ip = 0; ip < pr->npair; ip++) {
                double kp = pr->K[ip];
                double *dp = d_pair[ab] + (size_t)ip * blk3;
                for (int ic = 0; ic < nca; ic++) {
                    int ax = pa[ic].nx, ay = pa[ic].ny, az = pa[ic].nz;
                    for (int jc = 0; jc < ncb; jc++) {
                        double dval = Dcart[ic * ncb + jc] * kp;
                        if (dval == 0.0) continue;
                        int bx = pb[jc].nx, by = pb[jc].ny, bz = pb[jc].nz;
                        const double *qx = gint_pair_q1d(pr, ip, 0, ax, bx);
                        const double *qy = gint_pair_q1d(pr, ip, 1, ay, by);
                        const double *qz = gint_pair_q1d(pr, ip, 2, az, bz);
                        int dx = ax + bx, dy = ay + by, dz = az + bz;
                        for (int tx = 0; tx <= dx; tx++) {
                            double d_tx = dval * qx[tx];
                            if (d_tx == 0.0) continue;
                            for (int ty = 0; ty <= dy; ty++) {
                                double d_txy = d_tx * qy[ty];
                                if (d_txy == 0.0) continue;
                                double *dp_row = dp + (size_t)(tx * s + ty) * (size_t)s;
                                for (int tz = 0; tz <= dz; tz++) {
                                    dp_row[tz] += d_txy * qz[tz];
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /* ======================================================================
     * Stage 2: Pure-Sasaki 1D GINTA Sum-Factorization over surviving (ab >= cd)
     * ====================================================================== */
    int max_m_all = 4 * max_l;
    int g_stride  = max_m_all + 1;
    double *Wboys = (double *)malloc((size_t)(max_m_all + 1) * sizeof(double));
    double *Gx    = (double *)malloc((size_t)(max_m_all + 1) * (size_t)g_stride * sizeof(double));
    double *Gy    = (double *)malloc((size_t)(max_m_all + 1) * (size_t)g_stride * sizeof(double));
    double *Gz    = (double *)malloc((size_t)(max_m_all + 1) * (size_t)g_stride * sizeof(double));
    double *Kx    = (double *)malloc((size_t)(max_m_all + 1) * (size_t)g_stride * sizeof(double));
    int    *kminx = (int *)malloc((size_t)(max_m_all + 1) * sizeof(int));
    int    *kmaxx = (int *)malloc((size_t)(max_m_all + 1) * sizeof(int));
    int    *kminy = (int *)malloc((size_t)(max_m_all + 1) * sizeof(int));
    int    *kmaxy = (int *)malloc((size_t)(max_m_all + 1) * sizeof(int));
    int    *kminz = (int *)malloc((size_t)(max_m_all + 1) * sizeof(int));
    int    *kmaxz = (int *)malloc((size_t)(max_m_all + 1) * sizeof(int));
    JEngWork wk = { NULL, NULL, 0, 0 };

    for (int ab = 0; ab < np_sh; ab++) {
        const GintPair *pab = pairs[ab];
        if (!pab || pab->npair == 0 || Q_schw[ab] == 0.0) continue;
        int L1 = L_pair[ab];
        int s1 = L1 + 1;
        size_t blk1 = (size_t)s1 * (size_t)s1 * (size_t)s1;

        for (int cd = 0; cd <= ab; cd++) {
            const GintPair *pcd = pairs[cd];
            if (!pcd || pcd->npair == 0 || Q_schw[cd] == 0.0) continue;

            /* Schwarz screening with density-weighted bound */
            double qprod = Q_schw[ab] * Q_schw[cd];
            int do_fwd = (qprod * D_max[cd] >= thresh);
            int do_rev = (ab != cd) && (qprod * D_max[ab] >= thresh);
            if (!do_fwd && !do_rev) continue;

            int L2 = L_pair[cd];
            int s2 = L2 + 1;
            size_t blk2 = (size_t)s2 * (size_t)s2 * (size_t)s2;
            int mmax = L1 + L2;
            int gs   = mmax + 1;

            for (int ip = 0; ip < pab->npair; ip++) {
                double g1 = pab->gamma[ip];
                const double *P1 = &pab->P[ip * 3];
                const double *dp = d_pair[ab] + (size_t)ip * blk1;
                double       *jp = j_pair[ab] + (size_t)ip * blk1;

                for (int iq = 0; iq < pcd->npair; iq++) {
                    double g2   = pcd->gamma[iq];
                    double gsum = g1 + g2;
                    double mu   = (g1 * g2) / gsum;
                    const double *P2 = &pcd->P[iq * 3];

                    double sx = P1[0] - P2[0];
                    double sy = P1[1] - P2[1];
                    double sz = P1[2] - P2[2];
                    double T  = mu * (sx * sx + sy * sy + sz * sz);
                    double pref = GINT_2PI_52 / (g1 * g2 * sqrt(gsum));

                    /* Boys radial vector W_m = (-2*mu)^m * F_m(T) */
                    gint_boys_eval(ctx, mmax, T, Wboys);
                    double m2mu = -2.0 * mu;
                    double ws = 1.0;
                    for (int m = 0; m <= mmax; m++) {
                        Wboys[m] *= ws;
                        ws *= m2mu;
                    }

                    /* Build 1D GINTA matrices Gx, Gy, Gz */
                    gint_ginta_matrix_1d(ctx, mmax, sx, gs, Gx, kminx, kmaxx);
                    gint_ginta_matrix_1d(ctx, mmax, sy, gs, Gy, kminy, kmaxy);
                    gint_ginta_matrix_1d(ctx, mmax, sz, gs, Gz, kminz, kmaxz);

                    /* Pre-contract x-axis Gx with Boys W -> small 2D table Kx[nx, k_yz] */
                    for (int nx = 0; nx <= mmax; nx++) {
                        int kl = kminx[nx];
                        int kh = kmaxx[nx];
                        int kyz_lim = mmax - nx;
                        double *kx_row = Kx + nx * gs;
                        if (kl > kh) {
                            for (int kyz = 0; kyz <= kyz_lim; kyz++) kx_row[kyz] = 0.0;
                        } else {
                            const double *gx_row = Gx + nx * gs;
                            for (int kyz = 0; kyz <= kyz_lim; kyz++) {
                                double acc = 0.0;
                                for (int kx = kl; kx <= kh; kx++) {
                                    acc += gx_row[kx] * Wboys[kx + kyz];
                                }
                                kx_row[kyz] = acc;
                            }
                        }
                    }

                    const double *dq = d_pair[cd] + (size_t)iq * blk2;
                    double       *jq = j_pair[cd] + (size_t)iq * blk2;

                    /* Forward: ab <- cd (ket sign on cd) */
                    if (do_fwd) {
                        contract_ginta_1d(L1, L2,
                                          gs, Kx,
                                          gs, Gy, kminy, kmaxy,
                                          gs, Gz, kminz, kmaxz,
                                          pref, dq, jp, 1, &wk);
                    }
                    /* Reverse: cd <- ab (reuses Kx, Gy, Gz; parity sign on cd output) */
                    if (do_rev) {
                        contract_ginta_1d(L2, L1,
                                          gs, Kx,
                                          gs, Gy, kminy, kmaxy,
                                          gs, Gz, kminz, kmaxz,
                                          pref, dp, jq, 0, &wk);
                    }
                }
            }
        }
    }

    /* ======================================================================
     * Stage 3 [O(N_sh^2)]: Post-contract j_pair[ab] through GLAD Q1d -> J_ao
     * ====================================================================== */
    for (int a = 0; a < nsh; a++) {
        int la = mol->shells[a].l, nca = gint_ncart(la);
        int da = sph ? gint_nsph(la) : nca;
        const GintAngTransform *ca = sph ? gint_get_c2s(ctx, la, GINT_SPH_STD_M) : NULL;
        const GintCartPow *pa = pows[la];

        for (int b = 0; b <= a; b++) {
            int lb = mol->shells[b].l, ncb = gint_ncart(lb);
            int db = sph ? gint_nsph(lb) : ncb;
            const GintAngTransform *cb = sph ? gint_get_c2s(ctx, lb, GINT_SPH_STD_M) : NULL;
            const GintCartPow *pb = pows[lb];

            int ab = a * (a + 1) / 2 + b;
            const GintPair *pr = pairs[ab];
            if (!pr || pr->npair == 0 || !j_pair[ab]) continue;

            int L = L_pair[ab];
            int s = L + 1;
            size_t blk3 = (size_t)s * (size_t)s * (size_t)s;

            memset(Dcart, 0, (size_t)nca * (size_t)ncb * sizeof(double));
            for (int ip = 0; ip < pr->npair; ip++) {
                double kp = pr->K[ip];
                const double *jp = j_pair[ab] + (size_t)ip * blk3;
                for (int ic = 0; ic < nca; ic++) {
                    int ax = pa[ic].nx, ay = pa[ic].ny, az = pa[ic].nz;
                    for (int jc = 0; jc < ncb; jc++) {
                        int bx = pb[jc].nx, by = pb[jc].ny, bz = pb[jc].nz;
                        const double *qx = gint_pair_q1d(pr, ip, 0, ax, bx);
                        const double *qy = gint_pair_q1d(pr, ip, 1, ay, by);
                        const double *qz = gint_pair_q1d(pr, ip, 2, az, bz);
                        int dx = ax + bx, dy = ay + by, dz = az + bz;
                        double acc = 0.0;
                        for (int tx = 0; tx <= dx; tx++) {
                            double qxv = qx[tx];
                            if (qxv == 0.0) continue;
                            double acc_y = 0.0;
                            for (int ty = 0; ty <= dy; ty++) {
                                double qyv = qy[ty];
                                if (qyv == 0.0) continue;
                                const double *jp_row = jp + (size_t)(tx * s + ty) * (size_t)s;
                                double acc_z = 0.0;
                                for (int tz = 0; tz <= dz; tz++) {
                                    acc_z += qz[tz] * jp_row[tz];
                                }
                                acc_y += qyv * acc_z;
                            }
                            acc += qxv * acc_y;
                        }
                        Dcart[ic * ncb + jc] += kp * acc;
                    }
                }
            }

            if (sph) {
                /* J_sph(da x db) = Ca * J_cart(nca x ncb) * Cb^T */
                for (int ma = 0; ma < da; ma++) {
                    for (int jc = 0; jc < ncb; jc++) {
                        double sum = 0.0;
                        for (int ic = 0; ic < nca; ic++) {
                            sum += ca->mat[ma * nca + ic] * Dcart[ic * ncb + jc];
                        }
                        tmp1[ma * ncb + jc] = sum;
                    }
                }
                for (int ma = 0; ma < da; ma++) {
                    for (int mb = 0; mb < db; mb++) {
                        double sum = 0.0;
                        for (int jc = 0; jc < ncb; jc++) {
                            sum += tmp1[ma * ncb + jc] * cb->mat[mb * ncb + jc];
                        }
                        int ia = sh_off[a] + ma;
                        int ib = sh_off[b] + mb;
                        J_ao[ia * nao + ib] = sum;
                        J_ao[ib * nao + ia] = sum;
                    }
                }
            } else {
                for (int ic = 0; ic < nca; ic++) {
                    for (int jc = 0; jc < ncb; jc++) {
                        double sum = Dcart[ic * ncb + jc];
                        int ia = sh_off[a] + ic;
                        int ib = sh_off[b] + jc;
                        J_ao[ia * nao + ib] = sum;
                        J_ao[ib * nao + ia] = sum;
                    }
                }
            }
        }
    }

    free(wk.T1); free(wk.T2);
    free(kminx); free(kmaxx); free(kminy); free(kmaxy); free(kminz); free(kmaxz);
    free(Kx); free(Gx); free(Gy); free(Gz); free(Wboys);
    free(qbuf); free(tmp1); free(Dcart);
    for (int i = 0; i < np_sh; i++) {
        gint_pair_destroy(pairs[i]);
        free(d_pair[i]);
        free(j_pair[i]);
    }
    free(pairs); free(Q_schw); free(D_max); free(d_pair); free(j_pair); free(L_pair);
    for (int l = 0; l <= max_l; l++) free(pows[l]);
    free(pows);
    free(sh_off);
}
