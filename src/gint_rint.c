/*
 * ============================================================================
 * gint_rint.c  --  Unified 1e and 2e relativistic integral drivers from ONE
 *                  Hermite kernel (Stage 1, 2, 4, 6 of DESIGN 2026-12-23)
 * ============================================================================
 * Pure C11, zero mutable globals, fully thread-safe (explicit GintRWork).
 * ============================================================================
 */
#include "gint_r4c.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* Ensure work->T_tmp has at least `need` doubles */
static double *ensure_tmp(GintRWork *work, size_t need) {
    if (need > work->cap_tmp) {
        double *p = (double *)realloc(work->T_tmp, need * sizeof(double));
        if (!p) return NULL;
        work->T_tmp   = p;
        work->cap_tmp = need;
    }
    return work->T_tmp;
}

/* ============================================================================
 * 1. Unified One-Electron Nuclear Potential V & Small-Component W
 * ============================================================================ */

static void r1e_nuc_accum(const GintContext *ctx, const GintRPair *pair,
                          const double Rc[3], double xi, double scale,
                          GintRWork *work, double *V, double *W) {
    if (!ctx || !pair || pair->npair == 0 || scale == 0.0) return;
    if (!V && !W) return;

    int Lmax = (W && (pair->kinds & GINT_R_SS)) ? pair->L_ss : pair->L_ll;
    int m1   = Lmax + 1;

    GintRWork *loc_work = NULL;
    if (!work || work->cap_L < Lmax) {
        loc_work = gint_rwork_create(Lmax);
        work = loc_work;
    }

    GintTUV *tuv_ll = V ? (GintTUV *)malloc((size_t)pair->ntuv_ll * sizeof(GintTUV)) : NULL;
    GintTUV *tuv_ss = W ? (GintTUV *)malloc((size_t)pair->ntuv_ss * sizeof(GintTUV)) : NULL;
    if (tuv_ll) gint_rtuv_fill(pair->L_ll, tuv_ll);
    if (tuv_ss) gint_rtuv_fill(pair->L_ss, tuv_ss);

    double *r_ll = V ? (double *)malloc((size_t)pair->ntuv_ll * sizeof(double)) : NULL;
    double *r_ss = W ? (double *)malloc((size_t)pair->ntuv_ss * sizeof(double)) : NULL;

    size_t no_pair = (size_t)pair->noi * (size_t)pair->noj;

    for (int ip = 0; ip < pair->npair; ip++) {
        double pref = scale * pair->K[ip];
        gint_rkernel_build_nuc(ctx, work, Lmax, pair->gamma[ip], &pair->P[ip * 3],
                               Rc, xi, work->R_c);

        if (V && (pair->kinds & GINT_R_LL)) {
            int nt = pair->ntuv_ll;
            for (int k = 0; k < nt; k++) {
                r_ll[k] = pref * work->R_c[((size_t)tuv_ll[k].t * (size_t)m1 + (size_t)tuv_ll[k].u) * (size_t)m1 + (size_t)tuv_ll[k].v];
            }
            const double *E = pair->E_ll + (size_t)ip * no_pair * (size_t)nt;
            for (size_t ij = 0; ij < no_pair; ij++) {
                const double *e = E + ij * (size_t)nt;
                double sum = 0.0;
                for (int k = 0; k < nt; k++) sum += e[k] * r_ll[k];
                V[ij] += sum;
            }
        }

        if (W && (pair->kinds & GINT_R_SS)) {
            int nt = pair->ntuv_ss;
            for (int k = 0; k < nt; k++) {
                r_ss[k] = pref * work->R_c[((size_t)tuv_ss[k].t * (size_t)m1 + (size_t)tuv_ss[k].u) * (size_t)m1 + (size_t)tuv_ss[k].v];
            }
            for (int comp = 0; comp < 4; comp++) {
                const double *E = pair->E_ss + ((size_t)ip * 4u + (size_t)comp) * no_pair * (size_t)nt;
                double *Wdst = W + (size_t)comp * no_pair;
                for (size_t ij = 0; ij < no_pair; ij++) {
                    const double *e = E + ij * (size_t)nt;
                    double sum = 0.0;
                    for (int k = 0; k < nt; k++) sum += e[k] * r_ss[k];
                    Wdst[ij] += sum;
                }
            }
        }
    }

    free(r_ss);
    free(r_ll);
    free(tuv_ss);
    free(tuv_ll);
    if (loc_work) gint_rwork_destroy(loc_work);
}

void gint_r1e_nuc_center(const GintContext *ctx, const GintRPair *pair,
                         const double Rc[3], double xi,
                         GintRWork *work, double *V, double *W) {
    size_t no_pair = (size_t)pair->noi * (size_t)pair->noj;
    if (V) memset(V, 0, no_pair * sizeof(double));
    if (W) memset(W, 0, 4u * no_pair * sizeof(double));
    r1e_nuc_accum(ctx, pair, Rc, xi, 1.0, work, V, W);
}

void gint_r1e_nuc(const GintContext *ctx, const GintMol *mol,
                  const GintRPair *pair, const double *atm_xi,
                  GintRWork *work, double *V, double *W) {
    size_t no_pair = (size_t)pair->noi * (size_t)pair->noj;
    if (V) memset(V, 0, no_pair * sizeof(double));
    if (W) memset(W, 0, 4u * no_pair * sizeof(double));
    for (int iatm = 0; iatm < mol->natm; iatm++) {
        double z = mol->atm_charge[iatm];
        if (z == 0.0) continue;
        double xi = atm_xi ? atm_xi[iatm] : 0.0;
        r1e_nuc_accum(ctx, pair, &mol->atm_xyz[iatm * 3], xi, -z, work, V, W);
    }
}

/* ============================================================================
 * 2. Unified Two-Electron Quartet Evaluation from ONE Kernel
 * ============================================================================ */

/* Build rectangular matrix Rmat[nt1, nt2] from 3D kernel R[(tx*m1 + ty)*m1 + tz]
 * with optional shift (shx, shy, shz) and ket parity (-1)^(t2 + u2 + v2). */
static void build_rmat(const double *R, int m1,
                       const GintTUV *tuv1, int nt1,
                       const GintTUV *tuv2, int nt2,
                       int shx, int shy, int shz,
                       double scale, double *Rmat) {
    for (int b = 0; b < nt2; b++) {
        int t2 = tuv2[b].t + shx;
        int u2 = tuv2[b].u + shy;
        int v2 = tuv2[b].v + shz;
        double sgn = (((tuv2[b].t + tuv2[b].u + tuv2[b].v) & 1) ? -scale : scale);
        for (int a = 0; a < nt1; a++) {
            int tx = tuv1[a].t + t2;
            int ty = tuv1[a].u + u2;
            int tz = tuv1[a].v + v2;
            Rmat[(size_t)a * (size_t)nt2 + (size_t)b] =
                sgn * R[((size_t)tx * (size_t)m1 + (size_t)ty) * (size_t)m1 + (size_t)tz];
        }
    }
}

/* Contract E1[n1, nt1] * Rmat[nt1, nt2] * E2[n2, nt2]^T -> out[n1 * n2] (accumulated).
 * Uses Tmp[n1 * nt2] provided by caller. */
static void contract_E_R_E(const double *E1, int n1, int nt1,
                           const double *Rmat,
                           const double *E2, int n2, int nt2,
                           double *Tmp, double *out) {
    /* Tmp[i, b] = sum_a E1[i, a] * Rmat[a, b] */
    memset(Tmp, 0, (size_t)n1 * (size_t)nt2 * sizeof(double));
    for (int i = 0; i < n1; i++) {
        const double *e1 = E1 + (size_t)i * (size_t)nt1;
        double *ti = Tmp + (size_t)i * (size_t)nt2;
        for (int a = 0; a < nt1; a++) {
            double v = e1[a];
            if (v == 0.0) continue;
            const double *ra = Rmat + (size_t)a * (size_t)nt2;
            for (int b = 0; b < nt2; b++) ti[b] += v * ra[b];
        }
    }
    /* out[i * n2 + j] += sum_b Tmp[i, b] * E2[j, b] */
    for (int i = 0; i < n1; i++) {
        const double *ti = Tmp + (size_t)i * (size_t)nt2;
        double *oi = out + (size_t)i * (size_t)n2;
        for (int j = 0; j < n2; j++) {
            const double *e2 = E2 + (size_t)j * (size_t)nt2;
            double sum = 0.0;
            for (int b = 0; b < nt2; b++) sum += ti[b] * e2[b];
            oi[j] += sum;
        }
    }
}

/* Sparse U^p_{a,j} table for Gaunt and Breit gauge 16-component contraction:
 *   p = 0: U^0_{aj} = delta_{aj}
 *   p = k: U^k_{aj} = eps_{ajk} */
typedef struct { int n; int a[3]; int j[3]; double w[3]; } UTerm4c;
static const UTerm4c GINT_U4C[4] = {
    { 3, {0, 1, 2}, {0, 1, 2}, { 1.0,  1.0,  1.0} },
    { 2, {1, 2, 0}, {2, 1, 0}, { 1.0, -1.0,  0.0} },
    { 2, {2, 0, 0}, {0, 2, 0}, { 1.0, -1.0,  0.0} },
    { 2, {0, 1, 0}, {1, 0, 0}, { 1.0, -1.0,  0.0} }
};

static void contract_gaunt_16(const double *G9, size_t ntot, double *out16) {
    for (int p = 0; p < 4; p++) {
        const UTerm4c *up = &GINT_U4C[p];
        for (int q = 0; q < 4; q++) {
            const UTerm4c *uq = &GINT_U4C[q];
            double *dst = out16 + ((size_t)p * 4u + (size_t)q) * ntot;
            for (int iu = 0; iu < up->n; iu++) {
                int a = up->a[iu], j = up->j[iu];
                double wp = up->w[iu];
                for (int ju = 0; ju < uq->n; ju++) {
                    if (uq->a[ju] != a) continue;
                    int l = uq->j[ju];
                    double w = wp * uq->w[ju];
                    const double *src = G9 + ((size_t)j * 3u + (size_t)l) * ntot;
                    for (size_t k = 0; k < ntot; k++) dst[k] += w * src[k];
                }
            }
        }
    }
}

void gint_r2e_quartet_ex(const GintContext *ctx,
                         const GintRPair *ab, const GintRPair *cd,
                         GintRWork *work,
                         double *llll, double *ssll, double *llss, double *ssss,
                         double *gaunt_lsls, double *gaunt_lssl,
                         double *gaunt_slls, double *gaunt_slsl,
                         double *gauge_lsls, double *gauge_lssl,
                         double *gauge_slls, double *gauge_slsl) {
    if (!ctx || !ab || !cd) return;
    int n1 = ab->noi * ab->noj;
    int n2 = cd->noi * cd->noj;
    size_t ntot = (size_t)n1 * (size_t)n2;

    if (llll)       memset(llll,       0,  1u * ntot * sizeof(double));
    if (ssll)       memset(ssll,       0,  4u * ntot * sizeof(double));
    if (llss)       memset(llss,       0,  4u * ntot * sizeof(double));
    if (ssss)       memset(ssss,       0, 16u * ntot * sizeof(double));
    if (gaunt_lsls) memset(gaunt_lsls, 0, 16u * ntot * sizeof(double));
    if (gaunt_lssl) memset(gaunt_lssl, 0, 16u * ntot * sizeof(double));
    if (gaunt_slls) memset(gaunt_slls, 0, 16u * ntot * sizeof(double));
    if (gaunt_slsl) memset(gaunt_slsl, 0, 16u * ntot * sizeof(double));
    if (gauge_lsls) memset(gauge_lsls, 0, 16u * ntot * sizeof(double));
    if (gauge_lssl) memset(gauge_lssl, 0, 16u * ntot * sizeof(double));
    if (gauge_slls) memset(gauge_slls, 0, 16u * ntot * sizeof(double));
    if (gauge_slsl) memset(gauge_slsl, 0, 16u * ntot * sizeof(double));

    if (ab->npair == 0 || cd->npair == 0) return;

    bool any_gaunt = (gaunt_lsls || gaunt_lssl || gaunt_slls || gaunt_slsl);
    bool any_gauge = (gauge_lsls || gauge_lssl || gauge_slls || gauge_slsl);
    bool need_coul = (llll || ssll || llss || ssss || any_gaunt);
    bool need_r12  = any_gauge;
    if (!need_coul && !need_r12) return;

    /* Determine maximum kernel degree needed */
    int m_coul = 0;
    if (llll)                   m_coul = ab->L_ll + cd->L_ll;
    if (ssll && ab->L_ss + cd->L_ll > m_coul) m_coul = ab->L_ss + cd->L_ll;
    if (llss && ab->L_ll + cd->L_ss > m_coul) m_coul = ab->L_ll + cd->L_ss;
    if (any_gaunt && ab->L_ls + cd->L_ls > m_coul) m_coul = ab->L_ls + cd->L_ls;
    if (ssss && ab->L_ss + cd->L_ss > m_coul) m_coul = ab->L_ss + cd->L_ss;

    int m_r12 = need_r12 ? (ab->L_ls + cd->L_ls + 2) : 0;
    int m_max = (m_coul > m_r12) ? m_coul : m_r12;

    GintRWork *loc_work = NULL;
    if (!work || work->cap_L < m_max) {
        loc_work = gint_rwork_create(m_max);
        work = loc_work;
    }

    GintTUV *tuv_ab_ll = (llll || llss) ? (GintTUV *)malloc((size_t)ab->ntuv_ll * sizeof(GintTUV)) : NULL;
    GintTUV *tuv_ab_ls = (any_gaunt || any_gauge) ? (GintTUV *)malloc((size_t)ab->ntuv_ls * sizeof(GintTUV)) : NULL;
    GintTUV *tuv_ab_ss = (ssll || ssss) ? (GintTUV *)malloc((size_t)ab->ntuv_ss * sizeof(GintTUV)) : NULL;

    GintTUV *tuv_cd_ll = (llll || ssll) ? (GintTUV *)malloc((size_t)cd->ntuv_ll * sizeof(GintTUV)) : NULL;
    GintTUV *tuv_cd_ls = (any_gaunt || any_gauge) ? (GintTUV *)malloc((size_t)cd->ntuv_ls * sizeof(GintTUV)) : NULL;
    GintTUV *tuv_cd_ss = (llss || ssss) ? (GintTUV *)malloc((size_t)cd->ntuv_ss * sizeof(GintTUV)) : NULL;

    if (tuv_ab_ll) gint_rtuv_fill(ab->L_ll, tuv_ab_ll);
    if (tuv_ab_ls) gint_rtuv_fill(ab->L_ls, tuv_ab_ls);
    if (tuv_ab_ss) gint_rtuv_fill(ab->L_ss, tuv_ab_ss);
    if (tuv_cd_ll) gint_rtuv_fill(cd->L_ll, tuv_cd_ll);
    if (tuv_cd_ls) gint_rtuv_fill(cd->L_ls, tuv_cd_ls);
    if (tuv_cd_ss) gint_rtuv_fill(cd->L_ss, tuv_cd_ss);

    size_t max_rmat = (size_t)ab->ntuv_ss * (size_t)cd->ntuv_ss;
    size_t max_tmp  = (size_t)n1 * (size_t)cd->ntuv_ss;
    double *Rmat = (double *)malloc(max_rmat * sizeof(double));
    double *Tmp  = ensure_tmp(work, max_tmp);

    double *G9_lsls = gaunt_lsls ? (double *)calloc(9u * ntot, sizeof(double)) : NULL;
    double *G9_lssl = gaunt_lssl ? (double *)calloc(9u * ntot, sizeof(double)) : NULL;
    double *G9_slls = gaunt_slls ? (double *)calloc(9u * ntot, sizeof(double)) : NULL;
    double *G9_slsl = gaunt_slsl ? (double *)calloc(9u * ntot, sizeof(double)) : NULL;
    double *Vbuf    = need_r12   ? (double *)malloc(ntot * sizeof(double))    : NULL;

    int mc1 = m_coul + 1;
    int mr1 = m_r12  + 1;

    static const int sym_a[6] = {0, 0, 0, 1, 1, 2};
    static const int sym_b[6] = {0, 1, 2, 1, 2, 2};
    static const int ab_sym_idx[3][3] = { {0, 1, 2}, {1, 3, 4}, {2, 4, 5} };

    for (int ip = 0; ip < ab->npair; ip++) {
        double g1 = ab->gamma[ip];
        double k1 = ab->K[ip];
        const double *P1 = &ab->P[ip * 3];

        for (int iq = 0; iq < cd->npair; iq++) {
            double g2   = cd->gamma[iq];
            double k1k2 = k1 * cd->K[iq];
            const double *P2 = &cd->P[iq * 3];

            /* --- Coulomb kernel (ONE build for LLLL, SSLL, LLSS, SSSS, Gaunt!) --- */
            if (need_coul) {
                gint_rkernel_build(ctx, work, GINT_2E_COULOMB, m_coul, g1, P1, g2, P2, work->R_c);

                if (llll && (ab->kinds & GINT_R_LL) && (cd->kinds & GINT_R_LL)) {
                    build_rmat(work->R_c, mc1, tuv_ab_ll, ab->ntuv_ll, tuv_cd_ll, cd->ntuv_ll,
                               0, 0, 0, k1k2, Rmat);
                    contract_E_R_E(ab->E_ll + (size_t)ip * (size_t)n1 * (size_t)ab->ntuv_ll,
                                   n1, ab->ntuv_ll, Rmat,
                                   cd->E_ll + (size_t)iq * (size_t)n2 * (size_t)cd->ntuv_ll,
                                   n2, cd->ntuv_ll, Tmp, llll);
                }

                if (ssll && (ab->kinds & GINT_R_SS) && (cd->kinds & GINT_R_LL)) {
                    build_rmat(work->R_c, mc1, tuv_ab_ss, ab->ntuv_ss, tuv_cd_ll, cd->ntuv_ll,
                               0, 0, 0, k1k2, Rmat);
                    const double *Ecd = cd->E_ll + (size_t)iq * (size_t)n2 * (size_t)cd->ntuv_ll;
                    for (int p = 0; p < 4; p++) {
                        const double *Eab = ab->E_ss + ((size_t)ip * 4u + (size_t)p) * (size_t)n1 * (size_t)ab->ntuv_ss;
                        contract_E_R_E(Eab, n1, ab->ntuv_ss, Rmat, Ecd, n2, cd->ntuv_ll,
                                       Tmp, ssll + (size_t)p * ntot);
                    }
                }

                if (llss && (ab->kinds & GINT_R_LL) && (cd->kinds & GINT_R_SS)) {
                    build_rmat(work->R_c, mc1, tuv_ab_ll, ab->ntuv_ll, tuv_cd_ss, cd->ntuv_ss,
                               0, 0, 0, k1k2, Rmat);
                    const double *Eab = ab->E_ll + (size_t)ip * (size_t)n1 * (size_t)ab->ntuv_ll;
                    for (int q = 0; q < 4; q++) {
                        const double *Ecd = cd->E_ss + ((size_t)iq * 4u + (size_t)q) * (size_t)n2 * (size_t)cd->ntuv_ss;
                        contract_E_R_E(Eab, n1, ab->ntuv_ll, Rmat, Ecd, n2, cd->ntuv_ss,
                                       Tmp, llss + (size_t)q * ntot);
                    }
                }

                if (ssss && (ab->kinds & GINT_R_SS) && (cd->kinds & GINT_R_SS)) {
                    build_rmat(work->R_c, mc1, tuv_ab_ss, ab->ntuv_ss, tuv_cd_ss, cd->ntuv_ss,
                               0, 0, 0, k1k2, Rmat);
                    for (int p = 0; p < 4; p++) {
                        const double *Eab = ab->E_ss + ((size_t)ip * 4u + (size_t)p) * (size_t)n1 * (size_t)ab->ntuv_ss;
                        /* Pre-multiply Tmp = Eab * Rmat ONCE per p, then contract with all 4 q! */
                        memset(Tmp, 0, (size_t)n1 * (size_t)cd->ntuv_ss * sizeof(double));
                        for (int i = 0; i < n1; i++) {
                            const double *e1 = Eab + (size_t)i * (size_t)ab->ntuv_ss;
                            double *ti = Tmp + (size_t)i * (size_t)cd->ntuv_ss;
                            for (int a = 0; a < ab->ntuv_ss; a++) {
                                double v = e1[a];
                                if (v == 0.0) continue;
                                const double *ra = Rmat + (size_t)a * (size_t)cd->ntuv_ss;
                                for (int b = 0; b < cd->ntuv_ss; b++) ti[b] += v * ra[b];
                            }
                        }
                        for (int q = 0; q < 4; q++) {
                            const double *Ecd = cd->E_ss + ((size_t)iq * 4u + (size_t)q) * (size_t)n2 * (size_t)cd->ntuv_ss;
                            double *out = ssss + ((size_t)p * 4u + (size_t)q) * ntot;
                            for (int i = 0; i < n1; i++) {
                                const double *ti = Tmp + (size_t)i * (size_t)cd->ntuv_ss;
                                double *oi = out + (size_t)i * (size_t)n2;
                                for (int j = 0; j < n2; j++) {
                                    const double *e2 = Ecd + (size_t)j * (size_t)cd->ntuv_ss;
                                    double sum = 0.0;
                                    for (int b = 0; b < cd->ntuv_ss; b++) sum += ti[b] * e2[b];
                                    oi[j] += sum;
                                }
                            }
                        }
                    }
                }

                if (G9_lsls || G9_lssl || G9_slls || G9_slsl) {
                    build_rmat(work->R_c, mc1, tuv_ab_ls, ab->ntuv_ls, tuv_cd_ls, cd->ntuv_ls,
                               0, 0, 0, k1k2, Rmat);
                    for (int bpass = 0; bpass < 2; bpass++) {
                        double *g9_ls = (bpass == 0) ? G9_lsls : G9_slls;
                        double *g9_sl = (bpass == 0) ? G9_lssl : G9_slsl;
                        const double *Eab_base = (bpass == 0) ? ab->E_ls : ab->E_sl;
                        if ((!g9_ls && !g9_sl) || !Eab_base) continue;

                        for (int j = 0; j < 3; j++) {
                            const double *Eab = Eab_base + ((size_t)ip * 3u + (size_t)j) * (size_t)n1 * (size_t)ab->ntuv_ls;
                            memset(Tmp, 0, (size_t)n1 * (size_t)cd->ntuv_ls * sizeof(double));
                            for (int i = 0; i < n1; i++) {
                                const double *e1 = Eab + (size_t)i * (size_t)ab->ntuv_ls;
                                double *ti = Tmp + (size_t)i * (size_t)cd->ntuv_ls;
                                for (int a = 0; a < ab->ntuv_ls; a++) {
                                    double v = e1[a];
                                    if (v == 0.0) continue;
                                    const double *ra = Rmat + (size_t)a * (size_t)cd->ntuv_ls;
                                    for (int b = 0; b < cd->ntuv_ls; b++) ti[b] += v * ra[b];
                                }
                            }
                            if (g9_ls && (cd->kinds & GINT_R_LS)) {
                                for (int l = 0; l < 3; l++) {
                                    const double *Ecd = cd->E_ls + ((size_t)iq * 3u + (size_t)l) * (size_t)n2 * (size_t)cd->ntuv_ls;
                                    double *out = g9_ls + ((size_t)j * 3u + (size_t)l) * ntot;
                                    for (int i = 0; i < n1; i++) {
                                        const double *ti = Tmp + (size_t)i * (size_t)cd->ntuv_ls;
                                        double *oi = out + (size_t)i * (size_t)n2;
                                        for (int k = 0; k < n2; k++) {
                                            const double *e2 = Ecd + (size_t)k * (size_t)cd->ntuv_ls;
                                            double sum = 0.0;
                                            for (int b = 0; b < cd->ntuv_ls; b++) sum += ti[b] * e2[b];
                                            oi[k] += sum;
                                        }
                                    }
                                }
                            }
                            if (g9_sl && (cd->kinds & GINT_R_SL)) {
                                for (int l = 0; l < 3; l++) {
                                    const double *Ecd = cd->E_sl + ((size_t)iq * 3u + (size_t)l) * (size_t)n2 * (size_t)cd->ntuv_ls;
                                    double *out = g9_sl + ((size_t)j * 3u + (size_t)l) * ntot;
                                    for (int i = 0; i < n1; i++) {
                                        const double *ti = Tmp + (size_t)i * (size_t)cd->ntuv_ls;
                                        double *oi = out + (size_t)i * (size_t)n2;
                                        for (int k = 0; k < n2; k++) {
                                            const double *e2 = Ecd + (size_t)k * (size_t)cd->ntuv_ls;
                                            double sum = 0.0;
                                            for (int b = 0; b < cd->ntuv_ls; b++) sum += ti[b] * e2[b];
                                            oi[k] += sum;
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            /* --- Breit gauge kernel (ONE r12 build -> 6 shifted Rmat -> 16-comp C_pq) --- */
            if (need_r12) {
                gint_rkernel_build(ctx, work, GINT_2E_R12, m_r12, g1, P1, g2, P2, work->R_r);

                for (int sab = 0; sab < 6; sab++) {
                    int a0 = sym_a[sab], b0 = sym_b[sab];
                    int shx = (a0 == 0) + (b0 == 0);
                    int shy = (a0 == 1) + (b0 == 1);
                    int shz = (a0 == 2) + (b0 == 2);
                    build_rmat(work->R_r, mr1, tuv_ab_ls, ab->ntuv_ls, tuv_cd_ls, cd->ntuv_ls,
                               shx, shy, shz, k1k2, Rmat);

                    for (int bpass = 0; bpass < 2; bpass++) {
                        double *gout_ls = (bpass == 0) ? gauge_lsls : gauge_slls;
                        double *gout_sl = (bpass == 0) ? gauge_lssl : gauge_slsl;
                        const double *Eab_base = (bpass == 0) ? ab->E_ls : ab->E_sl;
                        if ((!gout_ls && !gout_sl) || !Eab_base) continue;

                        for (int j = 0; j < 3; j++) {
                            const double *Eab = Eab_base + ((size_t)ip * 3u + (size_t)j) * (size_t)n1 * (size_t)ab->ntuv_ls;
                            memset(Tmp, 0, (size_t)n1 * (size_t)cd->ntuv_ls * sizeof(double));
                            for (int i = 0; i < n1; i++) {
                                const double *e1 = Eab + (size_t)i * (size_t)ab->ntuv_ls;
                                double *ti = Tmp + (size_t)i * (size_t)cd->ntuv_ls;
                                for (int a = 0; a < ab->ntuv_ls; a++) {
                                    double v = e1[a];
                                    if (v == 0.0) continue;
                                    const double *ra = Rmat + (size_t)a * (size_t)cd->ntuv_ls;
                                    for (int b = 0; b < cd->ntuv_ls; b++) ti[b] += v * ra[b];
                                }
                            }

                            for (int kpass = 0; kpass < 2; kpass++) {
                                double *gout = (kpass == 0) ? gout_ls : gout_sl;
                                const double *Ecd_base = (kpass == 0) ? cd->E_ls : cd->E_sl;
                                if (!gout || !Ecd_base) continue;

                                for (int l = 0; l < 3; l++) {
                                    const double *Ecd = Ecd_base + ((size_t)iq * 3u + (size_t)l) * (size_t)n2 * (size_t)cd->ntuv_ls;
                                    for (int i = 0; i < n1; i++) {
                                        const double *ti = Tmp + (size_t)i * (size_t)cd->ntuv_ls;
                                        double *vi = Vbuf + (size_t)i * (size_t)n2;
                                        for (int k = 0; k < n2; k++) {
                                            const double *e2 = Ecd + (size_t)k * (size_t)cd->ntuv_ls;
                                            double sum = 0.0;
                                            for (int b = 0; b < cd->ntuv_ls; b++) sum += ti[b] * e2[b];
                                            vi[k] = sum;
                                        }
                                    }

                                    for (int p = 0; p < 4; p++) {
                                        const UTerm4c *up = &GINT_U4C[p];
                                        for (int iu = 0; iu < up->n; iu++) {
                                            if (up->j[iu] != j) continue;
                                            int aa = up->a[iu];
                                            double wp = up->w[iu];
                                            for (int q = 0; q < 4; q++) {
                                                const UTerm4c *uq = &GINT_U4C[q];
                                                for (int ju = 0; ju < uq->n; ju++) {
                                                    if (uq->j[ju] != l) continue;
                                                    int bb = uq->a[ju];
                                                    if (ab_sym_idx[aa][bb] != sab) continue;
                                                    double w = wp * uq->w[ju];
                                                    double *dst = gout + ((size_t)p * 4u + (size_t)q) * ntot;
                                                    for (size_t kk = 0; kk < ntot; kk++) dst[kk] += w * Vbuf[kk];
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    if (G9_lsls) { contract_gaunt_16(G9_lsls, ntot, gaunt_lsls); free(G9_lsls); }
    if (G9_lssl) { contract_gaunt_16(G9_lssl, ntot, gaunt_lssl); free(G9_lssl); }
    if (G9_slls) { contract_gaunt_16(G9_slls, ntot, gaunt_slls); free(G9_slls); }
    if (G9_slsl) { contract_gaunt_16(G9_slsl, ntot, gaunt_slsl); free(G9_slsl); }
    free(Vbuf);
    free(Rmat);
    free(tuv_cd_ss); free(tuv_cd_ls); free(tuv_cd_ll);
    free(tuv_ab_ss); free(tuv_ab_ls); free(tuv_ab_ll);
    if (loc_work) gint_rwork_destroy(loc_work);
}

void gint_r2e_quartet(const GintContext *ctx,
                      const GintRPair *ab, const GintRPair *cd,
                      GintRWork *work,
                      double *llll, double *ssll, double *llss, double *ssss,
                      double *gaunt_lsls, double *gaunt_lssl,
                      double *gauge_lsls, double *gauge_lssl) {
    gint_r2e_quartet_ex(ctx, ab, cd, work,
                        llll, ssll, llss, ssss,
                        gaunt_lsls, gaunt_lssl, NULL, NULL,
                        gauge_lsls, gauge_lssl, NULL, NULL);
}

/* ============================================================================
 * 3. Per-Kind Schwarz Bounds on GintRPair
 * ============================================================================ */

void gint_rpair_compute_schwarz(const GintContext *ctx, GintRPair *pair) {
    if (!ctx || !pair || pair->has_schwarz) return;
    pair->schwarz_ll = 0.0;
    pair->schwarz_ss_max = 0.0;
    pair->schwarz_gaunt_ls = 0.0;
    pair->schwarz_gaunt_sl = 0.0;
    for (int p = 0; p < 4; p++) pair->schwarz_ss[p] = 0.0;
    for (int a = 0; a < 3; a++) { pair->schwarz_ls[a] = 0.0; pair->schwarz_sl[a] = 0.0; }
    pair->has_schwarz = true;
    if (pair->npair == 0) return;

    int n1 = pair->noi * pair->noj;
    size_t ntot = (size_t)n1 * (size_t)n1;

    int Lmax = pair->L_ss * 2;
    GintRWork *work = gint_rwork_create(Lmax);

    if (pair->kinds & GINT_R_LL) {
        double *buf = (double *)malloc(ntot * sizeof(double));
        gint_r2e_quartet(ctx, pair, pair, work, buf, NULL, NULL, NULL, NULL, NULL, NULL, NULL);
        double mx = 0.0;
        for (int ij = 0; ij < n1; ij++) {
            double v = fabs(buf[(size_t)ij * (size_t)n1 + (size_t)ij]);
            if (v > mx) mx = v;
        }
        pair->schwarz_ll = sqrt(mx);
        free(buf);
    }

    if (pair->kinds & GINT_R_SS) {
        double *buf = (double *)malloc(16u * ntot * sizeof(double));
        gint_r2e_quartet(ctx, pair, pair, work, NULL, NULL, NULL, buf, NULL, NULL, NULL, NULL);
        double smax = 0.0;
        for (int p = 0; p < 4; p++) {
            const double *blk = buf + ((size_t)p * 4u + (size_t)p) * ntot;
            double mx = 0.0;
            for (int ij = 0; ij < n1; ij++) {
                double v = fabs(blk[(size_t)ij * (size_t)n1 + (size_t)ij]);
                if (v > mx) mx = v;
            }
            pair->schwarz_ss[p] = sqrt(mx);
            if (pair->schwarz_ss[p] > smax) smax = pair->schwarz_ss[p];
        }
        pair->schwarz_ss_max = smax;
        free(buf);
    }

    if (pair->kinds & (GINT_R_LS | GINT_R_SL)) {
        /* Exact contracted Gaunt diagonal C^Gaunt_{pp}(ab|ab) (also bounds Breit = -Gaunt + 0.5*Gauge!) */
        double *b_ls = (pair->kinds & GINT_R_LS) ? (double *)malloc(16u * ntot * sizeof(double)) : NULL;
        double *b_sl = (pair->kinds & GINT_R_SL) ? (double *)malloc(16u * ntot * sizeof(double)) : NULL;
        gint_r2e_quartet_ex(ctx, pair, pair, work,
                            NULL, NULL, NULL, NULL,
                            b_ls, NULL, NULL, b_sl,
                            NULL, NULL, NULL, NULL);
        if (b_ls) {
            double mx = 0.0;
            for (int p = 0; p < 4; p++) {
                const double *blk = b_ls + ((size_t)p * 4u + (size_t)p) * ntot;
                for (int ij = 0; ij < n1; ij++) {
                    double v = fabs(blk[(size_t)ij * (size_t)n1 + (size_t)ij]);
                    if (v > mx) mx = v;
                }
            }
            pair->schwarz_gaunt_ls = sqrt(mx);
            free(b_ls);
        }
        if (b_sl) {
            double mx = 0.0;
            for (int p = 0; p < 4; p++) {
                const double *blk = b_sl + ((size_t)p * 4u + (size_t)p) * ntot;
                for (int ij = 0; ij < n1; ij++) {
                    double v = fabs(blk[(size_t)ij * (size_t)n1 + (size_t)ij]);
                    if (v > mx) mx = v;
                }
            }
            pair->schwarz_gaunt_sl = sqrt(mx);
            free(b_sl);
        }
        /* Direct diagonal (g_a | 1/r12 | g_a) for a = 0,1,2 */
        int nt = pair->ntuv_ls;
        int m_coul = pair->L_ls * 2;
        int mc1 = m_coul + 1;
        GintTUV *tuv = (GintTUV *)malloc((size_t)nt * sizeof(GintTUV));
        gint_rtuv_fill(pair->L_ls, tuv);
        double *Rmat = (double *)malloc((size_t)nt * (size_t)nt * sizeof(double));
        double *Tmp  = ensure_tmp(work, (size_t)n1 * (size_t)nt);

        double *diag_ls = (pair->kinds & GINT_R_LS) ? (double *)calloc(3u * (size_t)n1, sizeof(double)) : NULL;
        double *diag_sl = (pair->kinds & GINT_R_SL) ? (double *)calloc(3u * (size_t)n1, sizeof(double)) : NULL;

        for (int ip = 0; ip < pair->npair; ip++) {
            for (int iq = 0; iq < pair->npair; iq++) {
                gint_rkernel_build(ctx, work, GINT_2E_COULOMB, m_coul,
                                   pair->gamma[ip], &pair->P[ip * 3],
                                   pair->gamma[iq], &pair->P[iq * 3], work->R_c);
                build_rmat(work->R_c, mc1, tuv, nt, tuv, nt, 0, 0, 0, pair->K[ip] * pair->K[iq], Rmat);

                for (int a = 0; a < 3; a++) {
                    if (diag_ls) {
                        const double *E1 = pair->E_ls + ((size_t)ip * 3u + (size_t)a) * (size_t)n1 * (size_t)nt;
                        const double *E2 = pair->E_ls + ((size_t)iq * 3u + (size_t)a) * (size_t)n1 * (size_t)nt;
                        for (int ij = 0; ij < n1; ij++) {
                            const double *e1 = E1 + (size_t)ij * (size_t)nt;
                            const double *e2 = E2 + (size_t)ij * (size_t)nt;
                            double sum = 0.0;
                            for (int u = 0; u < nt; u++) {
                                double ev = e1[u];
                                if (ev == 0.0) continue;
                                const double *ru = Rmat + (size_t)u * (size_t)nt;
                                double inner = 0.0;
                                for (int v = 0; v < nt; v++) inner += ru[v] * e2[v];
                                sum += ev * inner;
                            }
                            diag_ls[(size_t)a * (size_t)n1 + (size_t)ij] += sum;
                        }
                    }
                    if (diag_sl) {
                        const double *E1 = pair->E_sl + ((size_t)ip * 3u + (size_t)a) * (size_t)n1 * (size_t)nt;
                        const double *E2 = pair->E_sl + ((size_t)iq * 3u + (size_t)a) * (size_t)n1 * (size_t)nt;
                        for (int ij = 0; ij < n1; ij++) {
                            const double *e1 = E1 + (size_t)ij * (size_t)nt;
                            const double *e2 = E2 + (size_t)ij * (size_t)nt;
                            double sum = 0.0;
                            for (int u = 0; u < nt; u++) {
                                double ev = e1[u];
                                if (ev == 0.0) continue;
                                const double *ru = Rmat + (size_t)u * (size_t)nt;
                                double inner = 0.0;
                                for (int v = 0; v < nt; v++) inner += ru[v] * e2[v];
                                sum += ev * inner;
                            }
                            diag_sl[(size_t)a * (size_t)n1 + (size_t)ij] += sum;
                        }
                    }
                }
            }
        }
        (void)Tmp;
        for (int a = 0; a < 3; a++) {
            if (diag_ls) {
                double mx = 0.0;
                for (int ij = 0; ij < n1; ij++) {
                    double v = fabs(diag_ls[(size_t)a * (size_t)n1 + (size_t)ij]);
                    if (v > mx) mx = v;
                }
                pair->schwarz_ls[a] = sqrt(mx);
            }
            if (diag_sl) {
                double mx = 0.0;
                for (int ij = 0; ij < n1; ij++) {
                    double v = fabs(diag_sl[(size_t)a * (size_t)n1 + (size_t)ij]);
                    if (v > mx) mx = v;
                }
                pair->schwarz_sl[a] = sqrt(mx);
            }
        }
        free(diag_sl);
        free(diag_ls);
        free(Rmat);
        free(tuv);
    }

    gint_rwork_destroy(work);
}
