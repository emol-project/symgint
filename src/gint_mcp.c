/*
 * ============================================================================
 * gint_mcp.c  --  Model Core Potential (MCP) integral evaluation
 * ============================================================================
 * Generalizes Sasaki's FVALUM (3-center Gaussian product + GLAD + GINTA)
 * to support full Sakai-Miyoshi / GAMESS-US Model Core Potentials:
 *
 *   1. Local potential terms:
 *        <a | r_C^(n_power - 1) * exp(-alpha * r_C^2) | b>
 *      - n_power == 0 : (1/r_C) exp(-alpha r_C^2)  [FVALUM NMPOT = 0]
 *      - n_power == 1 :         exp(-alpha r_C^2)  [FVALUM NMPOT = 1]
 *      - n_power >= 2 : (r_C^2)^m * {1 or 1/r_C} * exp(-alpha r_C^2)
 *                       expanded via GLAD steps around R_C.
 *
 *   2. Non-local core projection operator:
 *        sum_c B_c * sum_{m=-l_c}^{l_c} <a | psi_{c,m}><psi_{c,m} | b>
 *      evaluated via standard GINT overlap + spherical harmonic projection.
 * ============================================================================
 */
#include "gint_mcp.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const double GINT_PI_32 = 5.56832799683170784528; /* pi^(3/2) */
static const double GINT_2PI   = 6.28318530717958647692; /* 2*pi */

/* ============================================================================
 * 1. Local MCP term: <a | r_C^(n_power - 1) exp(-alpha * r_C^2) | b>
 * ============================================================================ */
void gint_mcp_local_term(const GintContext *ctx, const GintMol *mol,
                         int ish, int jsh, const double Rc[3],
                         int n_power, double alpha, double *buf) {
    const GintShell *sa = &mol->shells[ish];
    const GintShell *sb = &mol->shells[jsh];
    int la = sa->l, lb = sb->l;
    int nci = gint_ncart(la), ncj = gint_ncart(lb);
    memset(buf, 0, (size_t)nci * (size_t)ncj * sizeof(double));
    if (n_power < 0) return;

    const double *Ra = &mol->atm_xyz[sa->atm_idx * 3];
    const double *Rb = &mol->atm_xyz[sb->atm_idx * 3];
    double rab2 = 0.0;
    for (int d = 0; d < 3; d++) {
        double diff = Ra[d] - Rb[d];
        rab2 += diff * diff;
    }

    GintCartPow pa_s[64], pb_s[64];
    GintCartPow *pa = (nci <= 64) ? pa_s : (GintCartPow *)malloc((size_t)nci * sizeof(GintCartPow));
    GintCartPow *pb = (ncj <= 64) ? pb_s : (GintCartPow *)malloc((size_t)ncj * sizeof(GintCartPow));
    gint_cart_powers(la, pa);
    gint_cart_powers(lb, pb);

    int m_pow   = n_power / 2;         /* (r_C^2)^m_pow */
    bool is_odd = ((n_power & 1) != 0); /* odd => Gaussian overlap; even => 1/r_C Boys */

    int na1 = la + 1, nb1 = lb + 1;
    int q_stride = la + lb + 1;
    int max_deg  = la + lb + 2 * m_pow;
    int m_max    = la + lb + 2 * m_pow;

    size_t q_per_ax = (size_t)na1 * (size_t)nb1 * (size_t)q_stride;
    double *Q1d     = (double *)malloc(3u * q_per_ax * sizeof(double));
    double *qwork   = (double *)malloc((size_t)(max_deg + 1) * sizeof(double));

    /* Buffers for even n_power (Coulomb-type) or odd n_power (overlap-type) */
    int h_stride    = max_deg + 1;
    size_t h_per_ax = (size_t)na1 * (size_t)nb1 * (size_t)h_stride;
    double *H1d     = is_odd ? NULL : (double *)malloc(3u * h_per_ax * sizeof(double));
    int    *Hdeg    = is_odd ? NULL : (int    *)malloc(3u * (size_t)na1 * (size_t)nb1 * sizeof(int));
    double *Wboys   = is_odd ? NULL : (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *Hxy     = is_odd ? NULL : (double *)malloc((size_t)(m_max + 1) * sizeof(double));
    double *M0_1d   = is_odd ? (double *)malloc(3u * (size_t)na1 * (size_t)nb1 * sizeof(double)) : NULL;

    double thresh = ctx->pair_thresh;

    for (int ia = 0; ia < sa->nprim; ia++) {
        double ea = sa->exp[ia];
        double ca = sa->coef[ia];
        for (int ib = 0; ib < sb->nprim; ib++) {
            double eb = sb->exp[ib];
            double g0 = ea + eb;
            double afx_ab = rab2 * ea * eb / g0;
            if (afx_ab > thresh) continue;

            double g = g0 + alpha;
            double inv_g  = 1.0 / g;
            double inv_2g = 0.5 * inv_g;

            double P_ab[3], P[3], rc_diff2 = 0.0;
            for (int d = 0; d < 3; d++) {
                P_ab[d] = (ea * Ra[d] + eb * Rb[d]) / g0;
                P[d]    = (ea * Ra[d] + eb * Rb[d] + alpha * Rc[d]) * inv_g;
                double dr = P_ab[d] - Rc[d];
                rc_diff2 += dr * dr;
            }
            double afx = afx_ab + (g0 * alpha * inv_g) * rc_diff2;
            if (afx > thresh) continue;

            double Kabc = exp(-afx) * ca * sb->coef[ib];

            /* Build 3-center 1D GLAD tables around composite center P */
            for (int d = 0; d < 3; d++) {
                double *Qd = Q1d + (size_t)d * q_per_ax;
                memset(Qd, 0, q_per_ax * sizeof(double));
                gint_glad_table_1d(Qd, la, lb, P[d] - Ra[d], P[d] - Rb[d], inv_2g);
            }

            double s[3] = { P[0] - Rc[0], P[1] - Rc[1], P[2] - Rc[2] };

            if (!is_odd) {
                /* Precompute Boys weights (-2*g)^k F_k(g * s^2) */
                double s2 = s[0]*s[0] + s[1]*s[1] + s[2]*s[2];
                gint_boys_eval(ctx, m_max, g * s2, Wboys);
                double ws = 1.0, m2g = -2.0 * g;
                for (int k = 0; k <= m_max; k++) {
                    Wboys[k] *= ws;
                    ws *= m2g;
                }
            }

            double base_pref = is_odd
                             ? (Kabc * GINT_PI_32 / (g * sqrt(g)))
                             : (Kabc * (GINT_2PI * inv_g));

            /* Expand (r_C^2)^m_pow = sum_{u+v+w=m_pow} C(m_pow; u,v,w) (x-Xc)^{2u}(y-Yc)^{2v}(z-Zc)^{2w} */
            for (int u = 0; u <= m_pow; u++) {
                for (int v = 0; v <= m_pow - u; v++) {
                    int w = m_pow - u - v;
                    double trinom = ctx->fact[m_pow]
                                  / (ctx->fact[u] * ctx->fact[v] * ctx->fact[w]);
                    double pref = base_pref * trinom;
                    int pvec[3] = { 2 * u, 2 * v, 2 * w };

                    if (is_odd) {
                        /* Overlap-type: take degree-0 coefficient after 2*p GLAD shifts around Rc */
                        for (int ax = 0; ax < 3; ax++) {
                            const double *Qax = Q1d + (size_t)ax * q_per_ax;
                            int extra = pvec[ax];
                            for (int na = 0; na <= la; na++) {
                                for (int nb = 0; nb <= lb; nb++) {
                                    const double *qsrc = Qax + ((size_t)na * (size_t)nb1 + (size_t)nb) * (size_t)q_stride;
                                    if (extra == 0) {
                                        M0_1d[(ax * na1 + na) * nb1 + nb] = qsrc[0];
                                    } else {
                                        int deg = na + nb;
                                        memcpy(qwork, qsrc, (size_t)(deg + 1) * sizeof(double));
                                        for (int st = 0; st < extra; st++) {
                                            gint_glad_step(qwork, deg + st, s[ax], inv_2g);
                                        }
                                        M0_1d[(ax * na1 + na) * nb1 + nb] = qwork[0];
                                    }
                                }
                            }
                        }

                        for (int j = 0; j < ncj; j++) {
                            int bx = pb[j].nx, by = pb[j].ny, bz = pb[j].nz;
                            for (int i = 0; i < nci; i++) {
                                double vx = M0_1d[(0 * na1 + pa[i].nx) * nb1 + bx];
                                double vy = M0_1d[(1 * na1 + pa[i].ny) * nb1 + by];
                                double vz = M0_1d[(2 * na1 + pa[i].nz) * nb1 + bz];
                                buf[j * nci + i] += pref * vx * vy * vz;
                            }
                        }
                    } else {
                        /* Coulomb-type: Sasaki GINTA -> H_x * H_y * H_z contracted with Wboys */
                        for (int ax = 0; ax < 3; ax++) {
                            const double *Qax = Q1d + (size_t)ax * q_per_ax;
                            int extra = pvec[ax];
                            for (int na = 0; na <= la; na++) {
                                for (int nb = 0; nb <= lb; nb++) {
                                    const double *qsrc = Qax + ((size_t)na * (size_t)nb1 + (size_t)nb) * (size_t)q_stride;
                                    int deg = na + nb;
                                    double *hdst = H1d + ((size_t)ax * (size_t)na1 + (size_t)na) * (size_t)nb1 * (size_t)h_stride
                                                       + (size_t)nb * (size_t)h_stride;
                                    if (extra == 0) {
                                        Hdeg[(ax * na1 + na) * nb1 + nb] =
                                            gint_ginta_to_H(ctx, qsrc, deg, s[ax], hdst);
                                    } else {
                                        memcpy(qwork, qsrc, (size_t)(deg + 1) * sizeof(double));
                                        for (int st = 0; st < extra; st++) {
                                            gint_glad_step(qwork, deg + st, s[ax], inv_2g);
                                        }
                                        Hdeg[(ax * na1 + na) * nb1 + nb] =
                                            gint_ginta_to_H(ctx, qwork, deg + extra, s[ax], hdst);
                                    }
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
                }
            }
        }
    }

    free(M0_1d);
    free(Hxy);
    free(Wboys);
    free(Hdeg);
    free(H1d);
    free(qwork);
    free(Q1d);
    if (pa != pa_s) free(pa);
    if (pb != pb_s) free(pb);
}

void gint_mcp_local_atom_add(const GintContext *ctx, const GintMol *mol,
                             int ish, int jsh, const double Rc[3],
                             const GintMcpAtomDef *mcp, double *buf) {
    if (!mcp || mcp->n_local <= 0) return;
    int ntot = gint_ncart(mol->shells[ish].l) * gint_ncart(mol->shells[jsh].l);
    double *tmp = (double *)malloc((size_t)ntot * sizeof(double));
    if (!tmp) return;

    double zscale = mcp->scale_by_neg_zeff ? (-mcp->z_eff) : 1.0;

    for (int k = 0; k < mcp->n_local; k++) {
        const GintMcpLocalTerm *term = &mcp->local_terms[k];
        double w = zscale * term->coeff;
        if (w == 0.0) continue;
        gint_mcp_local_term(ctx, mol, ish, jsh, Rc, term->n_power, term->alpha, tmp);
        for (int idx = 0; idx < ntot; idx++) {
            buf[idx] += w * tmp[idx];
        }
    }
    free(tmp);
}

/* ============================================================================
 * 2. Non-local core projection operator:
 *      sum_c B_c * sum_{m=-l_c}^{l_c} <a | psi_{c,m}><psi_{c,m} | b>
 * ============================================================================ */

/* Helper: compute radial-normalized bare coefficients for a core orbital */
static double *build_core_radial_coef(const GintMcpCoreOrb *core, bool raw_coef) {
    int np = core->nprim;
    int lc = core->l;
    double *c = (double *)malloc((size_t)np * sizeof(double));
    if (!c) return NULL;

    if (!raw_coef) {
        memcpy(c, core->coef, (size_t)np * sizeof(double));
        return c;
    }

    for (int p = 0; p < np; p++) {
        c[p] = core->coef[p] * gint_norm_radial(lc, core->exp[p]);
    }
    /* Renormalize radial contraction so int_0^inf R_c(r)^2 r^2 dr = 1 */
    double n1 = lc + 1.5;
    double gn = tgamma(n1);
    double ov = 0.0;
    for (int p = 0; p < np; p++) {
        for (int q = 0; q < np; q++) {
            double gi = gn / (2.0 * pow(core->exp[p] + core->exp[q], n1));
            ov += c[p] * c[q] * gi;
        }
    }
    if (ov > 0.0) {
        double inv = 1.0 / sqrt(ov);
        for (int p = 0; p < np; p++) c[p] *= inv;
    }
    return c;
}

/* Compute overlap <valence_shell | core_spherical_shell>: out[m * nc_val + i] */
static void compute_val_core_ovl(const GintContext *ctx, const GintMol *mol,
                                 int ish, const double Rc[3],
                                 const GintMcpCoreOrb *core,
                                 const double *core_coef, double *out_sph) {
    const GintShell *sv = &mol->shells[ish];
    const double *Rv = &mol->atm_xyz[sv->atm_idx * 3];

    /* Build temporary 2-atom, 2-shell molecule for exact reuse of gint_pair_create + gint_1e_ovl */
    double chg[2] = { 0.0, 0.0 };
    double xyz[6] = { Rv[0], Rv[1], Rv[2],  Rc[0], Rc[1], Rc[2] };
    GintMol *tmp_mol = gint_mol_create(2, chg, xyz, 2);
    gint_mol_set_shell(tmp_mol, 0, 0, sv->l,   sv->nprim,   sv->exp,   sv->coef);
    gint_mol_set_shell(tmp_mol, 1, 1, core->l, core->nprim, core->exp, core_coef);

    GintPair *pair = gint_pair_create(ctx, tmp_mol, 0, 1, 0);
    int ncv = gint_ncart(sv->l);
    int ncc = gint_ncart(core->l);
    int nsc = gint_nsph(core->l);

    double *ovl_cart = (double *)malloc((size_t)ncv * (size_t)ncc * sizeof(double));
    gint_1e_ovl(ctx, pair, ovl_cart);

    /* Transform ket (core) from bare Cartesian -> unit spherical:
     *   out_sph[m * ncv + i] = sum_{c} T_core[m, c] * ovl_cart[c * ncv + i]
     */
    const GintAngTransform *Tc = gint_get_c2s(ctx, core->l, GINT_SPH_LIBCINT);
    for (int m = 0; m < nsc; m++) {
        const double *mrow = Tc->mat + (size_t)m * (size_t)ncc;
        double *dcol = out_sph + (size_t)m * (size_t)ncv;
        for (int i = 0; i < ncv; i++) dcol[i] = 0.0;
        for (int c = 0; c < ncc; c++) {
            double w = mrow[c];
            if (w == 0.0) continue;
            const double *scol = ovl_cart + (size_t)c * (size_t)ncv;
            for (int i = 0; i < ncv; i++) dcol[i] += w * scol[i];
        }
    }

    free(ovl_cart);
    gint_pair_destroy(pair);
    gint_mol_destroy(tmp_mol);
}

void gint_mcp_proj_atom_add(const GintContext *ctx, const GintMol *mol,
                            int ish, int jsh, const double Rc[3],
                            const GintMcpAtomDef *mcp, double *buf) {
    if (!mcp || mcp->n_core <= 0) return;

    int nci = gint_ncart(mol->shells[ish].l);
    int ncj = gint_ncart(mol->shells[jsh].l);

    for (int ic = 0; ic < mcp->n_core; ic++) {
        const GintMcpCoreOrb *core = &mcp->core_orbs[ic];
        if (core->b_shift == 0.0) continue;

        double *c_coef = build_core_radial_coef(core, mcp->core_raw_coef);
        int nsc = gint_nsph(core->l);

        double *Sac = (double *)malloc((size_t)nci * (size_t)nsc * sizeof(double));
        compute_val_core_ovl(ctx, mol, ish, Rc, core, c_coef, Sac);

        double *Sbc = Sac;
        if (ish != jsh) {
            Sbc = (double *)malloc((size_t)ncj * (size_t)nsc * sizeof(double));
            compute_val_core_ovl(ctx, mol, jsh, Rc, core, c_coef, Sbc);
        }

        double B = core->b_shift;
        for (int m = 0; m < nsc; m++) {
            const double *sa_m = Sac + (size_t)m * (size_t)nci;
            const double *sb_m = Sbc + (size_t)m * (size_t)ncj;
            for (int j = 0; j < ncj; j++) {
                double bw = B * sb_m[j];
                double *dcol = buf + (size_t)j * (size_t)nci;
                for (int i = 0; i < nci; i++) {
                    dcol[i] += bw * sa_m[i];
                }
            }
        }

        if (Sbc != Sac) free(Sbc);
        free(Sac);
        free(c_coef);
    }
}

/* ============================================================================
 * 3. Full MCP one-electron potential for shell pair (ish, jsh)
 * ============================================================================ */
void gint_mcp_1e_total(const GintContext *ctx, const GintMol *mol,
                       const GintMcpMol *mcp_mol,
                       int ish, int jsh, double *buf) {
    int nci  = gint_ncart(mol->shells[ish].l);
    int ncj  = gint_ncart(mol->shells[jsh].l);
    int ntot = nci * ncj;
    memset(buf, 0, (size_t)ntot * sizeof(double));

    GintPair *pair = gint_pair_create(ctx, mol, ish, jsh, 0);
    if (!pair) return;

    double *v_tmp = (double *)malloc((size_t)ntot * sizeof(double));

    for (int iatm = 0; iatm < mol->natm; iatm++) {
        const double *Rc = &mol->atm_xyz[iatm * 3];
        const GintMcpAtomDef *mcp = (mcp_mol && mcp_mol->atom_mcp)
                                  ? mcp_mol->atom_mcp[iatm]
                                  : NULL;

        double zeff = mcp ? mcp->z_eff : mol->atm_charge[iatm];
        if (zeff != 0.0) {
            gint_1e_pot_center(ctx, pair, Rc, v_tmp);
            for (int idx = 0; idx < ntot; idx++) {
                buf[idx] -= zeff * v_tmp[idx];
            }
        }

        if (mcp) {
            gint_mcp_local_atom_add(ctx, mol, ish, jsh, Rc, mcp, buf);
            gint_mcp_proj_atom_add(ctx, mol, ish, jsh, Rc, mcp, buf);
        }
    }

    free(v_tmp);
    gint_pair_destroy(pair);
}
