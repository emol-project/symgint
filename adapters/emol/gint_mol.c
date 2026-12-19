/*
 * ============================================================================
 * gint_mol.c  --  EMOL / libcint-compatible C11 adapter for libgint_c
 * ============================================================================
 * Matches molint_libcint.c and extsrc/dftxc/dft_xc_common.c conventions
 * in both Cartesian (GINT_CART) and Spherical (GINT_SPH) modes.
 *
 * Lazily caches GintPair objects (Stage 1 of Sasaki's GINT) per shell pair
 * so 2E quartets reuse overlap charge distributions without recomputation.
 * ============================================================================
 */
#include "gint_mol.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static GintContext *g_ctx          = NULL;
static GintMol     *g_mol          = NULL;
static GintPair   **g_pairs_2e     = NULL;  /* [nshell * nshell], lazy cache */
static GintMcpMol  *g_mcp_mol      = NULL;
static int          g_angular_type = GINT_CART;

static void ensure_ctx(int max_l) {
    if (max_l < 4) max_l = 4;
    if (!g_ctx || g_ctx->max_l < max_l) {
        gint_ctx_destroy(g_ctx);
        g_ctx = gint_ctx_create(max_l);
    }
}

static GintPair *get_cached_pair(int ish, int jsh) {
    int nsh = g_mol->nshell;
    int idx = ish * nsh + jsh;
    if (!g_pairs_2e[idx]) {
        g_pairs_2e[idx] = gint_pair_create(g_ctx, g_mol, ish, jsh, 0);
    }
    return g_pairs_2e[idx];
}

void gint_mol_init(
    int           numb_atom,
    int           numb_shell,
    int           numb_prim,
    const int    *shel_lqn,
    const int    *shel_tem,
    const int    *shel_atm,
    const int    *shel_add,
    const double *atom_charg,
    const double *atom_xyz,
    const double *prim_exp,
    const double *prim_coe,
    int           angular_type)
{
    (void)numb_prim;
    gint_mol_finalize();

    g_angular_type = angular_type;
    g_mol = gint_mol_create(numb_atom, atom_charg, atom_xyz, numb_shell);
    if (!g_mol) return;

    int max_l = 0;
    for (int ish = 0; ish < numb_shell; ish++) {
        if (shel_lqn[ish] > max_l) max_l = shel_lqn[ish];
    }
    ensure_ctx(max_l);

    for (int ish = 0; ish < numb_shell; ish++) {
        int l     = shel_lqn[ish];
        int nprim = shel_tem[ish];
        int iatom = shel_atm[ish];
        int poff  = shel_add[ish];

        double *c_rad = (double *)malloc((size_t)nprim * sizeof(double));
        double ang_factor = sqrt((2.0 * (double)l + 1.0) / (4.0 * M_PI));

        /* Convert emol prim_coe -> radial-normalized coefficient (same as molint_libcint.c) */
        for (int ip = 0; ip < nprim; ip++) {
            c_rad[ip] = prim_coe[poff + ip] / ang_factor;
        }

        /* Radial contraction renormalization: int_0^inf R(r)^2 r^2 dr = 1 */
        double n1 = (double)l + 1.5;
        double gn = tgamma(n1);
        double ovlp = 0.0;
        for (int i = 0; i < nprim; i++) {
            for (int j = 0; j < nprim; j++) {
                double gi = gn / (2.0 * pow(prim_exp[poff + i] + prim_exp[poff + j], n1));
                ovlp += c_rad[i] * c_rad[j] * gi;
            }
        }
        if (ovlp > 0.0) {
            double renorm = 1.0 / sqrt(ovlp);
            for (int ip = 0; ip < nprim; ip++) c_rad[ip] *= renorm;
        }

        /* For Cartesian mode with l <= 1, libcint includes sqrt((2l+1)/(4*pi))
         * so that S(s,s) = S(px,px) = 1.0. For l >= 2 in Cartesian mode, libcint
         * uses pure radial normalization (bare monomials).
         * For Spherical mode, c2s matrix applies Y_{lm} (with sqrt((2l+1)/(4pi)))
         * to radial-normalized bare monomials for ALL l >= 0. */
        if (angular_type == GINT_CART && l <= 1) {
            for (int ip = 0; ip < nprim; ip++) c_rad[ip] *= ang_factor;
        }

        gint_mol_set_shell(g_mol, ish, iatom, l, nprim, &prim_exp[poff], c_rad);
        free(c_rad);
    }

    if (numb_shell > 0) {
        g_pairs_2e = (GintPair **)calloc((size_t)numb_shell * (size_t)numb_shell, sizeof(GintPair *));
    }
}

void gint_mol_finalize(void) {
    if (g_pairs_2e && g_mol) {
        int n2 = g_mol->nshell * g_mol->nshell;
        for (int i = 0; i < n2; i++) {
            gint_pair_destroy(g_pairs_2e[i]);
        }
        free(g_pairs_2e);
        g_pairs_2e = NULL;
    }
    if (g_mcp_mol) {
        free((void *)g_mcp_mol->atom_mcp);
        free(g_mcp_mol);
        g_mcp_mol = NULL;
    }
    gint_mol_destroy(g_mol);
    g_mol = NULL;
    /* Keep g_ctx alive across re-initializations to avoid rebuilding Boys table */
}

int gint_mol_shell_comp(int ish) {
    int l = g_mol->shells[ish].l;
    return (g_angular_type == GINT_SPH) ? gint_nsph(l) : gint_ncart(l);
}

int gint_mol_shell_lqn(int ish) {
    return g_mol->shells[ish].l;
}

int gint_mol_natm(void) {
    return g_mol ? g_mol->natm : 0;
}

/* ============================================================================
 * 1E integrals
 * ============================================================================ */
void gint_mol_1e_stv(double *sbuf, double *tbuf, double *vbuf,
                     int ish, int jsh) {
    int li = g_mol->shells[ish].l;
    int lj = g_mol->shells[jsh].l;
    int nci = gint_ncart(li), ncj = gint_ncart(lj);
    int ntot = nci * ncj;

    int extra_la = tbuf ? 2 : 0;
    GintPair *pair = gint_pair_create(g_ctx, g_mol, ish, jsh, extra_la);
    if (!pair) return;

    if (g_angular_type == GINT_CART) {
        if (sbuf || tbuf) gint_1e_ovl_kin(g_ctx, pair, sbuf, tbuf);
        if (vbuf)         gint_1e_nuc(g_ctx, g_mol, pair, vbuf);
    } else {
        double *sc = sbuf ? (double *)malloc((size_t)ntot * sizeof(double)) : NULL;
        double *tc = tbuf ? (double *)malloc((size_t)ntot * sizeof(double)) : NULL;
        double *vc = vbuf ? (double *)malloc((size_t)ntot * sizeof(double)) : NULL;

        if (sc || tc) gint_1e_ovl_kin(g_ctx, pair, sc, tc);
        if (vc)       gint_1e_nuc(g_ctx, g_mol, pair, vc);

        const GintAngTransform *Ti = gint_get_c2s(g_ctx, li, GINT_SPH_LIBCINT);
        const GintAngTransform *Tj = gint_get_c2s(g_ctx, lj, GINT_SPH_LIBCINT);
        if (sc) gint_ang_transform_1e(Ti, Tj, sc, sbuf);
        if (tc) gint_ang_transform_1e(Ti, Tj, tc, tbuf);
        if (vc) gint_ang_transform_1e(Ti, Tj, vc, vbuf);

        free(vc);
        free(tc);
        free(sc);
    }

    gint_pair_destroy(pair);
}

void gint_mol_1e_vnuc_raw(double *buf, int ish, int jsh) {
    int li = g_mol->shells[ish].l;
    int lj = g_mol->shells[jsh].l;
    GintPair *pair = get_cached_pair(ish, jsh);
    if (!pair) return;

    if (g_angular_type == GINT_CART) {
        gint_1e_nuc_raw(g_ctx, g_mol, pair, buf);
    } else {
        int nci = gint_ncart(li), ncj = gint_ncart(lj);
        int nsi = gint_nsph(li),  nsj = gint_nsph(lj);
        int natm = g_mol->natm;
        double *vc = (double *)malloc((size_t)natm * (size_t)nci * (size_t)ncj * sizeof(double));
        gint_1e_nuc_raw(g_ctx, g_mol, pair, vc);

        const GintAngTransform *Ti = gint_get_c2s(g_ctx, li, GINT_SPH_LIBCINT);
        const GintAngTransform *Tj = gint_get_c2s(g_ctx, lj, GINT_SPH_LIBCINT);
        for (int k = 0; k < natm; k++) {
            gint_ang_transform_1e(Ti, Tj,
                                  vc  + (size_t)k * (size_t)(nci * ncj),
                                  buf + (size_t)k * (size_t)(nsi * nsj));
        }
        free(vc);
    }
}

void gint_mol_1e_dipole(double *buf, const double origin[3], int ish, int jsh) {
    int li = g_mol->shells[ish].l;
    int lj = g_mol->shells[jsh].l;
    GintPair *pair = get_cached_pair(ish, jsh);
    if (!pair) return;

    if (g_angular_type == GINT_CART) {
        gint_1e_moments(pair, origin, buf, NULL);
    } else {
        int nci = gint_ncart(li), ncj = gint_ncart(lj);
        int nsi = gint_nsph(li),  nsj = gint_nsph(lj);
        double *dc = (double *)malloc(3u * (size_t)nci * (size_t)ncj * sizeof(double));
        gint_1e_moments(pair, origin, dc, NULL);

        const GintAngTransform *Ti = gint_get_c2s(g_ctx, li, GINT_SPH_LIBCINT);
        const GintAngTransform *Tj = gint_get_c2s(g_ctx, lj, GINT_SPH_LIBCINT);
        for (int c = 0; c < 3; c++) {
            gint_ang_transform_1e(Ti, Tj,
                                  dc  + (size_t)c * (size_t)(nci * ncj),
                                  buf + (size_t)c * (size_t)(nsi * nsj));
        }
        free(dc);
    }
}

/* ============================================================================
 * 2E integrals
 * ============================================================================ */
void gint_mol_2e(double *buf, int ish, int jsh, int ksh, int lsh) {
    GintPair *pab = get_cached_pair(ish, jsh);
    GintPair *pcd = get_cached_pair(ksh, lsh);
    if (!pab || !pcd) return;

    if (g_angular_type == GINT_CART) {
        gint_2e_pair_quartet(g_ctx, pab, pcd, GINT_2E_COULOMB, buf);
    } else {
        int la = g_mol->shells[ish].l, lb = g_mol->shells[jsh].l;
        int lc = g_mol->shells[ksh].l, ld = g_mol->shells[lsh].l;
        size_t ncart_tot = (size_t)gint_ncart(la) * (size_t)gint_ncart(lb)
                         * (size_t)gint_ncart(lc) * (size_t)gint_ncart(ld);
        double *cbuf = (double *)malloc(ncart_tot * sizeof(double));
        gint_2e_pair_quartet(g_ctx, pab, pcd, GINT_2E_COULOMB, cbuf);

        gint_ang_transform_2e(
            gint_get_c2s(g_ctx, la, GINT_SPH_LIBCINT),
            gint_get_c2s(g_ctx, lb, GINT_SPH_LIBCINT),
            gint_get_c2s(g_ctx, lc, GINT_SPH_LIBCINT),
            gint_get_c2s(g_ctx, ld, GINT_SPH_LIBCINT),
            cbuf, buf);
        free(cbuf);
    }
}

void gint_mol_2e_transpose(double *buf, int nca, int ncb, int ncc, int ncd) {
    size_t ntot = (size_t)nca * (size_t)ncb * (size_t)ncc * (size_t)ncd;
    double *tmp = (double *)malloc(ntot * sizeof(double));
    if (!tmp) return;
    memcpy(tmp, buf, ntot * sizeof(double));

    for (int ip = 0; ip < nca; ip++)
    for (int jp = 0; jp < ncb; jp++)
    for (int kp = 0; kp < ncc; kp++)
    for (int lp = 0; lp < ncd; lp++) {
        size_t gint_idx = (((size_t)lp * (size_t)ncc + (size_t)kp) * (size_t)ncb + (size_t)jp) * (size_t)nca + (size_t)ip;
        size_t em_idx   = (((size_t)ip * (size_t)ncb + (size_t)jp) * (size_t)ncc + (size_t)kp) * (size_t)ncd + (size_t)lp;
        buf[em_idx] = tmp[gint_idx];
    }
    free(tmp);
}

/* ============================================================================
 * MCP adapter
 * ============================================================================ */
void gint_mol_set_mcp(const GintMcpAtomDef *const *atom_mcp) {
    if (!g_mol) return;
    if (g_mcp_mol) {
        free((void *)g_mcp_mol->atom_mcp);
        free(g_mcp_mol);
        g_mcp_mol = NULL;
    }
    if (!atom_mcp) return;

    g_mcp_mol = (GintMcpMol *)calloc(1, sizeof(GintMcpMol));
    g_mcp_mol->natm = g_mol->natm;
    g_mcp_mol->atom_mcp = (const GintMcpAtomDef **)malloc((size_t)g_mol->natm * sizeof(GintMcpAtomDef *));
    int max_l = g_mol->max_l;
    for (int i = 0; i < g_mol->natm; i++) {
        g_mcp_mol->atom_mcp[i] = atom_mcp[i];
        if (atom_mcp[i]) {
            for (int c = 0; c < atom_mcp[i]->n_core; c++) {
                if (atom_mcp[i]->core_orbs[c].l > max_l) {
                    max_l = atom_mcp[i]->core_orbs[c].l;
                }
            }
        }
    }
    ensure_ctx(max_l);
}

void gint_mol_1e_mcp(double *vbuf, int ish, int jsh) {
    int li = g_mol->shells[ish].l;
    int lj = g_mol->shells[jsh].l;
    if (g_angular_type == GINT_CART) {
        gint_mcp_1e_total(g_ctx, g_mol, g_mcp_mol, ish, jsh, vbuf);
    } else {
        int ntot = gint_ncart(li) * gint_ncart(lj);
        double *vc = (double *)malloc((size_t)ntot * sizeof(double));
        gint_mcp_1e_total(g_ctx, g_mol, g_mcp_mol, ish, jsh, vc);
        gint_ang_transform_1e(
            gint_get_c2s(g_ctx, li, GINT_SPH_LIBCINT),
            gint_get_c2s(g_ctx, lj, GINT_SPH_LIBCINT),
            vc, vbuf);
        free(vc);
    }
}
