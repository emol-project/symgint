/*
 * ============================================================================
 * gint_sym_backend.c  --  Default Sasaki GINT backend for the symmetry layer
 * ============================================================================
 * Implements GintSymBackend using SymGINT's Layer 1/2 Sasaki kernels
 * (gint_1e.c, gint_2e.c, gint_mcp.c, gint_pair.c, gint_c2s.c).
 *
 * Alternative integral engines (e.g., Obara-Saika, Dupuis-Rys-King / Rys
 * quadrature, Head-Gordon-Pople, or libcint) can be plugged into GintSymSpace
 * via gint_sym_space_create_with_backend() without modifying any symmetry
 * code in gint_sym_orb.c, gint_sym_int.c, or gint_sym_jk.c.
 * ============================================================================
 */
#include "gint_sym.h"
#include <stdlib.h>

typedef struct {
    int        n_bsh;
    GintPair **pairs; /* [n_bsh * n_bsh] prebuilt P >= Q shell-pair cache */
    double    *cbuf;  /* reusable Cartesian quartet scratch buffer */
} SasakiSweep2e;

static void sasaki_eval_1e_sph(void *userdata, const GintContext *ctx,
                               const GintMol *mol, const GintSymSpace *sp,
                               const GintMcpMol *mcp_mol, int P, int Q,
                               double *S_blk, double *T_blk, double *V_blk) {
    (void)userdata;
    int lP = sp->bsh_l[P], ncP = gint_ncart(lP);
    int lQ = sp->bsh_l[Q], ncQ = gint_ncart(lQ);
    size_t ncc = (size_t)ncP * (size_t)ncQ;

    double sc_s[256], tc_s[256], vc_s[256];
    double *sc = NULL, *tc = NULL, *vc = NULL;
    if (S_blk) sc = (ncc <= 256) ? sc_s : (double *)malloc(ncc * sizeof(double));
    if (T_blk) tc = (ncc <= 256) ? tc_s : (double *)malloc(ncc * sizeof(double));
    if (V_blk) vc = (ncc <= 256) ? vc_s : (double *)malloc(ncc * sizeof(double));

    int extra_la = T_blk ? 2 : 0;
    GintPair *pr = gint_pair_create(ctx, mol, P, Q, extra_la);
    if (pr) {
        if (sc || tc) {
            if (tc) gint_1e_ovl_kin(ctx, pr, sc, tc);
            else    gint_1e_ovl(ctx, pr, sc);
        }
        if (vc) {
            if (mcp_mol) gint_mcp_1e_total(ctx, mol, mcp_mol, P, Q, vc);
            else         gint_1e_nuc(ctx, mol, pr, vc);
        }
        gint_pair_destroy(pr);
    }

    const GintAngTransform *TP = &sp->c2s_lf[lP];
    const GintAngTransform *TQ = &sp->c2s_lf[lQ];
    if (S_blk) gint_ang_transform_1e(TP, TQ, sc, S_blk);
    if (T_blk) gint_ang_transform_1e(TP, TQ, tc, T_blk);
    if (V_blk) gint_ang_transform_1e(TP, TQ, vc, V_blk);

    if (vc && vc != vc_s) free(vc);
    if (tc && tc != tc_s) free(tc);
    if (sc && sc != sc_s) free(sc);
}

static void *sasaki_prepare_2e(void *userdata, const GintContext *ctx,
                               const GintMol *mol, const GintSymSpace *sp) {
    (void)userdata;
    int n_bsh = sp->n_bsh;
    SasakiSweep2e *sw = (SasakiSweep2e *)calloc(1, sizeof(SasakiSweep2e));
    if (!sw) return NULL;

    sw->n_bsh = n_bsh;
    sw->pairs = (GintPair **)calloc((size_t)n_bsh * (size_t)n_bsh, sizeof(GintPair *));
    int maxnc = 1;
    for (int P = 0; P < n_bsh; P++) {
        int nc = gint_ncart(sp->bsh_l[P]);
        if (nc > maxnc) maxnc = nc;
        for (int Q = 0; Q <= P; Q++) {
            sw->pairs[P * n_bsh + Q] = gint_pair_create(ctx, mol, P, Q, 0);
        }
    }
    size_t mc4 = (size_t)maxnc * (size_t)maxnc * (size_t)maxnc * (size_t)maxnc;
    sw->cbuf = (double *)malloc(mc4 * sizeof(double));
    return sw;
}

static void sasaki_finish_2e(void *userdata, void *sweep_ctx) {
    (void)userdata;
    SasakiSweep2e *sw = (SasakiSweep2e *)sweep_ctx;
    if (!sw) return;
    if (sw->pairs) {
        int total = sw->n_bsh * sw->n_bsh;
        for (int i = 0; i < total; i++) {
            if (sw->pairs[i]) gint_pair_destroy(sw->pairs[i]);
        }
        free(sw->pairs);
    }
    free(sw->cbuf);
    free(sw);
}

static void sasaki_eval_2e_sph(void *userdata, void *sweep_ctx,
                               const GintContext *ctx, const GintMol *mol,
                               const GintSymSpace *sp,
                               int P, int Q, int R, int S, double *sbuf) {
    (void)userdata;
    SasakiSweep2e *sw = (SasakiSweep2e *)sweep_ctx;
    int n_bsh = sp->n_bsh;

    if (sw && sw->pairs && sw->cbuf && P >= Q && R >= S) {
        gint_2e_pair_quartet(ctx, sw->pairs[P * n_bsh + Q],
                             sw->pairs[R * n_bsh + S], GINT_2E_COULOMB, sw->cbuf);
        gint_ang_transform_2e(&sp->c2s_lf[sp->bsh_l[P]], &sp->c2s_lf[sp->bsh_l[Q]],
                              &sp->c2s_lf[sp->bsh_l[R]], &sp->c2s_lf[sp->bsh_l[S]],
                              sw->cbuf, sbuf);
        return;
    }

    size_t ntot = (size_t)gint_ncart(sp->bsh_l[P]) * (size_t)gint_ncart(sp->bsh_l[Q])
                * (size_t)gint_ncart(sp->bsh_l[R]) * (size_t)gint_ncart(sp->bsh_l[S]);
    double *cbuf = (double *)malloc(ntot * sizeof(double));
    gint_2e_shell_quartet(ctx, mol, P, Q, R, S, GINT_2E_COULOMB, cbuf);
    gint_ang_transform_2e(&sp->c2s_lf[sp->bsh_l[P]], &sp->c2s_lf[sp->bsh_l[Q]],
                          &sp->c2s_lf[sp->bsh_l[R]], &sp->c2s_lf[sp->bsh_l[S]],
                          cbuf, sbuf);
    free(cbuf);
}

static const GintSymBackend g_sasaki_backend = {
    "sasaki-gint",
    NULL,
    sasaki_eval_1e_sph,
    sasaki_prepare_2e,
    sasaki_finish_2e,
    sasaki_eval_2e_sph
};

const GintSymBackend *gint_sym_backend_sasaki(void) {
    return &g_sasaki_backend;
}
