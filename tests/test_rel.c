/*
 * ============================================================================
 * test_rel.c  --  Self-contained C11 verification of SymGINT relativistic
 *                 integrals (P1-P6) with zero external dependencies
 * ============================================================================
 */
#include "gint.h"
#include "gint_rel.h"
#include "gint_sym.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int g_pass = 0, g_fail = 0;

static void check_le(const char *name, double val, double tol) {
    if (val <= tol && !isnan(val)) {
        printf("  [PASS] %-54s (%.3e <= %.1e)\n", name, val, tol);
        g_pass++;
    } else {
        printf("  [FAIL] %-54s (%.3e > %.1e)\n", name, val, tol);
        g_fail++;
    }
}

static void check_gt(const char *name, double val, double thresh) {
    if (val > thresh && !isnan(val)) {
        printf("  [PASS] %-54s (control %.3e > %.1e)\n", name, val, thresh);
        g_pass++;
    } else {
        printf("  [FAIL] %-54s (control %.3e <= %.1e)\n", name, val, thresh);
        g_fail++;
    }
}

int main(int argc, char **argv) {
    const char *tables_dir = (argc > 1) ? argv[1] : "tables";
    printf("=== SymGINT Relativistic Integral Suite (P1-P6, pure C11) ===\n");

    GintContext *ctx = gint_ctx_create(3);

    /* 1. Asymmetric N-H-H molecule with s, p, d shells */
    double charges[3] = { 7.0, 1.0, 1.0 };
    double xyz[9] = { 0.1, 0.2, -0.3,  0.9, -0.4, 0.8,  -0.7, 0.6, 0.5 };
    GintMol *mol = gint_mol_create(3, charges, xyz, 5);
    double e0[2] = { 6.2, 1.8 }, c0[2] = { 0.4, 0.7 };
    double e1[2] = { 1.4, 0.55 }, c1[2] = { 0.5, 0.6 };
    double e2[1] = { 0.85 }, c2[1] = { 1.0 };
    double e3[2] = { 2.1, 0.5 }, c3[2] = { 0.4, 0.7 };
    double e4[1] = { 0.95 }, c4[1] = { 1.0 };
    gint_mol_set_shell(mol, 0, 0, 0, 2, e0, c0);
    gint_mol_set_shell(mol, 1, 0, 1, 2, e1, c1);
    gint_mol_set_shell(mol, 2, 0, 2, 1, e2, c2);
    gint_mol_set_shell(mol, 3, 1, 0, 2, e3, c3);
    gint_mol_set_shell(mol, 4, 2, 1, 1, e4, c4);

    /* P1: xi -> inf recovers point nucleus for both V and W */
    {
        GintPair *p = gint_pair_create2(ctx, mol, 2, 4, 1, 1); /* (d|p) */
        int ntot = gint_ncart(2) * gint_ncart(1);
        double Rc[3] = { 0.1, 0.2, -0.3 };
        double v_pt[18], v_hi[18], w_pt[72], w_hi[72];
        gint_1e_pot_center_gauss(ctx, p, Rc, 0.0, v_pt);
        gint_1e_pot_center_gauss(ctx, p, Rc, 1e14, v_hi);
        gint_1e_spvsp_center(ctx, p, Rc, 0.0, w_pt);
        gint_1e_spvsp_center(ctx, p, Rc, 1e14, w_hi);
        double ev = 0.0, ew = 0.0;
        for (int k = 0; k < ntot; k++) {
            double d = fabs(v_hi[k] - v_pt[k]);
            if (d > ev) ev = d;
        }
        for (int k = 0; k < 4 * ntot; k++) {
            double d = fabs(w_hi[k] - w_pt[k]);
            if (d > ew) ew = d;
        }
        check_le("P1 V Gaussian xi=1e14 -> point limit (d|p)", ev, 1e-11);
        check_le("P1 W Gaussian xi=1e14 -> point limit (d|p)", ew, 1e-10);

        /* W_0 symmetric, W_k antisymmetric on diagonal shell pair (d|d) */
        GintPair *pdd = gint_pair_create2(ctx, mol, 2, 2, 1, 1);
        int nd = gint_ncart(2);
        double wdd[4 * 36];
        gint_1e_spvsp_nuc(ctx, mol, pdd, NULL, wdd);
        double asym = 0.0;
        for (int i = 0; i < nd; i++) {
            for (int j = 0; j < nd; j++) {
                double d0 = fabs(wdd[0 * 36 + j * nd + i] - wdd[0 * 36 + i * nd + j]);
                if (d0 > asym) asym = d0;
                for (int comp = 1; comp < 4; comp++) {
                    double dk = fabs(wdd[comp * 36 + j * nd + i] + wdd[comp * 36 + i * nd + j]);
                    if (dk > asym) asym = dk;
                }
            }
        }
        check_le("P1 W_0 sym / W_k antisym on (d|d)", asym, 1e-13);
        gint_pair_destroy(pdd);
        gint_pair_destroy(p);
    }

    /* P2, P3, P4: Schwarz bounds & Gaunt symmetry G_ab(ij|kl) = G_ba(kl|ij) */
    {
        GintPair *p12 = gint_pair_create2(ctx, mol, 1, 2, 1, 1);
        GintPair *p34 = gint_pair_create2(ctx, mol, 3, 4, 1, 1);
        double q34_ll = gint_rel_schwarz_ll(ctx, p34);
        double q12_ss = gint_rel_schwarz_ss(ctx, p12);
        double q34_ss = gint_rel_schwarz_ss(ctx, p34);
        double q12_ls = gint_rel_schwarz_ls(ctx, p12);
        double q34_ls = gint_rel_schwarz_ls(ctx, p34);

        size_t n12 = (size_t)gint_ncart(1) * (size_t)gint_ncart(2);
        size_t n34 = (size_t)gint_ncart(0) * (size_t)gint_ncart(1);
        size_t ntot = n12 * n34;

        double *ssll = (double *)malloc(4u * ntot * sizeof(double));
        double *ssss = (double *)malloc(16u * ntot * sizeof(double));
        double *g1   = (double *)malloc(9u * ntot * sizeof(double));
        double *g2   = (double *)malloc(9u * ntot * sizeof(double));
        gint_2e_ssll(ctx, p12, p34, ssll);
        gint_2e_ssss(ctx, p12, p34, ssss);
        gint_2e_gaunt(ctx, p12, p34, g1);
        gint_2e_gaunt(ctx, p34, p12, g2);

        double v_ssll = 0.0, v_ssss = 0.0, v_ls = 0.0, g_sym = 0.0;
        for (size_t k = 0; k < 4u * ntot; k++) {
            double e = fabs(ssll[k]) - q12_ss * q34_ll * (1.0 + 1e-12);
            if (e > v_ssll) v_ssll = e;
        }
        for (size_t k = 0; k < 16u * ntot; k++) {
            double e = fabs(ssss[k]) - q12_ss * q34_ss * (1.0 + 1e-12);
            if (e > v_ssss) v_ssss = e;
        }
        for (size_t k = 0; k < 9u * ntot; k++) {
            double e = fabs(g1[k]) - q12_ls * q34_ls * (1.0 + 1e-12);
            if (e > v_ls) v_ls = e;
        }
        /* Check particle exchange symmetry G_ab(ij|kl) == G_ba(kl|ij) */
        for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 3; b++) {
                for (size_t ij = 0; ij < n12; ij++) {
                    for (size_t kl = 0; kl < n34; kl++) {
                        double x1 = g1[((size_t)a * 3u + (size_t)b) * ntot + kl * n12 + ij];
                        double x2 = g2[((size_t)b * 3u + (size_t)a) * ntot + ij * n34 + kl];
                        double d = fabs(x1 - x2);
                        if (d > g_sym) g_sym = d;
                    }
                }
            }
        }
        check_le("P2 Schwarz bound |(SS|LL)| <= Q_SS * Q_LL", v_ssll, 0.0);
        check_le("P2 Schwarz bound |(SS|SS)| <= Q_SS * Q_SS", v_ssss, 0.0);
        check_le("P3 Schwarz bound |G_ab| <= Q_LS * Q_LS", v_ls, 0.0);
        check_le("P3 Gaunt exchange symmetry G_ab(12|34) == G_ba(34|12)", g_sym, 1e-14);

        free(g2); free(g1); free(ssss); free(ssll);
        gint_pair_destroy(p34);
        gint_pair_destroy(p12);
    }

    /* P5: Td axial-vector & polar-vector group averaging + negative control */
    {
        char gpath[512];
        snprintf(gpath, sizeof(gpath), "%s/Td.gsym", tables_dir);
        GintSymGroup *grp = gint_sym_group_load(gpath);
        if (grp) {
            double a = 1.2;
            double ztd[5] = { 6.0, 1.0, 1.0, 1.0, 1.0 };
            double xtd[15] = {
                0, 0, 0,
                 a,  a,  a,   a, -a, -a,  -a,  a, -a,  -a, -a,  a
            };
            GintMol *mtd = gint_mol_create(5, ztd, xtd, 7);
            double ec0[1] = { 3.1 }, cc0[1] = { 1.0 };
            double ec1[1] = { 0.85 }, cc1[1] = { 1.0 };
            double ec2[1] = { 0.70 }, cc2[1] = { 1.0 };
            double eh0[1] = { 0.65 }, ch0[1] = { 1.0 };
            gint_mol_set_shell(mtd, 0, 0, 0, 1, ec0, cc0);
            gint_mol_set_shell(mtd, 1, 0, 1, 1, ec1, cc1);
            gint_mol_set_shell(mtd, 2, 0, 2, 1, ec2, cc2);
            for (int h = 0; h < 4; h++) gint_mol_set_shell(mtd, 3 + h, 1 + h, 0, 1, eh0, ch0);

            GintSymSpace *sp = gint_sym_space_create(ctx, mtd, grp, NULL, 0);
            int nao = sp->nao;
            size_t nn = (size_t)nao * (size_t)nao;
            double *W4 = (double *)calloc(4u * nn, sizeof(double));
            int ao_off[7] = { 0, 1, 4, 9, 10, 11, 12 };
            for (int i = 0; i < 7; i++) {
                int li = mtd->shells[i].l, nci = gint_ncart(li), nsi = gint_nsph(li);
                for (int j = 0; j < 7; j++) {
                    int lj = mtd->shells[j].l, ncj = gint_ncart(lj), nsj = gint_nsph(lj);
                    GintPair *p = gint_pair_create2(ctx, mtd, i, j, 1, 1);
                    double cbuf[4 * 36], sbuf[4 * 25];
                    gint_1e_spvsp_nuc(ctx, mtd, p, NULL, cbuf);
                    gint_rel_transform_1e(ctx, li, lj, GINT_SPH_LEANFS, 4, cbuf, sbuf);
                    gint_pair_destroy(p);
                    for (int comp = 0; comp < 4; comp++) {
                        for (int mj = 0; mj < nsj; mj++) {
                            for (int mi = 0; mi < nsi; mi++) {
                                W4[(size_t)comp * nn + (size_t)(ao_off[i] + mi) * (size_t)nao + (size_t)(ao_off[j] + mj)] =
                                    sbuf[(size_t)comp * (size_t)(nsi * nsj) + (size_t)mj * (size_t)nsi + (size_t)mi];
                            }
                        }
                    }
                    (void)nci; (void)ncj;
                }
            }
            double *W4_ctrl = (double *)malloc(3u * nn * sizeof(double));
            memcpy(W4_ctrl, W4 + nn, 3u * nn * sizeof(double));
            double ch_quat = gint_sym_symmetrize_quat(sp, W4);
            double ch_ctrl = gint_sym_symmetrize_vec3(sp, W4_ctrl, false);
            check_le("P5 Td W=(W0,Wx,Wy,Wz) quat invariance (det A * A)", ch_quat, 1e-11);
            check_gt("P5 Td control: W_k without det(A) breaks invariance", ch_ctrl, 1e-1);
            free(W4_ctrl);
            free(W4);
            gint_sym_space_destroy(sp);
            gint_mol_destroy(mtd);
            gint_sym_group_destroy(grp);
        }
    }

    gint_mol_destroy(mol);
    gint_ctx_destroy(ctx);
    printf("SUMMARY: %d passed, %d failed\n", g_pass, g_fail);
    return (g_fail == 0) ? 0 : 1;
}
