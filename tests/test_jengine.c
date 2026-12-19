/*
 * ============================================================================
 * test_jengine.c  --  Accuracy & Benchmark Suite for Pure-Sasaki 1D GINTA J-Engine
 * ============================================================================
 * Verifies:
 *   1. Machine-precision agreement (< 1e-13) between `gint_mol_jengine`
 *      (pure-Sasaki 1D GINTA axis-separated sum-factorization + Schwarz screening,
 *       no 3D MD R_{TUV} table) and the exact 4-index ERI Coulomb contraction
 *      J_pq = sum_{rs} (pq|rs) D_rs across:
 *        - Asymmetric 3D s/p/d/f molecule (Cartesian & real spherical)
 *        - High-angular-momentum s/p/d/f/g test system (spherical)
 *        - Linear z-axis molecule (testing s_x = s_y = 0 parity fast path)
 *   2. Wall-clock speedup benchmark comparing 4-index Coulomb build vs.
 *      pure-Sasaki 1D GINTA J-engine across representative molecules.
 * ============================================================================
 */
#include "gint.h"
#include "gint_basis.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int g_fail = 0;

static double now_sec(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* Reference exact 4-index Coulomb matrix J_pq = sum_{rs} (pq|rs) D_rs */
static void build_j_ref_4idx(const GintContext *ctx, const GintMol *mol,
                             int sph, const double *D_ao, double *J_ao) {
    int nsh = mol->nshell;
    int *off = (int *)malloc((size_t)(nsh + 1) * sizeof(int));
    int nao = 0, max_nc = 1, max_d = 1;
    for (int i = 0; i < nsh; i++) {
        int l = mol->shells[i].l;
        int nc = gint_ncart(l);
        int d  = sph ? gint_nsph(l) : nc;
        if (nc > max_nc) max_nc = nc;
        if (d > max_d)   max_d  = d;
        off[i] = nao;
        nao += d;
    }
    off[nsh] = nao;
    memset(J_ao, 0, (size_t)nao * (size_t)nao * sizeof(double));

    int np = nsh * (nsh + 1) / 2;
    GintPair **pairs = (GintPair **)calloc((size_t)np, sizeof(GintPair *));
    for (int a = 0; a < nsh; a++)
        for (int b = 0; b <= a; b++)
            pairs[a * (a + 1) / 2 + b] = gint_pair_create(ctx, mol, a, b, 0);

    double *cbuf = (double *)malloc((size_t)max_nc * max_nc * max_nc * max_nc * sizeof(double));
    double *sbuf = (double *)malloc((size_t)max_d  * max_d  * max_d  * max_d  * sizeof(double));

    for (int a = 0; a < nsh; a++) {
        int la = mol->shells[a].l, da = sph ? gint_nsph(la) : gint_ncart(la);
        const GintAngTransform *ca = sph ? gint_get_c2s(ctx, la, GINT_SPH_STD_M) : NULL;
        for (int b = 0; b <= a; b++) {
            int lb = mol->shells[b].l, db = sph ? gint_nsph(lb) : gint_ncart(lb);
            const GintAngTransform *cb = sph ? gint_get_c2s(ctx, lb, GINT_SPH_STD_M) : NULL;
            int ab = a * (a + 1) / 2 + b;
            double wab = (a == b) ? 1.0 : 2.0;

            for (int c = 0; c <= a; c++) {
                int lc = mol->shells[c].l, dc = sph ? gint_nsph(lc) : gint_ncart(lc);
                const GintAngTransform *cc = sph ? gint_get_c2s(ctx, lc, GINT_SPH_STD_M) : NULL;
                int dmax = (c == a) ? b : c;
                for (int d = 0; d <= dmax; d++) {
                    int ld = mol->shells[d].l, dd = sph ? gint_nsph(ld) : gint_ncart(ld);
                    const GintAngTransform *cd_t = sph ? gint_get_c2s(ctx, ld, GINT_SPH_STD_M) : NULL;
                    int cd = c * (c + 1) / 2 + d;
                    double wcd = (c == d) ? 1.0 : 2.0;

                    gint_2e_pair_quartet(ctx, pairs[ab], pairs[cd], GINT_2E_COULOMB, cbuf);
                    const double *eri = cbuf;
                    if (sph) {
                        gint_ang_transform_2e(ca, cb, cc, cd_t, cbuf, sbuf);
                        eri = sbuf;
                    }

                    /* Accumulate J_ab += sum_{c,d} (ab|cd) D_cd */
                    for (int l = 0; l < dd; l++) {
                        for (int k = 0; k < dc; k++) {
                            double dcd = wcd * D_ao[(off[c] + k) * nao + (off[d] + l)];
                            for (int j = 0; j < db; j++) {
                                for (int i = 0; i < da; i++) {
                                    size_t idx = (((size_t)l * dc + k) * db + j) * da + i;
                                    double v = eri[idx];
                                    int ia = off[a] + i, ib = off[b] + j;
                                    J_ao[ia * nao + ib] += v * dcd;
                                    if (ab != cd) {
                                        int ic = off[c] + k, id = off[d] + l;
                                        double dab = wab * D_ao[ia * nao + ib];
                                        J_ao[ic * nao + id] += v * dab;
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /* Symmetrize lower/upper triangles (a >= b blocks filled) */
    for (int a = 0; a < nsh; a++) {
        int da = sph ? gint_nsph(mol->shells[a].l) : gint_ncart(mol->shells[a].l);
        for (int b = 0; b < a; b++) {
            int db = sph ? gint_nsph(mol->shells[b].l) : gint_ncart(mol->shells[b].l);
            for (int i = 0; i < da; i++)
                for (int j = 0; j < db; j++)
                    J_ao[(off[b] + j) * nao + (off[a] + i)] = J_ao[(off[a] + i) * nao + (off[b] + j)];
        }
    }

    free(sbuf); free(cbuf);
    for (int i = 0; i < np; i++) gint_pair_destroy(pairs[i]);
    free(pairs);
    free(off);
}

/* Fill deterministic symmetric density matrix D_ao */
static void make_sym_density(int nao, double *D) {
    for (int i = 0; i < nao; i++) {
        for (int j = 0; j <= i; j++) {
            double v = 0.25 * cos(0.7 * (double)(i + 1) + 1.3 * (double)(j + 1))
                     + ((i == j) ? 0.8 : 0.0);
            D[i * nao + j] = v;
            D[j * nao + i] = v;
        }
    }
}

static void run_check(const char *label, const GintContext *ctx, const GintMol *mol,
                      int sph, double tol, int do_bench) {
    int nao = 0;
    for (int i = 0; i < mol->nshell; i++)
        nao += sph ? gint_nsph(mol->shells[i].l) : gint_ncart(mol->shells[i].l);

    double *D    = (double *)malloc((size_t)nao * nao * sizeof(double));
    double *Jref = (double *)malloc((size_t)nao * nao * sizeof(double));
    double *Jeng = (double *)malloc((size_t)nao * nao * sizeof(double));
    make_sym_density(nao, D);

    double t0 = now_sec();
    build_j_ref_4idx(ctx, mol, sph, D, Jref);
    double t_ref = now_sec() - t0;

    double t1 = now_sec();
    gint_mol_jengine(ctx, mol, sph, 1e-16, D, Jeng);
    double t_eng = now_sec() - t1;

    double max_err = 0.0, max_ref = 0.0;
    for (int i = 0; i < nao * nao; i++) {
        double e = fabs(Jeng[i] - Jref[i]);
        if (e > max_err) max_err = e;
        double r = fabs(Jref[i]);
        if (r > max_ref) max_ref = r;
    }
    double rel_err = (max_ref > 0.0) ? (max_err / max_ref) : max_err;
    int ok = isfinite(max_err) && (rel_err <= tol);
    if (!ok) g_fail++;

    if (do_bench) {
        printf("  [%s] %-36s nao=%3d  max_err=%.2e  rel=%.2e  ref=%.1fms  jeng=%.1fms  speedup=%.2fx\n",
               ok ? "PASS" : "FAIL", label, nao, max_err, rel_err,
               t_ref * 1e3, t_eng * 1e3, (t_eng > 0.0) ? (t_ref / t_eng) : 0.0);
    } else {
        printf("  [%s] %-36s nao=%3d  max_err=%.2e  rel=%.2e\n",
               ok ? "PASS" : "FAIL", label, nao, max_err, rel_err);
    }

    free(Jeng); free(Jref); free(D);
}

int main(void) {
    printf("=== Pure-Sasaki 1D GINTA J-Engine Verification & Benchmark ===\n");
    GintContext *ctx = gint_ctx_create(5);

    /* 1. Asymmetric 3D molecule with s, p, d, f shells (Cart & Sph) */
    {
        double z[3] = { 8.0, 6.0, 1.0 };
        double xyz[9] = { 0.11, -0.23,  0.07,
                          1.52,  0.84, -0.61,
                         -0.95,  1.21,  1.05 };
        GintMol *mol = gint_mol_create(3, z, xyz, 6);

        double es[3] = { 12.4, 2.31, 0.45 }, cs[3] = { 0.25, 0.55, 0.35 };
        double ep[2] = {  3.1, 0.62 },       cp[2] = { 0.40, 0.70 };
        double ed[2] = {  1.8, 0.41 },       cd[2] = { 0.50, 0.60 };
        double ef[1] = {  0.95 },            cf[1] = { 1.00 };
        gint_mol_set_shell_raw(mol, 0, 0, 0, 3, es, cs, true);
        gint_mol_set_shell_raw(mol, 1, 0, 1, 2, ep, cp, true);
        gint_mol_set_shell_raw(mol, 2, 0, 2, 2, ed, cd, true);
        gint_mol_set_shell_raw(mol, 3, 1, 1, 2, ep, cp, true);
        gint_mol_set_shell_raw(mol, 4, 1, 3, 1, ef, cf, true);
        gint_mol_set_shell_raw(mol, 5, 2, 0, 3, es, cs, true);

        run_check("3D asym s/p/d/f (Cartesian)", ctx, mol, 0, 1e-13, 1);
        run_check("3D asym s/p/d/f (Spherical)", ctx, mol, 1, 1e-13, 1);
        gint_mol_destroy(mol);
    }

    /* 2. High-L (d, f, g) 3D test */
    {
        double z[2] = { 10.0, 10.0 };
        double xyz[6] = { 0.0,  0.0,  0.0,
                          1.3, -0.7,  0.9 };
        GintMol *mol = gint_mol_create(2, z, xyz, 3);
        double ed[2] = { 2.2, 0.55 }, cd[2] = { 0.45, 0.65 };
        double ef[1] = { 1.1 },       cf[1] = { 1.0 };
        double eg[1] = { 0.85 },      cg[1] = { 1.0 };
        gint_mol_set_shell_raw(mol, 0, 0, 2, 2, ed, cd, true);
        gint_mol_set_shell_raw(mol, 1, 0, 4, 1, eg, cg, true);
        gint_mol_set_shell_raw(mol, 2, 1, 3, 1, ef, cf, true);

        run_check("High-L (d,f,g) 3D (Spherical)", ctx, mol, 1, 1e-13, 1);
        gint_mol_destroy(mol);
    }

    /* 3. Linear z-axis molecule (tests s_x = s_y = 0 parity fast path) */
    {
        double z[3] = { 6.0, 8.0, 6.0 };
        double xyz[9] = { 0.0, 0.0, -2.1,
                          0.0, 0.0,  0.0,
                          0.0, 0.0,  2.1 };
        GintMol *mol = gint_mol_create(3, z, xyz, 6);
        double es[3] = { 10.0, 2.0, 0.4 }, cs[3] = { 0.2, 0.5, 0.4 };
        double ep[2] = {  2.5, 0.5 },      cp[2] = { 0.4, 0.7 };
        double ed[1] = {  0.9 },           cd[1] = { 1.0 };
        gint_mol_set_shell_raw(mol, 0, 0, 0, 3, es, cs, true);
        gint_mol_set_shell_raw(mol, 1, 0, 1, 2, ep, cp, true);
        gint_mol_set_shell_raw(mol, 2, 1, 2, 1, ed, cd, true);
        gint_mol_set_shell_raw(mol, 3, 1, 1, 2, ep, cp, true);
        gint_mol_set_shell_raw(mol, 4, 2, 0, 3, es, cs, true);
        gint_mol_set_shell_raw(mol, 5, 2, 2, 1, ed, cd, true);

        run_check("Linear z-axis s/p/d (Spherical)", ctx, mol, 1, 1e-13, 1);
        gint_mol_destroy(mol);
    }

    /* 4. Medium 3D cluster benchmark (6 atoms, 18 shells: s,p,d, 54 sph AOs) */
    {
        const int natm = 6;
        double z[6], xyz[18];
        for (int a = 0; a < natm; a++) {
            double ang = 2.0 * 3.14159265358979323846 * (double)a / (double)natm;
            z[a] = 6.0;
            xyz[3 * a + 0] = 3.2 * cos(ang);
            xyz[3 * a + 1] = 3.2 * sin(ang);
            xyz[3 * a + 2] = (a & 1) ? 0.8 : -0.8;
        }
        GintMol *mol = gint_mol_create(natm, z, xyz, natm * 3);
        double es[3] = { 14.0, 2.5, 0.45 }, cs[3] = { 0.22, 0.52, 0.38 };
        double ep[2] = {  3.2, 0.65 },      cp[2] = { 0.42, 0.68 };
        double ed[2] = {  1.6, 0.38 },      cd[2] = { 0.50, 0.60 };
        for (int a = 0; a < natm; a++) {
            gint_mol_set_shell_raw(mol, 3 * a + 0, a, 0, 3, es, cs, true);
            gint_mol_set_shell_raw(mol, 3 * a + 1, a, 1, 2, ep, cp, true);
            gint_mol_set_shell_raw(mol, 3 * a + 2, a, 2, 2, ed, cd, true);
        }
        run_check("6-atom 3D ring s/p/d (54 sph AO)", ctx, mol, 1, 1e-13, 1);
        gint_mol_destroy(mol);
    }

    gint_ctx_destroy(ctx);
    if (g_fail == 0) {
        printf("  [PASS] All Pure-Sasaki 1D GINTA J-Engine checks passed!\n");
        return 0;
    }
    fprintf(stderr, "  [FAIL] %d check(s) failed\n", g_fail);
    return 1;
}
