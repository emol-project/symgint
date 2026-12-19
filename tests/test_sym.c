/*
 * ============================================================================
 * test_sym.c  --  Comprehensive verification of libgint_c symmetry layer
 * ============================================================================
 * Covers all 5 validation stages against LeanFS SHELL_ENGINE.md (SE) and
 * gint_symmetry_kit/expected_output.txt:
 *   Stage 1a: Linear Cinfv (exact Part B molecule, 13 shells, 12575 X^kappa,
 *             1-component trick [SE 17.7], swap signs, sign-flip control)
 *   Stage 1b: Linear Dinfh (3-center symmetric molecule, {1,i} skeleton, MCP,
 *             rejection of 1-component mode & misaligned geometries)
 *   Stage 2:  All 35 .gsym point-group tables (load, CG unitarity/completeness,
 *             swap-sign identity)
 *   Stage 3/4: Td & Oh (exact Part C molecules, 269/490 representatives,
 *             exact h eigenvalues, exact sum [kappa] X^kappa(ab;ab),
 *             orientation & unweighted-skeleton controls, contracted l=3,
 *             MCP symmetry invariance, label-only MO transform [SE 16.5])
 *   Stage 5:  Skeleton J & K matrices + group averaging [SE 17.3] on Td & Oh
 *             (including no-symmetrize negative control)
 * ============================================================================
 */
#include "gint_sym.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int g_pass = 0;
static int g_fail = 0;

static void check_le(const char *msg, double val, double tol) {
    if (isfinite(val) && val <= tol) {
        printf("  [PASS] %-56s (%.3e <= %.1e)\n", msg, val, tol);
        g_pass++;
    } else {
        printf("  [FAIL] %-56s (%.3e >  %.1e)\n", msg, val, tol);
        g_fail++;
    }
}

static void check_gt(const char *msg, double val, double floor_v) {
    if (isfinite(val) && val > floor_v) {
        printf("  [PASS] %-56s (control %.3e > %.1e)\n", msg, val, floor_v);
        g_pass++;
    } else {
        printf("  [FAIL] %-56s (control %.3e <= %.1e)\n", msg, val, floor_v);
        g_fail++;
    }
}

static void check_bool(const char *msg, bool cond) {
    if (cond) {
        printf("  [PASS] %s\n", msg);
        g_pass++;
    } else {
        printf("  [FAIL] %s\n", msg);
        g_fail++;
    }
}

/* Compute max |A - B| over n elements */
static double max_diff(int n, const double *A, const double *B) {
    double m = 0.0;
    for (int i = 0; i < n; i++) {
        double d = fabs(A[i] - B[i]);
        if (d > m) m = d;
    }
    return m;
}

/* Compare two X2e tables over all valid (a,b,c,d,kappa) entries */
static double x2e_max_diff(const GintSymX2e *X1, const GintSymX2e *X2) {
    int n_sh = X1->n_sh;
    double m = 0.0;
    for (int a = 0; a < n_sh; a++) {
        for (int b = 0; b < n_sh; b++) {
            int ks[GINT_SYM_MAX_SLOTS];
            int nk = gint_sym_products(X1->grp, X1->sh_irrep[a], X1->sh_irrep[b],
                                       ks, GINT_SYM_MAX_SLOTS);
            for (int c = 0; c < n_sh; c++) {
                for (int d = 0; d < n_sh; d++) {
                    for (int s = 0; s < nk; s++) {
                        int k = ks[s];
                        double dval = fabs(gint_sym_x2e_get(X1, a, b, c, d, k) -
                                           gint_sym_x2e_get(X2, a, b, c, d, k));
                        if (dval > m) m = dval;
                    }
                }
            }
        }
    }
    return m;
}

/* Compute eigenvalues of reduced h_red for one irrep g (ascending), returns count */
static int irrep_h_eigs(const GintSymSpace *sp, const double *h_red, int g,
                        double *eigs_out) {
    int idx[64];
    int m = 0;
    for (int a = 0; a < sp->n_sh; a++) {
        if (sp->sh_irrep[a] == g) idx[m++] = a;
    }
    if (m == 0) return 0;
    double *sub = (double *)malloc((size_t)(m * m) * sizeof(double));
    double *V   = (double *)malloc((size_t)(m * m) * sizeof(double));
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            sub[i * m + j] = h_red[idx[i] * sp->n_sh + idx[j]];
    gint_sym_eigh(m, sub, eigs_out, V);
    free(V);
    free(sub);
    return m;
}

/* ============================================================================
 * Stage 1a: Linear Cinfv (exact Part B from check_gint_schur.py)
 * ============================================================================ */
static void test_stage1_cinfv(const GintContext *ctx) {
    printf("\n=== Stage 1a: Linear Cinfv (Part B reference) ===\n");
    double Z[3] = { 7.0, 1.0, 8.0 };
    double xyz[9] = { 0.0, 0.0, 0.0,  0.0, 0.0, 1.3,  0.0, 0.0, -2.1 };
    GintMol *mol = gint_mol_create(3, Z, xyz, 5);
    double e0[2] = { 1.1, 0.4 }, c0[2] = { 0.7, 0.5 };
    double e1[1] = { 0.9 },      c1[1] = { 1.0 };
    double e2[1] = { 0.8 },      c2[1] = { 1.0 };
    double e3[2] = { 0.6, 1.7 }, c3[2] = { 0.4, 0.8 };
    double e4[1] = { 1.3 },      c4[1] = { 1.0 };
    gint_mol_set_shell(mol, 0, 0, 1, 2, e0, c0);
    gint_mol_set_shell(mol, 1, 1, 2, 1, e1, c1);
    gint_mol_set_shell(mol, 2, 2, 3, 1, e2, c2);
    gint_mol_set_shell(mol, 3, 0, 2, 2, e3, c3);
    gint_mol_set_shell(mol, 4, 2, 0, 1, e4, c4);

    GintSymGroup *grp = gint_sym_group_linear(false);
    char err[256];
    GintSymSpace *sp = gint_sym_space_create(ctx, mol, grp, err, sizeof(err));
    check_bool("Cinfv space created", sp != NULL);
    check_bool("Cinfv 13 symmetry shells, 21 AOs", sp->n_sh == 13 && sp->nao == 21);
    check_le("Cinfv ortho/Schur S residual", sp->ortho_err, 1e-13);

    int nao = sp->nao, nsh = sp->n_sh;
    double *T = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *V = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *H = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *hr = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
    gint_sym_1e_ao(ctx, mol, sp, NULL, false, NULL, T, V);
    for (int i = 0; i < nao * nao; i++) H[i] = T[i] + V[i];
    double r1 = gint_sym_1e_reduce(sp, H, hr);
    check_le("Cinfv h residual", r1, 1e-12);

    GintSym2eStats st_auto, st_one;
    GintSymX2e *X_auto = gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_AUTO, &st_auto);
    GintSymX2e *X_one  = gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_LINEAR_ONE_COMP, &st_one);
    check_bool("Cinfv X^kappa count == 12575", gint_sym_x2e_count(X_auto) == 12575);
    check_le("Cinfv 2e local residual", st_auto.res_local, 1e-12);
    double r2_full = gint_sym_2e_full_residual(ctx, mol, sp, X_auto);
    check_le("Cinfv 2e full reconstruction residual", r2_full, 1e-12);
    check_le("Cinfv 1-component [SE 17.7] vs AUTO", x2e_max_diff(X_auto, X_one), 1e-13);

    /* Exact numbers from expected_output.txt */
    int ir_sp  = gint_sym_find(grp, "Sigma+");
    int ir_pi  = gint_sym_find(grp, "Pi");
    int ir_phi = gint_sym_find(grp, "Phi");
    check_le("X^Pi(0:Sig+ 1:Pi 0:Sig+ 1:Pi) == expected",
             fabs(gint_sym_x2e_get(X_auto, 0, 1, 0, 1, ir_pi)  - 0.00982341660852048), 1e-13);
    check_le("X^Phi(1:Pi 4:Del 1:Pi 4:Del) == expected",
             fabs(gint_sym_x2e_get(X_auto, 1, 4, 1, 4, ir_phi) - 0.00175170639182082), 1e-13);
    check_le("X^Pi(1:Pi 4:Del 1:Pi 4:Del) == expected",
             fabs(gint_sym_x2e_get(X_auto, 1, 4, 1, 4, ir_pi)  - 0.00621812533299624), 1e-13);
    check_le("X^Sig+(3:Pi 3:Pi 3:Pi 3:Pi) == expected",
             fabs(gint_sym_x2e_get(X_auto, 3, 3, 3, 3, ir_sp)  - 0.062418272229685),   1e-13);

    /* Exchange sign identity: X^kappa(ba;cd) = s(ga,gb,kappa) X^kappa(ab;cd) [SE 5] */
    double swap_err = 0.0;
    for (int a = 0; a < nsh; a++) {
        for (int b = 0; b < nsh; b++) {
            int ks[GINT_SYM_MAX_SLOTS];
            int nk = gint_sym_products(grp, sp->sh_irrep[a], sp->sh_irrep[b], ks, GINT_SYM_MAX_SLOTS);
            for (int c = 0; c < nsh; c++) {
                for (int d = 0; d < nsh; d++) {
                    for (int s = 0; s < nk; s++) {
                        int k = ks[s];
                        int sgn = gint_sym_swap_sign(grp, sp->sh_irrep[a], sp->sh_irrep[b], k);
                        double x1 = gint_sym_x2e_get(X_auto, a, b, c, d, k);
                        double x2 = gint_sym_x2e_get(X_auto, b, a, c, d, k);
                        double e = fabs(x2 - (double)sgn * x1);
                        if (e > swap_err) swap_err = e;
                    }
                }
            }
        }
    }
    check_le("Cinfv swap-sign X^k(ba;cd) == s X^k(ab;cd)", swap_err, 1e-13);

    /* Negative control: flip sign of sin(2 phi) in shell 4 (Delta on basis shell 1, d) */
    {
        /* Evaluate quartet (1, 0, 1, 0) in LeanFS spherical order, extract (Pi, Delta, Pi, Delta) */
        int P = 0, Q = 1; /* shell 1 is Pi on bsh 0; shell 4 is Delta on bsh 1 */
        int ncP = gint_ncart(mol->shells[P].l), ncQ = gint_ncart(mol->shells[Q].l);
        int dP = sp->bsh_dim[P], dQ = sp->bsh_dim[Q];
        double *cbuf = (double *)malloc((size_t)(ncP * ncQ * ncP * ncQ) * sizeof(double));
        double *sbuf = (double *)malloc((size_t)(dP  * dQ  * dP  * dQ)  * sizeof(double));
        gint_2e_shell_quartet(ctx, mol, P, Q, P, Q, GINT_2E_COULOMB, cbuf);
        gint_ang_transform_2e(&sp->c2s_lf[mol->shells[P].l], &sp->c2s_lf[mol->shells[Q].l],
                              &sp->c2s_lf[mol->shells[P].l], &sp->c2s_lf[mol->shells[Q].l],
                              cbuf, sbuf);
        /* Pi is indices 1,2 on bsh 0 (p); Delta is indices 3,4 on bsh 1 (d) */
        double v_ok[16], v_bad[16], slots[GINT_SYM_MAX_SLOTS];
        for (int i = 0; i < 2; i++)
            for (int j = 0; j < 2; j++)
                for (int k = 0; k < 2; k++)
                    for (int l = 0; l < 2; l++) {
                        double val = sbuf[(1 + i) + dP * ((3 + j) + dQ * ((1 + k) + dP * (3 + l)))];
                        int idx = ((i * 2 + j) * 2 + k) * 2 + l;
                        v_ok[idx] = val;
                        /* Flip sign of j==1 or l==1 (sin 2phi) on just ONE index (j) to break symmetry */
                        double sgn = (j == 1 ? -1.0 : 1.0);
                        v_bad[idx] = sgn * val;
                    }
        int ir_del = gint_sym_find(grp, "Delta");
        double r_ok  = gint_sym_reduce_block(grp, ir_pi, ir_del, ir_pi, ir_del, v_ok, slots);
        double r_bad = gint_sym_reduce_block(grp, ir_pi, ir_del, ir_pi, ir_del, v_bad, slots);
        check_le("Cinfv (Pi Delta | Pi Delta) clean residual", r_ok, 1e-13);
        check_gt("Cinfv flipped sin(2 phi) breaks Schur form", r_bad, 1e-4);
        free(sbuf); free(cbuf);
    }

    gint_sym_x2e_destroy(X_one);
    gint_sym_x2e_destroy(X_auto);
    free(hr); free(H); free(V); free(T);
    gint_sym_space_destroy(sp);
    gint_sym_group_destroy(grp);
    gint_mol_destroy(mol);
}

/* ============================================================================
 * Stage 1b: Linear Dinfh (symmetric 3-center, {1,i} skeleton, MCP, guards)
 * ============================================================================ */
static void test_stage1b_dinfh(const GintContext *ctx) {
    printf("\n=== Stage 1b: Linear Dinfh ({1,i} skeleton + MCP + guards) ===\n");
    double Z[3]   = { 6.0, 8.0, 8.0 };
    double xyz[9] = { 0.0, 0.0, 0.0,   0.0, 0.0, 1.5,   0.0, 0.0, -1.5 };
    GintMol *mol = gint_mol_create(3, Z, xyz, 8);
    double e0[2] = { 1.4, 0.5 }, c0[2] = { 0.6, 0.5 };
    double e1[1] = { 0.9 },      c1[1] = { 1.0 };
    double e2[1] = { 0.7 },      c2[1] = { 1.0 };
    double e3[1] = { 1.2 },      c3[1] = { 1.0 };
    double e4[2] = { 1.1, 0.4 }, c4[2] = { 0.7, 0.4 };
    /* Center atom (0): s, p, d, f */
    gint_mol_set_shell(mol, 0, 0, 0, 2, e0, c0);
    gint_mol_set_shell(mol, 1, 0, 1, 1, e1, c1);
    gint_mol_set_shell(mol, 2, 0, 2, 1, e2, c2);
    gint_mol_set_shell(mol, 3, 0, 3, 1, e2, c2);
    /* Paired atoms (1, 2): s, p */
    gint_mol_set_shell(mol, 4, 1, 0, 1, e3, c3);
    gint_mol_set_shell(mol, 5, 2, 0, 1, e3, c3);
    gint_mol_set_shell(mol, 6, 1, 1, 2, e4, c4);
    gint_mol_set_shell(mol, 7, 2, 1, 2, e4, c4);

    GintSymGroup *grp = gint_sym_group_linear(true);
    char err[256];
    GintSymSpace *sp = gint_sym_space_create(ctx, mol, grp, err, sizeof(err));
    check_bool("Dinfh space created", sp != NULL);
    check_le("Dinfh comm_err_S", sp->comm_err_S, 1e-13);
    check_le("Dinfh inter_err",  sp->inter_err,  1e-13);
    check_le("Dinfh ortho/Schur S residual", sp->ortho_err, 1e-13);

    int nao = sp->nao, nsh = sp->n_sh;
    double *T_f = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *V_f = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *T_s = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *V_s = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *H   = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *hr  = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
    gint_sym_1e_ao(ctx, mol, sp, NULL, false, NULL, T_f, V_f);
    gint_sym_1e_ao(ctx, mol, sp, NULL, true,  NULL, T_s, V_s);
    check_le("Dinfh 1e skeleton T == full T", max_diff(nao * nao, T_s, T_f), 1e-13);
    check_le("Dinfh 1e skeleton V == full V", max_diff(nao * nao, V_s, V_f), 1e-13);
    for (int i = 0; i < nao * nao; i++) H[i] = T_s[i] + V_s[i];
    check_le("Dinfh h Schur residual", gint_sym_1e_reduce(sp, H, hr), 1e-12);

    /* MCP invariance on Dinfh */
    {
        static const GintMcpLocalTerm locC[2] = { { 0, 1.5, 2.2 }, { 1, -0.8, 1.1 } };
        static const double cexp[2] = { 8.5, 2.4 };
        static const double cco[2]  = { 0.65, 0.45 };
        static const GintMcpCoreOrb corC[1] = { { 0, 22.0, 2, cexp, cco } };
        static const GintMcpAtomDef mcpC = { "TEST-C", 6, 4.0, true, true, 2, locC, 1, corC };
        static const GintMcpLocalTerm locO[1] = { { 2, 0.9, 1.7 } };
        static const GintMcpAtomDef mcpO = { "TEST-O", 8, 6.0, true, true, 1, locO, 0, NULL };
        const GintMcpAtomDef *amcp[3] = { &mcpC, &mcpO, &mcpO };
        GintMcpMol mcp_mol = { 3, amcp };

        double *Vm_f = (double *)calloc((size_t)(nao * nao), sizeof(double));
        double *Vm_s = (double *)calloc((size_t)(nao * nao), sizeof(double));
        double *vmr  = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
        gint_sym_1e_ao(ctx, mol, sp, &mcp_mol, false, NULL, NULL, Vm_f);
        gint_sym_1e_ao(ctx, mol, sp, &mcp_mol, true,  NULL, NULL, Vm_s);
        check_le("Dinfh MCP skeleton == full", max_diff(nao * nao, Vm_s, Vm_f), 1e-13);
        check_le("Dinfh MCP Schur residual", gint_sym_1e_reduce(sp, Vm_s, vmr), 1e-12);
        free(vmr); free(Vm_s); free(Vm_f);
    }

    /* 2e: skeleton AUTO vs ALL_QUARTETS + rejection of ONE_COMP */
    GintSym2eStats st_auto, st_all;
    GintSymX2e *X_auto = gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_AUTO, &st_auto);
    GintSymX2e *X_all  = gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_ALL_QUARTETS, &st_all);
    GintSymX2e *X_bad  = gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_LINEAR_ONE_COMP, NULL);
    check_bool("Dinfh rejects GINT_SYM_2E_LINEAR_ONE_COMP", X_bad == NULL);
    check_bool("Dinfh skeleton reduces quartets",
               st_auto.n_quartets_eval < st_all.n_quartets_eval);
    check_le("Dinfh 2e skeleton vs ALL_QUARTETS", x2e_max_diff(X_auto, X_all), 1e-12);
    check_le("Dinfh 2e full reconstruction residual",
             gint_sym_2e_full_residual(ctx, mol, sp, X_auto), 1e-12);

    /* Guard: asymmetric z-coordinates rejected for Dinfh */
    {
        double xyz_bad[9] = { 0.0, 0.0, 0.0,  0.0, 0.0, 1.5,  0.0, 0.0, -1.6 };
        GintMol *mbad = gint_mol_create(3, Z, xyz_bad, 2);
        gint_mol_set_shell(mbad, 0, 1, 0, 1, e3, c3);
        gint_mol_set_shell(mbad, 1, 2, 0, 1, e3, c3);
        err[0] = '\0';
        GintSymSpace *sbad = gint_sym_space_create(ctx, mbad, grp, err, sizeof(err));
        check_bool("Dinfh rejects asymmetric z geometry with message",
                   sbad == NULL && err[0] != '\0');
        gint_mol_destroy(mbad);
    }

    gint_sym_x2e_destroy(X_all);
    gint_sym_x2e_destroy(X_auto);
    free(hr); free(H); free(V_s); free(T_s); free(V_f); free(T_f);
    gint_sym_space_destroy(sp);
    gint_sym_group_destroy(grp);
    gint_mol_destroy(mol);
}

/* ============================================================================
 * Stage 2: Load & verify all 35 .gsym point-group tables
 * ============================================================================ */
static void test_stage2_all_tables(const char *tdir) {
    printf("\n=== Stage 2: All 35 LeanFS-converted .gsym tables ===\n");
    static const char *GROUPS[35] = {
        "C1", "Cs", "Ci", "C2", "C2v", "C2h", "D2", "D2h",
        "C3v", "D3", "D3h", "D3d",
        "C4v", "D4", "D2d", "D4h", "D4d",
        "C5v", "D5", "D5h", "D5d",
        "C6v", "D6", "D6h", "D6d",
        "C7v", "D7", "D7h", "D7d",
        "C8v", "D8", "D8h",
        "O", "Oh", "Td"
    };
    int loaded = 0;
    double max_unit_err = 0.0;
    double max_swap_err = 0.0;
    bool dim_sum_ok = true;

    for (int gi = 0; gi < 35; gi++) {
        char path[512];
        snprintf(path, sizeof(path), "%s/%s.gsym", tdir, GROUPS[gi]);
        GintSymGroup *g = gint_sym_group_load(path);
        if (!g) {
            printf("  [FAIL] Could not load %s\n", path);
            g_fail++;
            continue;
        }
        loaded++;
        int nirr = gint_sym_nirr(g);
        for (int x = 0; x < nirr; x++) {
            int dx = gint_sym_dim(g, x);
            for (int y = 0; y < nirr; y++) {
                int dy = gint_sym_dim(g, y);
                int zs[GINT_SYM_MAX_SLOTS];
                int nz = gint_sym_products(g, x, y, zs, GINT_SYM_MAX_SLOTS);
                int dsum = 0;
                for (int iz = 0; iz < nz; iz++) {
                    int z = zs[iz], dz = gint_sym_dim(g, z);
                    dsum += dz;
                    double Bxy[27], Byx[27];
                    gint_sym_coupling(g, x, y, z, Bxy);
                    gint_sym_coupling(g, y, x, z, Byx);
                    int sgn = gint_sym_swap_sign(g, x, y, z);
                    /* Check column orthonormality: sum_{i,j} B[(i,j),q] B[(i,j),q'] = delta_{q,q'} */
                    for (int q = 0; q < dz; q++) {
                        for (int qp = 0; qp < dz; qp++) {
                            double u = 0.0;
                            for (int ij = 0; ij < dx * dy; ij++)
                                u += Bxy[ij * dz + q] * Bxy[ij * dz + qp];
                            double e = fabs(u - (q == qp ? 1.0 : 0.0));
                            if (e > max_unit_err) max_unit_err = e;
                        }
                    }
                    /* Check swap sign */
                    for (int i = 0; i < dx; i++)
                        for (int j = 0; j < dy; j++)
                            for (int q = 0; q < dz; q++) {
                                double e = fabs(Byx[(j * dx + i) * dz + q]
                                                - (double)sgn * Bxy[(i * dy + j) * dz + q]);
                                if (e > max_swap_err) max_swap_err = e;
                            }
                }
                if (dsum != dx * dy) dim_sum_ok = false;
            }
        }
        gint_sym_group_destroy(g);
    }
    check_bool("All 35 .gsym tables loaded cleanly", loaded == 35);
    check_bool("Completeness sum_z [z] == [x][y] across all 35 groups", dim_sum_ok);
    check_le("CG column orthonormality across all 35 groups", max_unit_err, 1e-14);
    check_le("CG exchange sign s(x,y,z) across all 35 groups", max_swap_err, 1e-14);

    /* Nonexistent table returns NULL */
    char badpath[512];
    snprintf(badpath, sizeof(badpath), "%s/Ih.gsym", tdir);
    check_bool("Unsupported group Ih.gsym rejected (NULL)",
               gint_sym_group_load(badpath) == NULL);
}

/* Helper to build unweighted skeleton X^kappa for negative control */
static GintSymX2e *build_unweighted_control(const GintContext *ctx, const GintMol *mol,
                                            const GintSymSpace *sp) {
    /* Allocate full AO-basis unweighted skeleton ERI and reduce via F -> X^kappa */
    int nao = sp->nao, nsh = sp->n_sh, n_bsh = sp->n_bsh;
    size_t n4 = (size_t)nao * (size_t)nao * (size_t)nao * (size_t)nao;
    double *g_ao = (double *)calloc(n4, sizeof(double));
    static const int W4[8][4] = {
        {0,1,2,3},{1,0,2,3},{0,1,3,2},{1,0,3,2},
        {2,3,0,1},{3,2,0,1},{2,3,1,0},{3,2,1,0}
    };
    int max_nc = gint_ncart(sp->max_l);
    int max_ds = 2 * sp->max_l + 1;
    double *cbuf = (double *)malloc((size_t)(max_nc*max_nc*max_nc*max_nc)*sizeof(double));
    double *sbuf = (double *)malloc((size_t)(max_ds*max_ds*max_ds*max_ds)*sizeof(double));

    for (int P = 0; P < n_bsh; P++) {
        for (int Q = 0; Q <= P; Q++) {
            int pq = P * (P + 1) / 2 + Q;
            for (int R = 0; R < n_bsh; R++) {
                for (int S = 0; S <= R; S++) {
                    int rs = R * (R + 1) / 2 + S;
                    if (pq < rs) continue;
                    if (gint_sym_skel_weight4(sp, P, Q, R, S) == 0) continue;
                    /* Deliberately use weight = 1.0 instead of true skeleton weight! */
                    gint_2e_shell_quartet(ctx, mol, P, Q, R, S, GINT_2E_COULOMB, cbuf);
                    gint_ang_transform_2e(&sp->c2s_lf[sp->bsh_l[P]], &sp->c2s_lf[sp->bsh_l[Q]],
                                          &sp->c2s_lf[sp->bsh_l[R]], &sp->c2s_lf[sp->bsh_l[S]],
                                          cbuf, sbuf);
                    int blk[4] = { P, Q, R, S };
                    int d0 = sp->bsh_dim[P], d1 = sp->bsh_dim[Q], d2 = sp->bsh_dim[R];
                    for (int wi = 0; wi < 8; wi++) {
                        const int *p = W4[wi];
                        int nb[4] = { blk[p[0]], blk[p[1]], blk[p[2]], blk[p[3]] };
                        int dup = 0;
                        for (int prev = 0; prev < wi; prev++) {
                            const int *pp = W4[prev];
                            if (blk[pp[0]] == nb[0] && blk[pp[1]] == nb[1] &&
                                blk[pp[2]] == nb[2] && blk[pp[3]] == nb[3]) { dup = 1; break; }
                        }
                        if (dup) continue;
                        int dm[4], of[4];
                        for (int k = 0; k < 4; k++) { dm[k] = sp->bsh_dim[nb[k]]; of[k] = sp->bsh_off[nb[k]]; }
                        for (int e = 0; e < dm[3]; e++)
                            for (int c = 0; c < dm[2]; c++)
                                for (int b = 0; b < dm[1]; b++)
                                    for (int a = 0; a < dm[0]; a++) {
                                        int orig[4];
                                        orig[p[0]] = a; orig[p[1]] = b; orig[p[2]] = c; orig[p[3]] = e;
                                        double v = sbuf[orig[0] + d0*(orig[1] + d1*(orig[2] + d2*orig[3]))];
                                        size_t idx = ((((size_t)(of[0]+a)*nao + (of[1]+b))*nao + (of[2]+c))*nao + (of[3]+e));
                                        g_ao[idx] = v;
                                    }
                    }
                }
            }
        }
    }
    free(sbuf); free(cbuf);

    /* Transform g_ao -> g_so in 4 quarter-transforms */
    double *t1 = (double *)calloc(n4, sizeof(double));
    double *t2 = (double *)calloc(n4, sizeof(double));
    for (int i = 0; i < nao; i++)
        for (int p = 0; p < nao; p++) {
            double fpi = sp->F[p + nao * i];
            if (fpi == 0.0) continue;
            for (size_t qrt = 0; qrt < (size_t)nao*nao*nao; qrt++)
                t1[(size_t)i*nao*nao*nao + qrt] += fpi * g_ao[(size_t)p*nao*nao*nao + qrt];
        }
    for (int i = 0; i < nao; i++)
        for (int j = 0; j < nao; j++)
            for (int q = 0; q < nao; q++) {
                double fqj = sp->F[q + nao * j];
                if (fqj == 0.0) continue;
                for (size_t rt = 0; rt < (size_t)nao*nao; rt++)
                    t2[((size_t)i*nao + j)*nao*nao + rt] += fqj * t1[((size_t)i*nao + q)*nao*nao + rt];
            }
    memset(t1, 0, n4 * sizeof(double));
    for (int ij = 0; ij < nao*nao; ij++)
        for (int k = 0; k < nao; k++)
            for (int r = 0; r < nao; r++) {
                double frk = sp->F[r + nao * k];
                if (frk == 0.0) continue;
                for (int t = 0; t < nao; t++)
                    t1[((size_t)ij*nao + k)*nao + t] += frk * t2[((size_t)ij*nao + r)*nao + t];
            }
    memset(t2, 0, n4 * sizeof(double));
    for (size_t ijk = 0; ijk < (size_t)nao*nao*nao; ijk++)
        for (int l = 0; l < nao; l++) {
            double u = 0.0;
            for (int t = 0; t < nao; t++) u += t1[ijk*nao + t] * sp->F[t + nao * l];
            t2[ijk*nao + l] = u;
        }
    free(t1); free(g_ao);

    GintSymX2e *X = (GintSymX2e *)calloc(1, sizeof(GintSymX2e));
    X->grp = sp->grp;
    X->n_sh = nsh;
    X->sh_irrep = (int *)malloc((size_t)nsh * sizeof(int));
    memcpy(X->sh_irrep, sp->sh_irrep, (size_t)nsh * sizeof(int));
    X->data = (double *)calloc((size_t)nsh*nsh*nsh*nsh*GINT_SYM_MAX_SLOTS, sizeof(double));

    for (int a = 0; a < nsh; a++) {
        int da = sp->sh_dim[a], oa = sp->sh_off[a];
        for (int b = 0; b < nsh; b++) {
            int db = sp->sh_dim[b], ob = sp->sh_off[b];
            for (int c = 0; c < nsh; c++) {
                int dc = sp->sh_dim[c], oc = sp->sh_off[c];
                for (int d = 0; d < nsh; d++) {
                    int dd = sp->sh_dim[d], od = sp->sh_off[d];
                    double blk[81], slots[GINT_SYM_MAX_SLOTS];
                    for (int i = 0; i < da; i++)
                        for (int j = 0; j < db; j++)
                            for (int k = 0; k < dc; k++)
                                for (int l = 0; l < dd; l++)
                                    blk[((i*db+j)*dc+k)*dd+l] =
                                        t2[((((size_t)(oa+i)*nao+(ob+j))*nao+(oc+k))*nao+(od+l))];
                    gint_sym_reduce_block(sp->grp, sp->sh_irrep[a], sp->sh_irrep[b],
                                          sp->sh_irrep[c], sp->sh_irrep[d], blk, slots);
                    size_t off = ((((size_t)a*nsh+b)*nsh+c)*nsh+d)*GINT_SYM_MAX_SLOTS;
                    for (int s = 0; s < GINT_SYM_MAX_SLOTS; s++) X->data[off + s] = slots[s];
                }
            }
        }
    }
    free(t2);
    return X;
}

/* Helper: build a nontrivial G-invariant AO density D = sum_{a,b} M_{ab} F_a F_b^T */
static void make_invariant_density(const GintSymSpace *sp, double *D_ao) {
    int nao = sp->nao, nsh = sp->n_sh;
    memset(D_ao, 0, (size_t)(nao * nao) * sizeof(double));
    for (int a = 0; a < nsh; a++) {
        for (int b = 0; b < nsh; b++) {
            if (sp->sh_irrep[a] != sp->sh_irrep[b]) continue;
            double mab = (a == b) ? (0.4 + 0.07 * (double)a)
                                  : (0.12 / (1.0 + fabs((double)(a - b))));
            int d = sp->sh_dim[a], oa = sp->sh_off[a], ob = sp->sh_off[b];
            for (int p = 0; p < nao; p++)
                for (int q = 0; q < nao; q++) {
                    double u = 0.0;
                    for (int i = 0; i < d; i++)
                        u += sp->F[p + nao * (oa + i)] * sp->F[q + nao * (ob + i)];
                    D_ao[p * nao + q] += mab * u;
                }
        }
    }
}

/* Helper: run J/K + symmetrize [SE 17.3] tests on a molecule/space */
static void run_jk_tests(const GintContext *ctx, const GintMol *mol,
                         const GintSymSpace *sp, const char *tag) {
    int nao = sp->nao, nsh = sp->n_sh;
    double *D  = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *Jf = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *Kf = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *Js = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *Ks = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *Jn = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *Kn = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *Jr = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
    double *Kr = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
    make_invariant_density(sp, D);

    GintSym2eStats st_f, st_s;
    gint_sym_build_jk(ctx, mol, sp, D, false, false, Jf, Kf, &st_f);
    gint_sym_build_jk(ctx, mol, sp, D, true,  true,  Js, Ks, &st_s);
    gint_sym_build_jk(ctx, mol, sp, D, true,  false, Jn, Kn, NULL);

    char msg[128];
    snprintf(msg, sizeof(msg), "%s J skeleton+symmetrize == full", tag);
    check_le(msg, max_diff(nao * nao, Js, Jf), 1e-11);
    snprintf(msg, sizeof(msg), "%s K skeleton+symmetrize == full", tag);
    check_le(msg, max_diff(nao * nao, Ks, Kf), 1e-11);
    snprintf(msg, sizeof(msg), "%s J Schur residual", tag);
    check_le(msg, gint_sym_1e_reduce(sp, Js, Jr), 1e-11);
    snprintf(msg, sizeof(msg), "%s K Schur residual", tag);
    check_le(msg, gint_sym_1e_reduce(sp, Ks, Kr), 1e-11);
    snprintf(msg, sizeof(msg), "%s control: J without symmetrize differs", tag);
    check_gt(msg, max_diff(nao * nao, Jn, Jf), 1e-2);
    snprintf(msg, sizeof(msg), "%s control: K without symmetrize differs", tag);
    check_gt(msg, max_diff(nao * nao, Kn, Kf), 1e-2);

    free(Kr); free(Jr); free(Kn); free(Jn); free(Ks); free(Js); free(Kf); free(Jf); free(D);
}

/* ============================================================================
 * Stage 3, 4 & 5: Td (exact Part C + f-shell + MCP + MO transform + J/K)
 * ============================================================================ */
static void test_stage345_td(const GintContext *ctx, const char *tdir) {
    printf("\n=== Stage 3/4/5: Td (Part C reference + MCP + MO + J/K) ===\n");
    char path[512];
    snprintf(path, sizeof(path), "%s/Td.gsym", tdir);
    GintSymGroup *grp = gint_sym_group_load(path);
    check_bool("Td.gsym loaded", grp != NULL);

    double a = 0.63;
    double Z[5] = { 6.0, 1.0, 1.0, 1.0, 1.0 };
    double xyz[15] = {
        0.0, 0.0, 0.0,
         a,  a,  a,
         a, -a, -a,
        -a,  a, -a,
        -a, -a,  a
    };
    GintMol *mol = gint_mol_create(5, Z, xyz, 11);
    double e_s0[2] = { 2.0, 0.5 }, c_s0[2] = { 0.6, 0.5 };
    double e_p0[1] = { 1.2 },      c_p0[1] = { 1.0 };
    double e_d0[1] = { 0.8 },      c_d0[1] = { 1.0 };
    double e_hs[1] = { 0.9 },      c_hs[1] = { 1.0 };
    double e_hp[1] = { 1.1 },      c_hp[1] = { 1.0 };
    gint_mol_set_shell(mol, 0, 0, 0, 2, e_s0, c_s0);
    gint_mol_set_shell(mol, 1, 0, 1, 1, e_p0, c_p0);
    gint_mol_set_shell(mol, 2, 0, 2, 1, e_d0, c_d0);
    for (int i = 0; i < 4; i++) {
        gint_mol_set_shell(mol, 3 + 2 * i,     i + 1, 0, 1, e_hs, c_hs);
        gint_mol_set_shell(mol, 3 + 2 * i + 1, i + 1, 1, 1, e_hp, c_hp);
    }

    char err[256];
    GintSymSpace *sp = gint_sym_space_create(ctx, mol, grp, err, sizeof(err));
    check_bool("Td space created (11 shells, 25 AOs)",
               sp != NULL && sp->n_sh == 11 && sp->nao == 25);
    check_le("Td comm_err_S", sp->comm_err_S, 1e-11);
    check_le("Td inter_err",  sp->inter_err,  1e-11);
    check_le("Td ortho_err",  sp->ortho_err,  1e-11);

    int nao = sp->nao, nsh = sp->n_sh;
    double *T_f = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *V_f = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *T_s = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *V_s = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *H   = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *hr  = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
    gint_sym_1e_ao(ctx, mol, sp, NULL, false, NULL, T_f, V_f);
    gint_sym_1e_ao(ctx, mol, sp, NULL, true,  NULL, T_s, V_s);
    check_le("Td 1e skeleton T == full T", max_diff(nao * nao, T_s, T_f), 1e-12);
    check_le("Td 1e skeleton V == full V", max_diff(nao * nao, V_s, V_f), 1e-12);
    for (int i = 0; i < nao * nao; i++) H[i] = T_f[i] + V_f[i];
    check_le("Td h Schur residual", gint_sym_1e_reduce(sp, H, hr), 1e-11);

    /* Exact h eigenvalues vs expected_output.txt */
    {
        static const double ref_A1[3] = { -26.481276780793, -2.558275880698, -0.067982808318 };
        static const double ref_T2[5] = { -15.520439657016, -8.178895636918, -2.778618392322,
                                          -0.234010178179,  -0.036396748794 };
        static const double ref_E[2]  = { -8.753364274663,  -0.020502283117 };
        static const double ref_T1[1] = { -2.667403851780 };
        double w[16];
        int nA1 = irrep_h_eigs(sp, hr, gint_sym_find(grp, "A1"), w);
        check_bool("Td A1 count == 3", nA1 == 3);
        check_le("Td A1 eigenvalues == expected", max_diff(3, w, ref_A1), 1e-10);
        int nT2 = irrep_h_eigs(sp, hr, gint_sym_find(grp, "T2"), w);
        check_bool("Td T2 count == 5", nT2 == 5);
        check_le("Td T2 eigenvalues == expected", max_diff(5, w, ref_T2), 1e-10);
        int nE  = irrep_h_eigs(sp, hr, gint_sym_find(grp, "E"),  w);
        check_bool("Td E  count == 2", nE == 2);
        check_le("Td E  eigenvalues == expected", max_diff(2, w, ref_E),  1e-10);
        int nT1 = irrep_h_eigs(sp, hr, gint_sym_find(grp, "T1"), w);
        check_bool("Td T1 count == 1", nT1 == 1);
        check_le("Td T1 eigenvalues == expected", max_diff(1, w, ref_T1), 1e-10);
    }

    /* 2e: AUTO (skeleton) vs ALL_QUARTETS + exact expected values */
    GintSym2eStats st_auto, st_all;
    GintSymX2e *X_auto = gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_AUTO, &st_auto);
    GintSymX2e *X_all  = gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_ALL_QUARTETS, &st_all);
    check_bool("Td rejects GINT_SYM_2E_LINEAR_ONE_COMP",
               gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_LINEAR_ONE_COMP, NULL) == NULL);
    check_bool("Td X^kappa count == 16877", gint_sym_x2e_count(X_auto) == 16877);
    check_bool("Td skeleton representatives == 269", st_auto.n_quartets_eval == 269);
    check_le("Td 2e skeleton vs ALL_QUARTETS", x2e_max_diff(X_auto, X_all), 1e-11);
    check_le("Td 2e full reconstruction residual",
             gint_sym_2e_full_residual(ctx, mol, sp, X_auto), 1e-11);
    check_le("Td sum [k] X^k(ab;ab) == 66.436560521752",
             fabs(gint_sym_x2e_trace_diag(X_auto) - 66.436560521752), 1e-10);

    /* Negative control: unweighted skeleton */
    GintSymX2e *X_unw = build_unweighted_control(ctx, mol, sp);
    check_gt("Td control: unweighted skeleton differs", x2e_max_diff(X_auto, X_unw), 1e-1);
    gint_sym_x2e_destroy(X_unw);

    /* Negative control: rotated molecule rejected with clear message */
    {
        double th = 0.25, ct = cos(th), st = sin(th);
        double xyz_rot[15];
        for (int i = 0; i < 5; i++) {
            double x = xyz[3*i], y = xyz[3*i+1], z = xyz[3*i+2];
            xyz_rot[3*i+0] = ct * x - st * y;
            xyz_rot[3*i+1] = st * x + ct * y;
            xyz_rot[3*i+2] = z;
        }
        GintMol *mrot = gint_mol_create(5, Z, xyz_rot, 1);
        gint_mol_set_shell(mrot, 0, 1, 0, 1, e_hs, c_hs);
        err[0] = '\0';
        GintSymSpace *srot = gint_sym_space_create(ctx, mrot, grp, err, sizeof(err));
        check_bool("Td rejects misaligned orientation with error message",
                   srot == NULL && err[0] != '\0');
        gint_mol_destroy(mrot);
    }

    /* Label-only MO transformation [SE 16.5] */
    {
        double *C = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
        int *mo_ir = (int *)malloc((size_t)nsh * sizeof(int));
        int mo = 0;
        for (int g = 0; g < gint_sym_nirr(grp); g++) {
            int idx[32], m = 0;
            for (int i = 0; i < nsh; i++) if (sp->sh_irrep[i] == g) idx[m++] = i;
            if (m == 0) continue;
            double *sub = (double *)malloc((size_t)(m * m) * sizeof(double));
            double *w   = (double *)malloc((size_t)m * sizeof(double));
            double *V   = (double *)malloc((size_t)(m * m) * sizeof(double));
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++)
                    sub[i * m + j] = hr[idx[i] * nsh + idx[j]];
            gint_sym_eigh(m, sub, w, V);
            for (int b = 0; b < m; b++) {
                mo_ir[mo + b] = g;
                for (int i = 0; i < m; i++) C[idx[i] * nsh + (mo + b)] = V[i * m + b];
            }
            mo += m;
            free(V); free(w); free(sub);
        }
        double *h_mo = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
        gint_sym_1e_to_mo(nsh, nsh, C, hr, h_mo);
        double offdiag = 0.0;
        for (int i = 0; i < nsh; i++)
            for (int j = 0; j < nsh; j++)
                if (i != j && fabs(h_mo[i * nsh + j]) > offdiag) offdiag = fabs(h_mo[i * nsh + j]);
        check_le("Td MO transform: h_mo diagonal", offdiag, 1e-12);

        GintSymX2e *X_mo = gint_sym_2e_to_mo(X_auto, nsh, mo_ir, C);
        check_le("Td MO transform: trace invariant under orthogonal C",
                 fabs(gint_sym_x2e_trace_diag(X_mo) - gint_sym_x2e_trace_diag(X_auto)), 1e-11);

        /* Cross-check X_mo directly against AO->MO transform via F_mo = F * C_full */
        GintSymSpace sp_mo = *sp;
        sp_mo.sh_irrep = mo_ir;
        sp_mo.sh_dim = (int *)malloc((size_t)nsh * sizeof(int));
        sp_mo.sh_off = (int *)malloc((size_t)(nsh + 1) * sizeof(int));
        int off_c = 0;
        for (int b = 0; b < nsh; b++) {
            sp_mo.sh_dim[b] = gint_sym_dim(grp, mo_ir[b]);
            sp_mo.sh_off[b] = off_c;
            off_c += sp_mo.sh_dim[b];
        }
        sp_mo.sh_off[nsh] = off_c;
        sp_mo.F = (double *)calloc((size_t)(nao * nao), sizeof(double));
        for (int b = 0; b < nsh; b++) {
            int db = sp_mo.sh_dim[b], ob = sp_mo.sh_off[b];
            for (int mu = 0; mu < nsh; mu++) {
                double c_mb = C[mu * nsh + b];
                if (c_mb == 0.0) continue;
                int om = sp->sh_off[mu];
                for (int k = 0; k < db; k++)
                    for (int p = 0; p < nao; p++)
                        sp_mo.F[p + nao * (ob + k)] += c_mb * sp->F[p + nao * (om + k)];
            }
        }
        check_le("Td MO transform: X_mo full AO->MO residual [SE 16.5]",
                 gint_sym_2e_full_residual(ctx, mol, &sp_mo, X_mo), 1e-11);
        free(sp_mo.F); free(sp_mo.sh_off); free(sp_mo.sh_dim);
        gint_sym_x2e_destroy(X_mo);
        free(h_mo); free(mo_ir); free(C);
    }

    /* MCP invariance on Td (local n=0,1,2 + core s,p projectors) */
    {
        static const GintMcpLocalTerm locC[3] = {
            { 0, 2.1, 3.0 }, { 1, -1.2, 1.4 }, { 2, 0.5, 0.9 }
        };
        static const double es[2] = { 9.0, 2.5 }, cs[2] = { 0.7, 0.4 };
        static const double ep[1] = { 3.2 },      cp[1] = { 1.0 };
        static const GintMcpCoreOrb corC[2] = {
            { 0, 20.0, 2, es, cs }, { 1, 12.0, 1, ep, cp }
        };
        static const GintMcpAtomDef mcpC = { "TD-C", 6, 4.0, true, true, 3, locC, 2, corC };
        static const GintMcpLocalTerm locH[1] = { { 1, 0.4, 1.8 } };
        static const GintMcpAtomDef mcpH = { "TD-H", 1, 1.0, true, true, 1, locH, 0, NULL };
        const GintMcpAtomDef *amcp[5] = { &mcpC, &mcpH, &mcpH, &mcpH, &mcpH };
        GintMcpMol mcp_mol = { 5, amcp };

        double *Vm_f = (double *)calloc((size_t)(nao * nao), sizeof(double));
        double *Vm_s = (double *)calloc((size_t)(nao * nao), sizeof(double));
        double *vmr  = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
        gint_sym_1e_ao(ctx, mol, sp, &mcp_mol, false, NULL, NULL, Vm_f);
        gint_sym_1e_ao(ctx, mol, sp, &mcp_mol, true,  NULL, NULL, Vm_s);
        check_le("Td MCP skeleton == full", max_diff(nao * nao, Vm_s, Vm_f), 1e-12);
        check_le("Td MCP Schur residual", gint_sym_1e_reduce(sp, Vm_s, vmr), 1e-11);
        free(vmr); free(Vm_s); free(Vm_f);
    }

    /* Stage 5: J/K + symmetrize [SE 17.3] on Td */
    run_jk_tests(ctx, mol, sp, "Td");

    /* Stage 4 extra: Contracted l=3 (f-shell) on Td */
    {
        GintMol *mf = gint_mol_create(5, Z, xyz, 6);
        double ef[2] = { 1.3, 0.45 }, cf[2] = { 0.6, 0.55 };
        gint_mol_set_shell(mf, 0, 0, 0, 2, e_s0, c_s0);
        gint_mol_set_shell(mf, 1, 0, 3, 2, ef, cf); /* contracted f-shell on center */
        for (int i = 0; i < 4; i++) gint_mol_set_shell(mf, 2 + i, i + 1, 0, 1, e_hs, c_hs);
        GintSymSpace *spf = gint_sym_space_create(ctx, mf, grp, err, sizeof(err));
        check_bool("Td contracted l=3 (f-shell) space created", spf != NULL);
        check_le("Td l=3 comm_err_S", spf->comm_err_S, 1e-11);
        check_le("Td l=3 inter_err",  spf->inter_err,  1e-11);
        check_le("Td l=3 ortho_err",  spf->ortho_err,  1e-11);

        GintSymX2e *Xf_auto = gint_sym_2e_build(ctx, mf, spf, GINT_SYM_2E_AUTO, NULL);
        GintSymX2e *Xf_all  = gint_sym_2e_build(ctx, mf, spf, GINT_SYM_2E_ALL_QUARTETS, NULL);
        check_le("Td l=3 2e skeleton vs ALL_QUARTETS", x2e_max_diff(Xf_auto, Xf_all), 1e-11);
        check_le("Td l=3 2e full reconstruction residual",
                 gint_sym_2e_full_residual(ctx, mf, spf, Xf_auto), 1e-11);
        gint_sym_x2e_destroy(Xf_all);
        gint_sym_x2e_destroy(Xf_auto);
        gint_sym_space_destroy(spf);
        gint_mol_destroy(mf);
    }

    gint_sym_x2e_destroy(X_all);
    gint_sym_x2e_destroy(X_auto);
    free(hr); free(H); free(V_s); free(T_s); free(V_f); free(T_f);
    gint_sym_space_destroy(sp);
    gint_sym_group_destroy(grp);
    gint_mol_destroy(mol);
}

/* ============================================================================
 * Stage 3, 4 & 5: Oh (exact Part C + O x parity + J/K)
 * ============================================================================ */
static void test_stage345_oh(const GintContext *ctx, const char *tdir) {
    printf("\n=== Stage 3/4/5: Oh (Part C reference, O x parity + J/K) ===\n");
    char path[512];
    snprintf(path, sizeof(path), "%s/Oh.gsym", tdir);
    GintSymGroup *grp = gint_sym_group_load(path);
    check_bool("Oh.gsym loaded", grp != NULL);

    double r = 1.4;
    double Z[7] = { 16.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0 };
    double xyz[21] = {
        0.0, 0.0, 0.0,
         r, 0.0, 0.0,
        0.0,  r, 0.0,
        0.0, 0.0,  r,
        -r, 0.0, 0.0,
        0.0, -r, 0.0,
        0.0, 0.0, -r
    };
    GintMol *mol = gint_mol_create(7, Z, xyz, 15);
    double e0[1] = { 1.1 }, c1[1] = { 1.0 };
    double e_hs[1] = { 0.8 }, e_hp[1] = { 1.1 };
    for (int l = 0; l < 3; l++) gint_mol_set_shell(mol, l, 0, l, 1, e0, c1);
    for (int i = 0; i < 6; i++) {
        gint_mol_set_shell(mol, 3 + 2 * i,     i + 1, 0, 1, e_hs, c1);
        gint_mol_set_shell(mol, 3 + 2 * i + 1, i + 1, 1, 1, e_hp, c1);
    }

    char err[256];
    GintSymSpace *sp = gint_sym_space_create(ctx, mol, grp, err, sizeof(err));
    check_bool("Oh space created (14 shells, 33 AOs)",
               sp != NULL && sp->n_sh == 14 && sp->nao == 33);
    check_le("Oh comm_err_S", sp->comm_err_S, 1e-11);
    check_le("Oh inter_err",  sp->inter_err,  1e-11);
    check_le("Oh ortho_err",  sp->ortho_err,  1e-11);

    int nao = sp->nao, nsh = sp->n_sh;
    double *T = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *V = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *H = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *hr = (double *)calloc((size_t)(nsh * nsh), sizeof(double));
    gint_sym_1e_ao(ctx, mol, sp, NULL, true, NULL, T, V);
    for (int i = 0; i < nao * nao; i++) H[i] = T[i] + V[i];
    check_le("Oh h Schur residual", gint_sym_1e_reduce(sp, H, hr), 1e-11);

    /* Exact h eigenvalues vs expected_output.txt */
    {
        static const double ref_A1g[3] = { -58.771813070671, -6.287612488617, -1.323487322843 };
        static const double ref_T1g[1] = { -8.077423150499 };
        static const double ref_Eg[3]  = { -24.142785496525, -10.662452458502, -0.115098914306 };
        static const double ref_T2g[2] = { -24.085174003200, -1.738473902646 };
        static const double ref_T1u[4] = { -37.792499066302, -12.094162186438,
                                           -4.909637259562,  -0.468429466190 };
        static const double ref_T2u[1] = { -9.511549260527 };
        double w[16];
        check_bool("Oh A1g count == 3", irrep_h_eigs(sp, hr, gint_sym_find(grp, "A1g"), w) == 3);
        check_le("Oh A1g eigenvalues == expected", max_diff(3, w, ref_A1g), 1e-10);
        check_bool("Oh T1g count == 1", irrep_h_eigs(sp, hr, gint_sym_find(grp, "T1g"), w) == 1);
        check_le("Oh T1g eigenvalues == expected", max_diff(1, w, ref_T1g), 1e-10);
        check_bool("Oh Eg  count == 3", irrep_h_eigs(sp, hr, gint_sym_find(grp, "Eg"),  w) == 3);
        check_le("Oh Eg  eigenvalues == expected", max_diff(3, w, ref_Eg),  1e-10);
        check_bool("Oh T2g count == 2", irrep_h_eigs(sp, hr, gint_sym_find(grp, "T2g"), w) == 2);
        check_le("Oh T2g eigenvalues == expected", max_diff(2, w, ref_T2g), 1e-10);
        check_bool("Oh T1u count == 4", irrep_h_eigs(sp, hr, gint_sym_find(grp, "T1u"), w) == 4);
        check_le("Oh T1u eigenvalues == expected", max_diff(4, w, ref_T1u), 1e-10);
        check_bool("Oh T2u count == 1", irrep_h_eigs(sp, hr, gint_sym_find(grp, "T2u"), w) == 1);
        check_le("Oh T2u eigenvalues == expected", max_diff(1, w, ref_T2u), 1e-10);
    }

    GintSym2eStats st_auto, st_all;
    GintSymX2e *X_auto = gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_AUTO, &st_auto);
    GintSymX2e *X_all  = gint_sym_2e_build(ctx, mol, sp, GINT_SYM_2E_ALL_QUARTETS, &st_all);
    check_bool("Oh X^kappa count == 26002", gint_sym_x2e_count(X_auto) == 26002);
    check_bool("Oh skeleton representatives == 490", st_auto.n_quartets_eval == 490);
    check_le("Oh 2e skeleton vs ALL_QUARTETS", x2e_max_diff(X_auto, X_all), 1e-11);
    check_le("Oh 2e full reconstruction residual",
             gint_sym_2e_full_residual(ctx, mol, sp, X_auto), 1e-11);
    check_le("Oh sum [k] X^k(ab;ab) == 79.128556049757",
             fabs(gint_sym_x2e_trace_diag(X_auto) - 79.128556049757), 1e-10);

    /* Stage 5: J/K + symmetrize [SE 17.3] on Oh */
    run_jk_tests(ctx, mol, sp, "Oh");

    gint_sym_x2e_destroy(X_all);
    gint_sym_x2e_destroy(X_auto);
    free(hr); free(H); free(V); free(T);
    gint_sym_space_destroy(sp);
    gint_sym_group_destroy(grp);
    gint_mol_destroy(mol);
}

/* ============================================================================
 * Stage 6: Pluggable Integral Backend (GintSymBackend) Verification
 *   Confirms that 100% of 1e/2e integral evaluations in the symmetry layer
 *   route through GintSymBackend (enabling drop-in Obara-Saika / DRK / libcint
 *   substitution without touching gint_sym_orb/int/jk).
 * ============================================================================ */
typedef struct {
    long n1e_calls;
    long n2e_calls;
    long nprep_calls;
    long nfin_calls;
} MockBackendStats;

static void mock_eval_1e(void *ud, const GintContext *ctx, const GintMol *mol,
                         const GintSymSpace *sp, const GintMcpMol *mcp_mol,
                         int P, int Q, double *S, double *T, double *V) {
    ((MockBackendStats *)ud)->n1e_calls++;
    gint_sym_backend_sasaki()->eval_1e_sph(NULL, ctx, mol, sp, mcp_mol, P, Q, S, T, V);
}

static void *mock_prepare_2e(void *ud, const GintContext *ctx,
                             const GintMol *mol, const GintSymSpace *sp) {
    ((MockBackendStats *)ud)->nprep_calls++;
    return gint_sym_backend_sasaki()->prepare_2e(NULL, ctx, mol, sp);
}

static void mock_finish_2e(void *ud, void *sw) {
    ((MockBackendStats *)ud)->nfin_calls++;
    gint_sym_backend_sasaki()->finish_2e(NULL, sw);
}

static void mock_eval_2e(void *ud, void *sw, const GintContext *ctx,
                         const GintMol *mol, const GintSymSpace *sp,
                         int P, int Q, int R, int S, double *sbuf) {
    ((MockBackendStats *)ud)->n2e_calls++;
    gint_sym_backend_sasaki()->eval_2e_sph(NULL, sw, ctx, mol, sp, P, Q, R, S, sbuf);
}

static void test_stage6_pluggable_backend(const GintContext *ctx, const char *tables_dir) {
    printf("\n=== Stage 6: Pluggable Integral Backend (OS/DRK-ready vtable) ===\n");
    char path[512];
    snprintf(path, sizeof(path), "%s/Td.gsym", tables_dir);
    GintSymGroup *grp = gint_sym_group_load(path);
    if (!grp) { check_bool("Stage 6 Td.gsym loaded", false); return; }

    double Z[5] = { 6.0, 1.0, 1.0, 1.0, 1.0 };
    double xyz[15] = {
         0.0,  0.0,  0.0,
         1.0,  1.0,  1.0,
         1.0, -1.0, -1.0,
        -1.0,  1.0, -1.0,
        -1.0, -1.0,  1.0
    };
    GintMol *mol = gint_mol_create(5, Z, xyz, 6);
    double e_cs[1] = { 2.0 }, c_cs[1] = { 1.0 };
    double e_cp[1] = { 0.8 }, c_cp[1] = { 1.0 };
    double e_hs[1] = { 1.2 }, c_hs[1] = { 1.0 };
    gint_mol_set_shell(mol, 0, 0, 0, 1, e_cs, c_cs);
    gint_mol_set_shell(mol, 1, 0, 1, 1, e_cp, c_cp);
    for (int a = 1; a <= 4; a++) gint_mol_set_shell(mol, a + 1, a, 0, 1, e_hs, c_hs);

    char err[256];
    GintSymSpace *sp_def = gint_sym_space_create(ctx, mol, grp, err, sizeof(err));

    /* 6a. Full custom backend (1e + 2e + prepare/finish) */
    MockBackendStats ms = { 0, 0, 0, 0 };
    GintSymBackend bk_full = {
        "mock-os-full", &ms,
        mock_eval_1e, mock_prepare_2e, mock_finish_2e, mock_eval_2e
    };
    GintSymSpace *sp_full = gint_sym_space_create_with_backend(
        ctx, mol, grp, &bk_full, err, sizeof(err));
    check_bool("Pluggable full backend space created", sp_full != NULL);
    check_bool("Pluggable full backend invoked eval_1e_sph during space build", ms.n1e_calls > 0);

    GintSym2eStats st_def, st_full;
    GintSymX2e *X_def  = gint_sym_2e_build(ctx, mol, sp_def,  GINT_SYM_2E_AUTO, &st_def);
    GintSymX2e *X_full = gint_sym_2e_build(ctx, mol, sp_full, GINT_SYM_2E_AUTO, &st_full);
    check_bool("Pluggable full backend prepare/finish/eval_2e counts match",
               ms.nprep_calls == 1 && ms.nfin_calls == 1 && ms.n2e_calls == st_full.n_quartets_eval);
    check_le("Pluggable full backend X^kappa matches default Sasaki",
             x2e_max_diff(X_full, X_def), 1e-14);

    int nao = sp_full->nao;
    double *D = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *J1 = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *K1 = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *J2 = (double *)calloc((size_t)(nao * nao), sizeof(double));
    double *K2 = (double *)calloc((size_t)(nao * nao), sizeof(double));
    for (int i = 0; i < nao; i++) D[i * nao + i] = 0.5;
    gint_sym_symmetrize_mat(sp_def, D);
    gint_sym_build_jk(ctx, mol, sp_def,  D, true, true, J1, K1, NULL);
    gint_sym_build_jk(ctx, mol, sp_full, D, true, true, J2, K2, NULL);
    check_le("Pluggable full backend J/K matches default Sasaki",
             fmax(max_diff(nao * nao, J1, J2), max_diff(nao * nao, K1, K2)), 1e-14);
    check_bool("Pluggable full backend invoked eval_2e_sph for J/K",
               ms.nprep_calls == 2 && ms.nfin_calls == 2 &&
               ms.n2e_calls == 2 * st_full.n_quartets_eval);

    /* 6b. 2e-only backend (eval_1e_sph=NULL, prepare/finish=NULL; e.g. DRK 2e + Sasaki 1e/MCP) */
    MockBackendStats ms2 = { 0, 0, 0, 0 };
    GintSymBackend bk_2e = {
        "mock-drk-2e-only", &ms2,
        NULL, NULL, NULL, mock_eval_2e
    };
    GintSymSpace *sp_2e = gint_sym_space_create_with_backend(
        ctx, mol, grp, &bk_2e, err, sizeof(err));
    check_bool("Pluggable 2e-only backend space created (1e Sasaki fallback)", sp_2e != NULL);
    GintSymX2e *X_2e = gint_sym_2e_build(ctx, mol, sp_2e, GINT_SYM_2E_AUTO, NULL);
    check_bool("Pluggable 2e-only backend invoked eval_2e_sph", ms2.n2e_calls == st_def.n_quartets_eval);
    check_le("Pluggable 2e-only backend X^kappa matches default Sasaki",
             x2e_max_diff(X_2e, X_def), 1e-14);

    gint_sym_x2e_destroy(X_2e);
    gint_sym_space_destroy(sp_2e);
    free(K2); free(J2); free(K1); free(J1); free(D);
    gint_sym_x2e_destroy(X_full);
    gint_sym_x2e_destroy(X_def);
    gint_sym_space_destroy(sp_full);
    gint_sym_space_destroy(sp_def);
    gint_mol_destroy(mol);
    gint_sym_group_destroy(grp);
}

int main(int argc, char **argv) {
    const char *tdir = (argc > 1) ? argv[1] : "tables";
#ifdef GINT_USE_LAPACK
    printf("libgint_c Symmetry Verification Suite (backend: LAPACK dsyev_/dgesv_)\n");
#else
    printf("libgint_c Symmetry Verification Suite (backend: pure C11 Jacobi)\n");
#endif
    printf("Tables dir: %s\n", tdir);

    GintContext *ctx = gint_ctx_create(4);
    test_stage1_cinfv(ctx);
    test_stage1b_dinfh(ctx);
    test_stage2_all_tables(tdir);
    test_stage345_td(ctx, tdir);
    test_stage345_oh(ctx, tdir);
    test_stage6_pluggable_backend(ctx, tdir);
    gint_ctx_destroy(ctx);

    printf("\n============================================================\n");
    printf("SUMMARY: %d passed, %d failed\n", g_pass, g_fail);
    printf("============================================================\n");
    return g_fail == 0 ? 0 : 1;
}
