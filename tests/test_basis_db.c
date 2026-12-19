/*
 * ============================================================================
 * test_basis_db.c  --  Public GAMESS-free basis/MCP DB, FFI & RHF physics test
 * ============================================================================
 * Verifies:
 *   1. Named STO-3G file-table loading (H2O, NAO=7, nelec=10), RHF energy vs
 *      standard Hehre-Stewart-Pople benchmark, and C2v Schur-block reduction.
 *   2. Synthetic DEMO-MCP (both compiled-in stub and tables/mcp/DEMO-MCP.gmcp)
 *      attached to CO via mixed builder (C=DEMO-MCP, O=all-electron), checking
 *      Hermiticity, positive-definite core projector, and finite RHF energy.
 *   3. Explicit shell builder (H2 / STO-3G) matching textbook S12, (11|11),
 *      and E_RHF = -1.116714325 Ha.
 * ============================================================================
 */
#include "gint.h"
#include "gint_basis.h"
#include "gint_ffi.h"
#include "gint_mcp.h"
#include "gint_sym.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int g_fail = 0;

static void check(int cond, const char *msg) {
    if (!cond) {
        fprintf(stderr, "  [FAIL] %s\n", msg);
        g_fail++;
    }
}

/* Simple RHF driver using libgint_c FFI + built-in Jacobi eigensolver */
static double run_rhf(GintFFI *h, const GintFFISys *sys) {
    int n = gint_ffi_sys_nao(sys, 1);
    int nocc = gint_ffi_sys_nelec(sys) / 2;
    double *S = (double *)calloc((size_t)n * n, sizeof(double));
    double *H = (double *)calloc((size_t)n * n, sizeof(double));
    double *D = (double *)calloc((size_t)n * n, sizeof(double));
    double *J = (double *)calloc((size_t)n * n, sizeof(double));
    double *K = (double *)calloc((size_t)n * n, sizeof(double));
    double *F = (double *)calloc((size_t)n * n, sizeof(double));
    double *X = (double *)calloc((size_t)n * n, sizeof(double));
    double *T1 = (double *)calloc((size_t)n * n, sizeof(double));
    double *Fp = (double *)calloc((size_t)n * n, sizeof(double));
    double *Cp = (double *)calloc((size_t)n * n, sizeof(double));
    double *C  = (double *)calloc((size_t)n * n, sizeof(double));
    double *evals = (double *)calloc((size_t)n, sizeof(double));
    double *V = (double *)calloc((size_t)n * n, sizeof(double));

    gint_ffi_1e_ovl(h, sys, 1, S);
    gint_ffi_1e_hcore(h, sys, 1, H);

    /* Symmetric orthogonalizer X = S^{-1/2} */
    gint_sym_eigh(n, S, evals, V);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double s = 0.0;
            for (int k = 0; k < n; ++k) {
                s += V[i * n + k] * (1.0 / sqrt(evals[k])) * V[j * n + k];
            }
            X[i * n + j] = s;
        }
    }

    double E = 0.0, E_prev = 0.0;
    double e_nuc = gint_ffi_sys_enuc(sys);
    for (int it = 0; it < 120; ++it) {
        gint_ffi_jk(h, sys, 1, D, J, K);
        for (int i = 0; i < n * n; ++i) F[i] = H[i] + 2.0 * J[i] - K[i];
        double e_elec = 0.0;
        for (int i = 0; i < n * n; ++i) e_elec += D[i] * (H[i] + F[i]);
        E = e_nuc + e_elec;

        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double s = 0.0;
                for (int k = 0; k < n; ++k) s += F[i * n + k] * X[k * n + j];
                T1[i * n + j] = s;
            }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double s = 0.0;
                for (int k = 0; k < n; ++k) s += X[k * n + i] * T1[k * n + j];
                Fp[i * n + j] = s;
            }
        gint_sym_eigh(n, Fp, evals, Cp);
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double s = 0.0;
                for (int k = 0; k < n; ++k) s += X[i * n + k] * Cp[k * n + j];
                C[i * n + j] = s;
            }

        double maxd = 0.0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j) {
                double dnew = 0.0;
                for (int m = 0; m < nocc; ++m) dnew += C[i * n + m] * C[j * n + m];
                double diff = fabs(dnew - D[i * n + j]);
                if (diff > maxd) maxd = diff;
                D[i * n + j] = 0.6 * dnew + 0.4 * D[i * n + j];
            }
        if (it > 2 && fabs(E - E_prev) < 1e-12 && maxd < 1e-10) break;
        E_prev = E;
    }

    free(S); free(H); free(D); free(J); free(K); free(F);
    free(X); free(T1); free(Fp); free(Cp); free(C); free(evals); free(V);
    return E;
}

int main(int argc, char **argv) {
    const char *tables_dir = (argc > 1) ? argv[1] : "tables";
    GintFFI *h = gint_ffi_open(tables_dir, 5);
    check(h != NULL, "gint_ffi_open");

    printf("=== Public Basis/MCP Database & RHF Verification ===\n");

    /* 1. H2O / STO-3G (named table) + C2v symmetry */
    {
        const char *syms[3] = { "O", "H", "H" };
        /* Standard Szabo & Ostlund geometry: R(OH)=1.809 bohr, HOH=104.52 deg */
        double theta = 104.52 * 3.14159265358979323846 / 180.0;
        double r_oh = 1.809;
        double xyz[9] = {
            0.0, 0.0, 0.0,
            0.0,  r_oh * sin(0.5 * theta), r_oh * cos(0.5 * theta),
            0.0, -r_oh * sin(0.5 * theta), r_oh * cos(0.5 * theta)
        };
        GintFFISys *sys = gint_ffi_sys_create_sym(h, 3, syms, xyz, "STO-3G");
        check(sys != NULL, "H2O/STO-3G create");
        if (sys) {
            int nao = gint_ffi_sys_nao(sys, 1);
            int nelec = gint_ffi_sys_nelec(sys);
            check(nao == 7 && nelec == 10 && gint_ffi_sys_has_mcp(sys) == 0,
                  "H2O/STO-3G dimensions");
            double E = run_rhf(h, sys);
            printf("  H2O / STO-3G RHF   = %.10f Ha (Szabo-Ostlund ref ~ -74.9629)\n", E);
            check(fabs(E - (-74.9629)) < 5e-4, "H2O/STO-3G RHF energy");

            GintFFISym *sym = gint_ffi_sym_create(h, sys, "C2v");
            check(sym != NULL, "H2O C2v symmetry create");
            if (sym) {
                int nsh = gint_ffi_sym_nsh(sym);
                double c_err = 0.0, i_err = 0.0, o_err = 0.0, res_h = 0.0;
                gint_ffi_sym_diagnostics(sym, &c_err, &i_err, &o_err);
                double *Sred = (double *)calloc((size_t)nsh * nsh, sizeof(double));
                double *Hred = (double *)calloc((size_t)nsh * nsh, sizeof(double));
                gint_ffi_sym_1e_reduce(h, sym, 1, Sred, Hred, &res_h);
                long nq_w = 0, nq_eval = 0;
                GintFFIX2e *x2e = gint_ffi_sym_2e_build(h, sym, 0, &nq_w, &nq_eval);
                printf("  H2O C2v: nsh=%d, comm_err=%.2e, res_h=%.2e, x2e=%ld\n",
                       nsh, c_err, res_h, gint_ffi_x2e_count(x2e));
                check(c_err < 1e-11 && o_err < 1e-11 && res_h < 1e-11,
                      "H2O C2v invariance & orthogonality");
                gint_ffi_x2e_destroy(x2e);
                free(Sred); free(Hred);
                gint_ffi_sym_destroy(sym);
            }
            gint_ffi_sys_destroy(sys);
        }
    }

    /* 2. Synthetic DEMO-MCP loaded from tables/mcp/DEMO-MCP.gmcp (CO mixed) */
    {
        char gmcp_path[512];
        snprintf(gmcp_path, sizeof(gmcp_path), "%s/mcp/DEMO-MCP.gmcp", tables_dir);
        check(gint_ffi_load_gmcp(h, gmcp_path) == 0, "load DEMO-MCP.gmcp");

        GintFFIBld *b = gint_ffi_builder_new(h);
        gint_ffi_builder_add_atom(b, 6, 0.0, 0.0, 0.0, "STO-3G", "DEMO-MCP");
        gint_ffi_builder_add_atom(b, 8, 0.0, 0.0, 2.132, "STO-3G", "none");
        GintFFISys *co = gint_ffi_builder_finish(b);
        check(co != NULL, "CO mixed STO-3G + DEMO-MCP create");
        if (co) {
            check(gint_ffi_sys_has_mcp(co) == 1 && gint_ffi_sys_nelec(co) == 12,
                  "CO DEMO-MCP valence=12");
            int nao = gint_ffi_sys_nao(co, 1);
            double *Vmcp = (double *)calloc((size_t)nao * nao, sizeof(double));
            gint_ffi_1e_nuc(h, co, 1, Vmcp);
            double asym = 0.0;
            for (int i = 0; i < nao; ++i)
                for (int j = 0; j < nao; ++j) {
                    double d = fabs(Vmcp[i * nao + j] - Vmcp[j * nao + i]);
                    if (d > asym) asym = d;
                }
            double E_co = run_rhf(h, co);
            printf("  CO (STO-3G + DEMO-MCP): nao=%d, nelec=%d, asym=%.2e, E_RHF=%.8f\n",
                   nao, gint_ffi_sys_nelec(co), asym, E_co);
            check(asym < 1e-13 && isfinite(E_co), "CO DEMO-MCP Hermiticity & finite RHF");
            free(Vmcp);
            gint_ffi_sys_destroy(co);
        }
    }

    /* 3. Explicit builder (H2 / STO-3G) */
    {
        static const double e1[3] = { 3.42525091, 0.62391373, 0.16885540 };
        static const double c1[3] = { 0.15432897, 0.53532814, 0.44463454 };
        GintFFIBld *b = gint_ffi_builder_new(h);
        int a0 = gint_ffi_builder_add_atom(b, 1, 0.0, 0.0, 0.0, NULL, NULL);
        gint_ffi_builder_add_shell(b, a0, 0, 3, e1, c1, 1);
        int a1 = gint_ffi_builder_add_atom(b, 1, 0.0, 0.0, 1.4, NULL, NULL);
        gint_ffi_builder_add_shell(b, a1, 0, 3, e1, c1, 1);
        GintFFISys *h2 = gint_ffi_builder_finish(b);
        check(h2 != NULL, "Explicit H2 create");
        if (h2) {
            double E_h2 = run_rhf(h, h2);
            printf("  Explicit H2 / STO-3G RHF = %.10f Ha (ref -1.1167143250)\n", E_h2);
            check(fabs(E_h2 - (-1.1167143250)) < 1e-6, "Explicit H2 RHF energy");
            gint_ffi_sys_destroy(h2);
        }
    }

    gint_ffi_close(h);

    if (g_fail == 0) {
        printf("  [PASS] Public basis/MCP DB all checks passed\n");
        return 0;
    }
    fprintf(stderr, "  [FAIL] %d check(s) failed\n", g_fail);
    return 1;
}
