/*
 * ============================================================================
 * gint_sym_orb.c  --  Group action rho(s) and symmetry-adapted orbital shells
 * ============================================================================
 * References:
 *   - [LeanFS SE 16.1-16.4] Shells as isometric intertwiners rho(s) F = F tau(s),
 *                          multiplicity space M_gamma, scalar product (1/[g]) tr F^T S G
 *   - [LeanFS SE 17.6]     Linear basis shells (Cinfv & Dinfh g/u combinations)
 *
 * Real spherical harmonics (gint_sym_c2s_build) and O(3) harmonic rotation
 * matrices R^(l)(A) (gint_sym_yl_rot) live in gint_sym_rot.c.
 * ============================================================================
 */
#include "gint_sym.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/* ============================================================================
 * 1. Helpers: shell matching, sparse bmap construction, diagnostics
 * ============================================================================ */

static bool shells_same_radial(const GintShell *a, const GintShell *b) {
    if (a->l != b->l || a->nprim != b->nprim) return false;
    for (int p = 0; p < a->nprim; p++) {
        if (fabs(a->exp[p]  - b->exp[p])  > 1.0e-10) return false;
        if (fabs(a->coef[p] - b->coef[p]) > 1.0e-10) return false;
    }
    return true;
}

/* Build sparse basis-shell -> symmetry-shell map sp->bmap from dense sp->F */
static int build_bmap(GintSymSpace *sp) {
    sp->bmap = (GintSymBshMap *)calloc((size_t)sp->n_bsh, sizeof(GintSymBshMap));
    if (!sp->bmap) return -1;

    int nao = sp->nao;
    for (int P = 0; P < sp->n_bsh; P++) {
        int offP = sp->bsh_off[P];
        int dimP = sp->bsh_dim[P];

        /* Count touching symmetry shells */
        int n_sh = 0, n_cols = 0;
        for (int mu = 0; mu < sp->n_sh; mu++) {
            int offm = sp->sh_off[mu];
            int dimm = sp->sh_dim[mu];
            bool nz = false;
            for (int c = 0; c < dimm && !nz; c++) {
                for (int r = 0; r < dimP; r++) {
                    if (fabs(sp->F[(offP + r) + nao * (offm + c)]) > 1.0e-14) {
                        nz = true;
                        break;
                    }
                }
            }
            if (nz) { n_sh++; n_cols += dimm; }
        }

        GintSymBshMap *bm = &sp->bmap[P];
        bm->n_sh    = n_sh;
        bm->n_cols  = n_cols;
        bm->sh_idx  = (int    *)malloc((size_t)(n_sh > 0 ? n_sh : 1) * sizeof(int));
        bm->col_off = (int    *)malloc((size_t)(n_sh > 0 ? n_sh : 1) * sizeof(int));
        bm->U       = (double *)calloc((size_t)(dimP * (n_cols > 0 ? n_cols : 1)), sizeof(double));
        if (!bm->sh_idx || !bm->col_off || !bm->U) return -1;

        int k = 0, col = 0;
        for (int mu = 0; mu < sp->n_sh; mu++) {
            int offm = sp->sh_off[mu];
            int dimm = sp->sh_dim[mu];
            bool nz = false;
            for (int c = 0; c < dimm && !nz; c++) {
                for (int r = 0; r < dimP; r++) {
                    if (fabs(sp->F[(offP + r) + nao * (offm + c)]) > 1.0e-14) {
                        nz = true;
                        break;
                    }
                }
            }
            if (!nz) continue;
            bm->sh_idx[k]  = mu;
            bm->col_off[k] = col;
            for (int c = 0; c < dimm; c++) {
                for (int r = 0; r < dimP; r++) {
                    bm->U[r + dimP * (col + c)] = sp->F[(offP + r) + nao * (offm + c)];
                }
            }
            col += dimm;
            k++;
        }
    }
    return 0;
}

/* Compute full AO overlap matrix S[nao * nao] (row-major) in LeanFS spherical order */
static void compute_ao_overlap(const GintContext *ctx, const GintMol *mol,
                               const GintSymSpace *sp, double *S) {
    int nao = sp->nao;
    memset(S, 0, (size_t)nao * (size_t)nao * sizeof(double));

    for (int P = 0; P < sp->n_bsh; P++) {
        int dP = sp->bsh_dim[P];
        for (int Q = P; Q < sp->n_bsh; Q++) {
            int dQ = sp->bsh_dim[Q];
            double ss_s[256];
            size_t nss = (size_t)dP * (size_t)dQ;
            double *ss = (nss <= 256) ? ss_s : (double *)malloc(nss * sizeof(double));
            sp->backend.eval_1e_sph(sp->backend.userdata, ctx, mol, sp,
                                    NULL, P, Q, ss, NULL, NULL);

            for (int j = 0; j < dQ; j++) {
                for (int i = 0; i < dP; i++) {
                    double v = ss[j * dP + i];
                    S[(sp->bsh_off[P] + i) * nao + (sp->bsh_off[Q] + j)] = v;
                    S[(sp->bsh_off[Q] + j) * nao + (sp->bsh_off[P] + i)] = v;
                }
            }
            if (ss != ss_s) free(ss);
        }
    }
}

/* Compute diagnostics: ||rho(s)^T S rho(s) - S|| and ||rho(s) F_a - F_a tau(s)|| [SE 16.1] */
static void compute_diagnostics(GintSymSpace *sp, const double *S) {
    int nao = sp->nao;
    sp->comm_err_S = 0.0;
    sp->inter_err  = 0.0;
    sp->ortho_err  = 0.0;

    if (sp->nops > 1 && sp->rho) {
        double *SR = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
        for (int s = 0; s < sp->nops; s++) {
            const double *R = sp->rho[s];
            /* SR = S * R */
            for (int p = 0; p < nao; p++) {
                for (int q = 0; q < nao; q++) {
                    double u = 0.0;
                    for (int r = 0; r < nao; r++) u += S[p * nao + r] * R[r * nao + q];
                    SR[p * nao + q] = u;
                }
            }
            /* R^T * SR - S */
            for (int p = 0; p < nao; p++) {
                for (int q = 0; q < nao; q++) {
                    double u = 0.0;
                    for (int r = 0; r < nao; r++) u += R[r * nao + p] * SR[r * nao + q];
                    double e = fabs(u - S[p * nao + q]);
                    if (e > sp->comm_err_S) sp->comm_err_S = e;
                }
            }

            /* Check intertwiner condition: ||rho(s) F_a - F_a tau_a(s)||_inf [SE 16.1] */
            for (int a = 0; a < sp->n_sh; a++) {
                int d    = sp->sh_dim[a];
                int offa = sp->sh_off[a];
                const double *tau = gint_sym_tau(sp->grp, sp->sh_irrep[a], s);
                for (int p = 0; p < nao; p++) {
                    for (int i = 0; i < d; i++) {
                        double lhs = 0.0, rhs = 0.0;
                        for (int q = 0; q < nao; q++) {
                            double rpq = R[p * nao + q];
                            if (rpq != 0.0) lhs += rpq * sp->F[q + nao * (offa + i)];
                        }
                        for (int j = 0; j < d; j++) {
                            rhs += sp->F[p + nao * (offa + j)] * tau[j * d + i];
                        }
                        double e = fabs(lhs - rhs);
                        if (e > sp->inter_err) sp->inter_err = e;
                    }
                }
            }
        }
        free(SR);
    }

    /* Check Schur form of F^T S F (and per-shell unit normalization for point groups) */
    {
        bool is_pg = !gint_sym_is_linear(sp->grp);
        double *SF = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
        for (int p = 0; p < nao; p++) {
            for (int c = 0; c < nao; c++) {
                double u = 0.0;
                for (int q = 0; q < nao; q++) u += S[p * nao + q] * sp->F[q + nao * c];
                SF[p + nao * c] = u;
            }
        }
        for (int a = 0; a < sp->n_sh; a++) {
            int da = sp->sh_dim[a], oa = sp->sh_off[a], ga = sp->sh_irrep[a];
            for (int b = 0; b < sp->n_sh; b++) {
                int db = sp->sh_dim[b], ob = sp->sh_off[b], gb = sp->sh_irrep[b];
                double blk[GINT_SYM_MAX_DIM * GINT_SYM_MAX_DIM];
                for (int i = 0; i < da; i++) {
                    for (int j = 0; j < db; j++) {
                        double u = 0.0;
                        for (int p = 0; p < nao; p++)
                            u += sp->F[p + nao * (oa + i)] * SF[p + nao * (ob + j)];
                        blk[i * db + j] = u;
                    }
                }
                if (ga == gb) {
                    double tr = 0.0;
                    for (int i = 0; i < da; i++) tr += blk[i * db + i];
                    double s_ab = tr / (double)da;
                    if (is_pg && a == b) {
                        double ne = fabs(s_ab - 1.0);
                        if (ne > sp->ortho_err) sp->ortho_err = ne;
                    }
                    for (int i = 0; i < da; i++) {
                        for (int j = 0; j < db; j++) {
                            double want = (i == j) ? s_ab : 0.0;
                            double e = fabs(blk[i * db + j] - want);
                            if (e > sp->ortho_err) sp->ortho_err = e;
                        }
                    }
                } else {
                    for (int i = 0; i < da * db; i++) {
                        double e = fabs(blk[i]);
                        if (e > sp->ortho_err) sp->ortho_err = e;
                    }
                }
            }
        }
        free(SF);
    }
}

/* ============================================================================
 * 4. Linear molecule builder (Cinfv & Dinfh) [LeanFS SE 17.6]
 * ============================================================================ */
static int build_linear_space(const GintContext *ctx, const GintMol *mol,
                              GintSymSpace *sp, char *err_buf, size_t err_len) {
    /* Verify all atoms lie strictly on the z-axis (x = y = 0) */
    for (int a = 0; a < mol->natm; a++) {
        double x = mol->atm_xyz[a * 3 + 0];
        double y = mol->atm_xyz[a * 3 + 1];
        if (fabs(x) > 1.0e-10 || fabs(y) > 1.0e-10) {
            if (err_buf) snprintf(err_buf, err_len,
                "Linear molecule requires all atoms on z-axis (x=y=0); atom %d has (%.6f, %.6f)",
                a, x, y);
            return -1;
        }
    }

    int nao = sp->nao;
    bool inv = gint_sym_has_inversion(sp->grp);

    if (!inv) {
        /* Cinfv [LeanFS SE 17.6 (a),(b)]:
         * Every basis shell P (with angular momentum l) is directly the set of
         * shells Lambda = 0..l: Sigma+ = (l, 0), Lambda > 0 -> c=(l,+L), s=(l,-L). */
        sp->is_local_linear = true;
        sp->nops = 1;
        sp->perm = (int *)malloc((size_t)sp->n_bsh * sizeof(int));
        for (int P = 0; P < sp->n_bsh; P++) sp->perm[P] = P;

        int n_sh = 0;
        for (int P = 0; P < sp->n_bsh; P++) n_sh += sp->bsh_l[P] + 1;
        sp->n_sh     = n_sh;
        sp->sh_irrep = (int    *)malloc((size_t)n_sh * sizeof(int));
        sp->sh_dim   = (int    *)malloc((size_t)n_sh * sizeof(int));
        sp->sh_off   = (int    *)malloc((size_t)(n_sh + 1) * sizeof(int));
        sp->F        = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));

        int idx = 0, col = 0;
        for (int P = 0; P < sp->n_bsh; P++) {
            int l = sp->bsh_l[P];
            int offP = sp->bsh_off[P];
            for (int lam = 0; lam <= l; lam++) {
                int ir = (lam == 0) ? gint_sym_linear_irrep(sp->grp, '+', 0, 1)
                                    : gint_sym_linear_irrep(sp->grp, 'E', lam, 1);
                int d  = (lam == 0) ? 1 : 2;
                sp->sh_irrep[idx] = ir;
                sp->sh_dim[idx]   = d;
                sp->sh_off[idx]   = col;
                if (lam == 0) {
                    sp->F[(offP + 0) + nao * col] = 1.0;
                } else {
                    sp->F[(offP + 2 * lam - 1) + nao * (col + 0)] = 1.0; /* c = +lam */
                    sp->F[(offP + 2 * lam)     + nao * (col + 1)] = 1.0; /* s = -lam */
                }
                col += d;
                idx++;
            }
        }
        sp->sh_off[n_sh] = col;
        return build_bmap(sp);
    }

    /* Dinfh [LeanFS SE 17.6 (c)]:
     * Inversion i maps z -> -z and f_A (angular momentum l) -> (-1)^l f_B.
     * Pair every atom A with its inversion partner B (-z_A); build F_p = N_p (f_A + p (-1)^l f_B). */
    sp->is_local_linear = false;
    sp->nops = 2;
    sp->perm = (int *)malloc(2u * (size_t)sp->n_bsh * sizeof(int));
    sp->rho  = (double **)calloc(2, sizeof(double *));
    sp->rho[0] = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
    sp->rho[1] = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));

    for (int i = 0; i < nao; i++) sp->rho[0][i * nao + i] = 1.0;
    for (int P = 0; P < sp->n_bsh; P++) sp->perm[P] = P;

    /* Find inversion partner for each basis shell */
    for (int P = 0; P < sp->n_bsh; P++) {
        int aP = mol->shells[P].atm_idx;
        double zP = mol->atm_xyz[aP * 3 + 2];
        int to_atm = -1;
        for (int a = 0; a < mol->natm; a++) {
            if (fabs(mol->atm_charge[a] - mol->atm_charge[aP]) < 1.0e-9 &&
                fabs(mol->atm_xyz[a * 3 + 2] + zP) < 1.0e-7) {
                to_atm = a;
                break;
            }
        }
        if (to_atm < 0) {
            if (err_buf) snprintf(err_buf, err_len,
                "Dinfh inversion mismatch: atom %d at z=%.6f has no partner at z=%.6f",
                aP, zP, -zP);
            return -1;
        }
        int Q_match = -1;
        for (int Q = 0; Q < sp->n_bsh; Q++) {
            if (mol->shells[Q].atm_idx == to_atm &&
                shells_same_radial(&mol->shells[P], &mol->shells[Q])) {
                Q_match = Q;
                break;
            }
        }
        if (Q_match < 0) {
            if (err_buf) snprintf(err_buf, err_len,
                "Dinfh inversion mismatch: basis shell %d (atom %d, l=%d) has no partner on atom %d",
                P, aP, sp->bsh_l[P], to_atm);
            return -1;
        }
        sp->perm[sp->n_bsh + P] = Q_match;
        /* Inversion on real solid harmonic of degree l gives (-1)^l */
        double sgn = (sp->bsh_l[P] & 1) ? -1.0 : 1.0;
        int dP = sp->bsh_dim[P];
        for (int m = 0; m < dP; m++) {
            sp->rho[1][(sp->bsh_off[Q_match] + m) * nao + (sp->bsh_off[P] + m)] = sgn;
        }
    }

    double *S = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
    compute_ao_overlap(ctx, mol, sp, S);

    /* Count symmetry shells */
    int n_sh = 0;
    for (int P = 0; P < sp->n_bsh; P++) {
        int Q = sp->perm[sp->n_bsh + P];
        if (Q < P) continue;
        n_sh += (Q == P) ? (sp->bsh_l[P] + 1) : 2 * (sp->bsh_l[P] + 1);
    }

    sp->n_sh     = n_sh;
    sp->sh_irrep = (int    *)malloc((size_t)n_sh * sizeof(int));
    sp->sh_dim   = (int    *)malloc((size_t)n_sh * sizeof(int));
    sp->sh_off   = (int    *)malloc((size_t)(n_sh + 1) * sizeof(int));
    sp->F        = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));

    int idx = 0, col = 0;
    for (int P = 0; P < sp->n_bsh; P++) {
        int Q = sp->perm[sp->n_bsh + P];
        if (Q < P) continue;
        int l = sp->bsh_l[P];
        int par_l = (l & 1) ? -1 : 1;
        int offP = sp->bsh_off[P];
        int offQ = sp->bsh_off[Q];

        if (Q == P) {
            /* Origin atom: definite parity p = (-1)^l */
            for (int lam = 0; lam <= l; lam++) {
                int ir = (lam == 0) ? gint_sym_linear_irrep(sp->grp, '+', 0, par_l)
                                    : gint_sym_linear_irrep(sp->grp, 'E', lam, par_l);
                int d  = (lam == 0) ? 1 : 2;
                int c0 = (lam == 0) ? 0 : (2 * lam - 1);
                double saa = S[(offP + c0) * nao + (offP + c0)];
                double norm = 1.0 / sqrt(saa);
                sp->sh_irrep[idx] = ir;
                sp->sh_dim[idx]   = d;
                sp->sh_off[idx]   = col;
                for (int comp = 0; comp < d; comp++) {
                    sp->F[(offP + c0 + comp) + nao * (col + comp)] = norm;
                }
                col += d;
                idx++;
            }
        } else {
            /* Partner pair (P, Q): F_p = N_p (f_P + p * (-1)^l * f_Q) [LeanFS SE 17.6 (c)] */
            for (int lam = 0; lam <= l; lam++) {
                int d  = (lam == 0) ? 1 : 2;
                int c0 = (lam == 0) ? 0 : (2 * lam - 1);
                double saa = S[(offP + c0) * nao + (offP + c0)];
                double sab = S[(offP + c0) * nao + (offQ + c0)];

                for (int ip = 0; ip < 2; ip++) {
                    int p = (ip == 0) ? 1 : -1; /* g then u */
                    double coef_q = (double)(p * par_l);
                    double norm = 1.0 / sqrt(2.0 * (saa + coef_q * sab));
                    int ir = (lam == 0) ? gint_sym_linear_irrep(sp->grp, '+', 0, p)
                                        : gint_sym_linear_irrep(sp->grp, 'E', lam, p);
                    sp->sh_irrep[idx] = ir;
                    sp->sh_dim[idx]   = d;
                    sp->sh_off[idx]   = col;
                    for (int comp = 0; comp < d; comp++) {
                        sp->F[(offP + c0 + comp) + nao * (col + comp)] = norm;
                        sp->F[(offQ + c0 + comp) + nao * (col + comp)] = norm * coef_q;
                    }
                    col += d;
                    idx++;
                }
            }
        }
    }
    sp->sh_off[n_sh] = col;

    compute_diagnostics(sp, S);
    free(S);
    return build_bmap(sp);
}

/* ============================================================================
 * 5. Point-group builder [LeanFS SE 16.1, 16.3, 16.4]
 * ============================================================================ */
static int build_pointgroup_space(const GintContext *ctx, const GintMol *mol,
                                  GintSymSpace *sp, char *err_buf, size_t err_len) {
    const GintSymGroup *grp = sp->grp;
    int nops = gint_sym_nops(grp);
    int nirr = gint_sym_nirr(grp);
    int nao  = sp->nao;
    int nbsh = sp->n_bsh;

    sp->is_local_linear = false;
    sp->nops = nops;
    sp->perm = (int *)malloc((size_t)nops * (size_t)nbsh * sizeof(int));
    sp->rho  = (double **)calloc((size_t)nops, sizeof(double *));
    if (!sp->perm || !sp->rho) return -1;

    /* Precompute R^(l)(A_s) for each operation s and each l = 0..max_l */
    int max_l = sp->max_l;
    double **R_yl = (double **)calloc((size_t)(max_l + 1), sizeof(double *));
    for (int l = 0; l <= max_l; l++) {
        int d = 2 * l + 1;
        R_yl[l] = (double *)malloc((size_t)nops * (size_t)d * (size_t)d * sizeof(double));
        for (int s = 0; s < nops; s++) {
            const double *A = gint_sym_op3x3(grp, s);
            if (gint_sym_yl_rot(&sp->c2s_lf[l], A, R_yl[l] + (size_t)s * (size_t)(d * d)) != 0) {
                if (err_buf) snprintf(err_buf, err_len, "Failed to compute Y_l rotation for l=%d, op=%d", l, s);
                for (int k = 0; k <= l; k++) free(R_yl[k]);
                free(R_yl);
                return -1;
            }
        }
    }

    /* Validate molecular orientation and build perm[s][P] & rho[s] [LeanFS SE 16.4] */
    int *atm_map = (int *)malloc((size_t)mol->natm * sizeof(int));
    for (int s = 0; s < nops; s++) {
        const double *A = gint_sym_op3x3(grp, s);
        sp->rho[s] = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));
        if (!sp->rho[s]) { free(atm_map); return -1; }

        for (int a = 0; a < mol->natm; a++) {
            const double *ra = &mol->atm_xyz[a * 3];
            double img[3] = {
                A[0] * ra[0] + A[1] * ra[1] + A[2] * ra[2],
                A[3] * ra[0] + A[4] * ra[1] + A[5] * ra[2],
                A[6] * ra[0] + A[7] * ra[1] + A[8] * ra[2]
            };
            int best = -1;
            double best_d2 = 1.0e300;
            for (int b = 0; b < mol->natm; b++) {
                if (fabs(mol->atm_charge[a] - mol->atm_charge[b]) > 1.0e-9) continue;
                const double *rb = &mol->atm_xyz[b * 3];
                double d2 = (img[0]-rb[0])*(img[0]-rb[0])
                          + (img[1]-rb[1])*(img[1]-rb[1])
                          + (img[2]-rb[2])*(img[2]-rb[2]);
                if (d2 < best_d2) { best_d2 = d2; best = b; }
            }
            if (best < 0 || sqrt(best_d2) > 1.0e-7) {
                if (err_buf) snprintf(err_buf, err_len,
                    "Orientation does not match %s table: op %d maps atom %d to (%.6f,%.6f,%.6f), "
                    "nearest matching atom %d is %.3e Bohr away",
                    gint_sym_group_name(grp), s, a, img[0], img[1], img[2], best, sqrt(best_d2));
                free(atm_map);
                for (int l = 0; l <= max_l; l++) free(R_yl[l]);
                free(R_yl);
                return -1;
            }
            atm_map[a] = best;
        }

        for (int P = 0; P < nbsh; P++) {
            int to_atm = atm_map[mol->shells[P].atm_idx];
            int Q_match = -1;
            for (int Q = 0; Q < nbsh; Q++) {
                if (mol->shells[Q].atm_idx == to_atm &&
                    shells_same_radial(&mol->shells[P], &mol->shells[Q])) {
                    Q_match = Q;
                    break;
                }
            }
            if (Q_match < 0) {
                if (err_buf) snprintf(err_buf, err_len,
                    "Basis mismatch under %s op %d: shell %d (atom %d, l=%d) has no partner on atom %d",
                    gint_sym_group_name(grp), s, P, mol->shells[P].atm_idx, sp->bsh_l[P], to_atm);
                free(atm_map);
                for (int l = 0; l <= max_l; l++) free(R_yl[l]);
                free(R_yl);
                return -1;
            }
            sp->perm[s * nbsh + P] = Q_match;
            int l = sp->bsh_l[P], d = sp->bsh_dim[P];
            const double *Rl = R_yl[l] + (size_t)s * (size_t)(d * d);
            int offQ = sp->bsh_off[Q_match];
            int offP = sp->bsh_off[P];
            for (int r = 0; r < d; r++) {
                for (int c = 0; c < d; c++) {
                    sp->rho[s][(offQ + r) * nao + (offP + c)] = Rl[r * d + c];
                }
            }
        }
    }
    free(atm_map);
    for (int l = 0; l <= max_l; l++) free(R_yl[l]);
    free(R_yl);

    /* Compute AO overlap S */
    double *S = (double *)malloc((size_t)nao * (size_t)nao * sizeof(double));
    compute_ao_overlap(ctx, mol, sp, S);

    /* Partition basis shells into orbits of equivalent shells [LeanFS SE 16.4] */
    bool *visited = (bool *)calloc((size_t)nbsh, sizeof(bool));
    int  *sh_ir   = (int  *)malloc((size_t)nao * sizeof(int));
    int  *sh_dm   = (int  *)malloc((size_t)nao * sizeof(int));
    int  *sh_of   = (int  *)malloc((size_t)(nao + 1) * sizeof(int));
    double *F_all = (double *)calloc((size_t)nao * (size_t)nao, sizeof(double));

    int n_sh = 0, col_all = 0;
    int *orb_sh = (int *)malloc((size_t)nbsh * sizeof(int));
    int *idx_ao = (int *)malloc((size_t)nao * sizeof(int));

    for (int P0 = 0; P0 < nbsh; P0++) {
        if (visited[P0]) continue;
        int n_orb = 0;
        for (int s = 0; s < nops; s++) {
            int Q = sp->perm[s * nbsh + P0];
            if (!visited[Q]) {
                visited[Q] = true;
                orb_sh[n_orb++] = Q;
            }
        }
        /* Sort orb_sh ascending for deterministic ordering */
        for (int i = 0; i < n_orb - 1; i++) {
            for (int j = i + 1; j < n_orb; j++) {
                if (orb_sh[j] < orb_sh[i]) { int t = orb_sh[i]; orb_sh[i] = orb_sh[j]; orb_sh[j] = t; }
            }
        }

        /* Collect AO indices in this equivalent-shell orbit */
        int n = 0;
        for (int k = 0; k < n_orb; k++) {
            int P = orb_sh[k];
            for (int m = 0; m < sp->bsh_dim[P]; m++) idx_ao[n++] = sp->bsh_off[P] + m;
        }

        /* Extract S_sub (n x n) and R_sub[s] (n x n) */
        double *S_sub = (double *)malloc((size_t)n * (size_t)n * sizeof(double));
        for (int p = 0; p < n; p++)
            for (int q = 0; q < n; q++)
                S_sub[p * n + q] = S[idx_ao[p] * nao + idx_ao[q]];

        double *R_sub = (double *)malloc((size_t)nops * (size_t)n * (size_t)n * sizeof(double));
        double *RtR   = (double *)malloc((size_t)nops * (size_t)n * (size_t)n * sizeof(double));
        for (int s = 0; s < nops; s++) {
            double *Rs  = R_sub + (size_t)s * (size_t)(n * n);
            double *RR  = RtR   + (size_t)s * (size_t)(n * n);
            for (int p = 0; p < n; p++)
                for (int q = 0; q < n; q++)
                    Rs[p * n + q] = sp->rho[s][idx_ao[p] * nao + idx_ao[q]];
            for (int p = 0; p < n; p++)
                for (int q = 0; q < n; q++) {
                    double u = 0.0;
                    for (int r = 0; r < n; r++) u += Rs[r * n + p] * Rs[r * n + q];
                    RR[p * n + q] = u;
                }
        }

        /* Solve rho(s) F = F tau(s) for each irrep gamma [LeanFS SE 16.4] */
        for (int g = 0; g < nirr; g++) {
            int d  = gint_sym_dim(grp, g);
            int nd = n * d;

            /* K = (1/|G|) sum_s M_s^T M_s, where M_s = rho(s) (x) I_d - I_n (x) tau(s)^T:
             *   (M_s^T M_s)[(p,i),(q,j)] = (R^T R)_pq delta_ij + delta_pq (tau tau^T)_ij
             *                            - R_qp tau_ji - R_pq tau_ij
             */
            double *K = (double *)calloc((size_t)nd * (size_t)nd, sizeof(double));
            double inv_g = 1.0 / (double)nops;
            for (int s = 0; s < nops; s++) {
                const double *Rs  = R_sub + (size_t)s * (size_t)(n * n);
                const double *RR  = RtR   + (size_t)s * (size_t)(n * n);
                const double *tau = gint_sym_tau(grp, g, s);
                double ttT[GINT_SYM_MAX_DIM * GINT_SYM_MAX_DIM] = {0};
                for (int i = 0; i < d; i++)
                    for (int j = 0; j < d; j++)
                        for (int k = 0; k < d; k++)
                            ttT[i * d + j] += tau[i * d + k] * tau[j * d + k];

                for (int p = 0; p < n; p++) {
                    for (int q = 0; q < n; q++) {
                        double rpq = Rs[p * n + q];
                        double rqp = Rs[q * n + p];
                        double rrpq = RR[p * n + q];
                        for (int i = 0; i < d; i++) {
                            int row = p * d + i;
                            for (int j = 0; j < d; j++) {
                                int col = q * d + j;
                                double v = -rqp * tau[j * d + i] - rpq * tau[i * d + j];
                                if (i == j) v += rrpq;
                                if (p == q) v += ttT[i * d + j];
                                K[row * nd + col] += inv_g * v;
                            }
                        }
                    }
                }
            }

            double *w = (double *)malloc((size_t)nd * sizeof(double));
            double *V = (double *)malloc((size_t)nd * (size_t)nd * sizeof(double));
            gint_sym_eigh(nd, K, w, V);
            free(K);

            /* Nullspace vectors have eigenvalue ~ 0 (threshold 1e-8 corresponds to sv < 1e-4) */
            int ncopy = 0;
            while (ncopy < nd && w[ncopy] < 1.0e-8) ncopy++;

            if (ncopy > 0) {
                /* Metric m[a, b] = (1/d) tr(F_a^T S_sub F_b) [LeanFS SE 16.3] */
                double *mmat = (double *)calloc((size_t)ncopy * (size_t)ncopy, sizeof(double));
                double *SF   = (double *)malloc((size_t)ncopy * (size_t)nd * sizeof(double));

                for (int a = 0; a < ncopy; a++) {
                    for (int p = 0; p < n; p++) {
                        for (int k = 0; k < d; k++) {
                            double u = 0.0;
                            for (int q = 0; q < n; q++) u += S_sub[p * n + q] * V[(q * d + k) * nd + a];
                            SF[a * nd + (p * d + k)] = u;
                        }
                    }
                }
                double inv_d = 1.0 / (double)d;
                for (int a = 0; a < ncopy; a++) {
                    for (int b = a; b < ncopy; b++) {
                        double u = 0.0;
                        for (int idx2 = 0; idx2 < nd; idx2++) {
                            u += V[idx2 * nd + a] * SF[b * nd + idx2];
                        }
                        mmat[a * ncopy + b] = mmat[b * ncopy + a] = u * inv_d;
                    }
                }
                free(SF);

                double *mw = (double *)malloc((size_t)ncopy * sizeof(double));
                double *mV = (double *)malloc((size_t)ncopy * (size_t)ncopy * sizeof(double));
                gint_sym_eigh(ncopy, mmat, mw, mV);
                free(mmat);

                /* Orthonormalized shells F'_b = sum_a (mV[a,b]/sqrt(mw[b])) * F_a */
                for (int b = 0; b < ncopy; b++) {
                    double inv_sw = 1.0 / sqrt(mw[b]);
                    sh_ir[n_sh] = g;
                    sh_dm[n_sh] = d;
                    sh_of[n_sh] = col_all;
                    for (int k = 0; k < d; k++) {
                        for (int p = 0; p < n; p++) {
                            double u = 0.0;
                            for (int a = 0; a < ncopy; a++) {
                                u += (mV[a * ncopy + b] * inv_sw) * V[(p * d + k) * nd + a];
                            }
                            F_all[idx_ao[p] + nao * (col_all + k)] = u;
                        }
                    }
                    col_all += d;
                    n_sh++;
                }
                free(mV); free(mw);
            }
            free(V); free(w);
        }

        free(RtR); free(R_sub); free(S_sub);
    }

    free(idx_ao); free(orb_sh); free(visited);

    /* Completeness check: sum_gamma [gamma] dim M_gamma == nao [LeanFS SE 16.3] */
    if (col_all != nao) {
        if (err_buf) snprintf(err_buf, err_len,
            "Symmetry orbitals do not span basis space (%d != %d); check group/orientation",
            col_all, nao);
        free(sh_ir); free(sh_dm); free(sh_of); free(F_all); free(S);
        return -1;
    }

    sp->n_sh     = n_sh;
    sp->sh_irrep = sh_ir;
    sp->sh_dim   = sh_dm;
    sp->sh_off   = sh_of;
    sp->sh_off[n_sh] = col_all;
    sp->F        = F_all;

    compute_diagnostics(sp, S);
    free(S);
    return build_bmap(sp);
}

/* ============================================================================
 * 6. Public constructor / destructor
 * ============================================================================ */

GintSymSpace *gint_sym_space_create_with_backend(const GintContext *ctx,
                                                 const GintMol *mol,
                                                 const GintSymGroup *grp,
                                                 const GintSymBackend *backend,
                                                 char *err_buf, size_t err_len) {
    if (!ctx || !mol || !grp) return NULL;
    if (err_buf && err_len > 0) err_buf[0] = '\0';

    GintSymSpace *sp = (GintSymSpace *)calloc(1, sizeof(GintSymSpace));
    if (!sp) return NULL;

    sp->grp = grp;
    const GintSymBackend *def = gint_sym_backend_sasaki();
    if (backend) {
        sp->backend = *backend;
        if (!sp->backend.name) sp->backend.name = "custom";
        if (!sp->backend.eval_1e_sph) {
            sp->backend.eval_1e_sph = def->eval_1e_sph;
        }
        if (!sp->backend.eval_2e_sph) {
            sp->backend.eval_2e_sph = def->eval_2e_sph;
            sp->backend.prepare_2e  = def->prepare_2e;
            sp->backend.finish_2e   = def->finish_2e;
        }
    } else {
        sp->backend = *def;
    }

    sp->n_bsh = mol->nshell;
    sp->max_l = mol->max_l;
    sp->bsh_off = (int *)malloc((size_t)(sp->n_bsh + 1) * sizeof(int));
    sp->bsh_dim = (int *)malloc((size_t)sp->n_bsh * sizeof(int));
    sp->bsh_l   = (int *)malloc((size_t)sp->n_bsh * sizeof(int));
    sp->c2s_lf  = (GintAngTransform *)calloc((size_t)(sp->max_l + 1), sizeof(GintAngTransform));
    if (!sp->bsh_off || !sp->bsh_dim || !sp->bsh_l || !sp->c2s_lf) {
        gint_sym_space_destroy(sp);
        return NULL;
    }

    int off = 0;
    for (int P = 0; P < sp->n_bsh; P++) {
        int l = mol->shells[P].l;
        sp->bsh_l[P]   = l;
        sp->bsh_dim[P] = 2 * l + 1;
        sp->bsh_off[P] = off;
        off += 2 * l + 1;
    }
    sp->bsh_off[sp->n_bsh] = off;
    sp->nao = off;

    for (int l = 0; l <= sp->max_l; l++) {
        if (gint_sym_c2s_build(ctx, l, &sp->c2s_lf[l]) != 0) {
            gint_sym_space_destroy(sp);
            return NULL;
        }
    }

    int rc = gint_sym_is_linear(grp)
           ? build_linear_space(ctx, mol, sp, err_buf, err_len)
           : build_pointgroup_space(ctx, mol, sp, err_buf, err_len);

    if (rc != 0) {
        gint_sym_space_destroy(sp);
        return NULL;
    }
    return sp;
}

GintSymSpace *gint_sym_space_create(const GintContext *ctx, const GintMol *mol,
                                    const GintSymGroup *grp,
                                    char *err_buf, size_t err_len) {
    return gint_sym_space_create_with_backend(ctx, mol, grp, NULL, err_buf, err_len);
}

void gint_sym_space_destroy(GintSymSpace *sp) {
    if (!sp) return;
    if (sp->bmap) {
        for (int P = 0; P < sp->n_bsh; P++) {
            free(sp->bmap[P].sh_idx);
            free(sp->bmap[P].col_off);
            free(sp->bmap[P].U);
        }
        free(sp->bmap);
    }
    if (sp->rho) {
        for (int s = 0; s < sp->nops; s++) free(sp->rho[s]);
        free(sp->rho);
    }
    if (sp->c2s_lf) {
        for (int l = 0; l <= sp->max_l; l++) {
            free(sp->c2s_lf[l].mat);
            free(sp->c2s_lf[l].m_label);
        }
        free(sp->c2s_lf);
    }
    free(sp->perm);
    free(sp->F);
    free(sp->sh_off);
    free(sp->sh_dim);
    free(sp->sh_irrep);
    free(sp->bsh_l);
    free(sp->bsh_dim);
    free(sp->bsh_off);
    free(sp);
}
