/*
 * ============================================================================
 * gint_ffi.c  --  Flat opaque-handle C ABI implementation for libgint_c
 * ============================================================================
 */
#include "gint_ffi.h"
#include "gint.h"
#include "gint_basis.h"
#include "gint_mcp.h"
#include "gint_sym.h"
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * 1. Opaque structs & helpers
 * ============================================================================ */

struct GintFFI {
    GintContext *ctx;
    GintBasisDB *db;
    char        *tables_dir;
    char         last_err[512];
};

typedef struct {
    GintMcpAtomDef   *def;
    GintMcpLocalTerm *locs;
    GintMcpCoreOrb   *cores;
    double          **core_exps;
    double          **core_coefs;
    int               n_cores;
} OwnedMcp;

struct GintFFISys {
    GintSystem *sys;
    OwnedMcp   *owned_mcps;
    int         n_owned_mcps;
};

typedef struct {
    int     l;
    int     nprim;
    double *exp;
    double *coef;
    bool    is_raw;
} BldShell;

typedef struct {
    int               z_atomic;
    double            xyz[3];
    char             *basis_name;
    char             *mcp_name;
    BldShell         *shells;
    int               n_shells;
    bool              has_explicit_mcp;
    double            z_eff;
    GintMcpLocalTerm *locs;
    int               n_locs;
    GintMcpCoreOrb   *cores;
    double          **core_exps;
    double          **core_coefs;
    int               n_cores;
} BldAtom;

struct GintFFIBld {
    GintFFI *h;
    BldAtom *atoms;
    int      n_atoms;
};

struct GintFFISym {
    const GintFFISys *sys;
    GintSymGroup     *grp;
    GintSymSpace     *sp;
};

struct GintFFIX2e {
    GintSymX2e *x2e;
};

static char *dup_str(const char *s) {
    if (!s) return NULL;
    size_t n = strlen(s) + 1;
    char *p = (char *)malloc(n);
    if (p) memcpy(p, s, n);
    return p;
}

static int ci_eq(const char *a, const char *b) {
    if (!a || !b) return 0;
    while (*a && *b) {
        if (tolower((unsigned char)*a) != tolower((unsigned char)*b)) return 0;
        a++; b++;
    }
    return *a == '\0' && *b == '\0';
}

static void set_err(GintFFI *h, const char *msg) {
    if (h) snprintf(h->last_err, sizeof(h->last_err), "%s", msg ? msg : "");
}

/* ============================================================================
 * 2. Session API
 * ============================================================================ */

GintFFI *gint_ffi_open(const char *tables_dir, int max_l) {
    if (max_l <= 0) max_l = 6;
    GintFFI *h = (GintFFI *)calloc(1, sizeof(GintFFI));
    if (!h) return NULL;
    const char *dir = tables_dir;
    if (!dir || !dir[0]) {
        const char *env = getenv("GINT_DATA_DIR");
        dir = (env && env[0]) ? env : "tables";
    }
    h->tables_dir = dup_str(dir);
    h->ctx = gint_ctx_create(max_l);
    h->db  = gint_basis_db_open(dir);
    if (!h->ctx || !h->db) {
        gint_ffi_close(h);
        return NULL;
    }
    return h;
}

void gint_ffi_close(GintFFI *h) {
    if (!h) return;
    gint_basis_db_close(h->db);
    gint_ctx_destroy(h->ctx);
    free(h->tables_dir);
    free(h);
}

const char *gint_ffi_last_error(const GintFFI *h) {
    return h ? h->last_err : "NULL session handle";
}

int gint_ffi_load_gbas(GintFFI *h, const char *gbas_path) {
    if (!h || !gbas_path) return -1;
    return gint_basis_db_load_gbas(h->db, gbas_path, h->last_err, sizeof(h->last_err));
}

int gint_ffi_load_gmcp(GintFFI *h, const char *gmcp_path) {
    if (!h || !gmcp_path) return -1;
    return gint_basis_db_load_gmcp(h->db, gmcp_path, h->last_err, sizeof(h->last_err));
}

/* ============================================================================
 * 3. System Creation & Builder API
 * ============================================================================ */

static int ensure_ctx_l(GintFFI *h, int max_l) {
    if (max_l <= h->ctx->max_l) return 0;
    GintContext *nctx = gint_ctx_create(max_l);
    if (!nctx) { set_err(h, "Failed to grow GintContext"); return -1; }
    gint_ctx_destroy(h->ctx);
    h->ctx = nctx;
    return 0;
}

GintFFISys *gint_ffi_sys_create(GintFFI *h, int natm, const int *atm_z,
                                const double *atm_xyz, const char *basis_name) {
    if (!h) return NULL;
    GintSystem *sys = gint_system_create(h->db, natm, atm_z, atm_xyz, basis_name,
                                         h->last_err, sizeof(h->last_err));
    if (!sys) return NULL;
    if (ensure_ctx_l(h, sys->mol->max_l) != 0) { gint_system_destroy(sys); return NULL; }
    GintFFISys *fs = (GintFFISys *)calloc(1, sizeof(GintFFISys));
    fs->sys = sys;
    return fs;
}

GintFFISys *gint_ffi_sys_create_sym(GintFFI *h, int natm,
                                    const char *const *atm_sym,
                                    const double *atm_xyz,
                                    const char *basis_name) {
    if (!h) return NULL;
    GintSystem *sys = gint_system_create_by_sym(h->db, natm, atm_sym, atm_xyz, basis_name,
                                                h->last_err, sizeof(h->last_err));
    if (!sys) return NULL;
    if (ensure_ctx_l(h, sys->mol->max_l) != 0) { gint_system_destroy(sys); return NULL; }
    GintFFISys *fs = (GintFFISys *)calloc(1, sizeof(GintFFISys));
    fs->sys = sys;
    return fs;
}

GintFFIBld *gint_ffi_builder_new(GintFFI *h) {
    if (!h) return NULL;
    GintFFIBld *b = (GintFFIBld *)calloc(1, sizeof(GintFFIBld));
    if (b) b->h = h;
    return b;
}

static void free_bld_atom(BldAtom *a, bool keep_mcp) {
    free(a->basis_name);
    free(a->mcp_name);
    for (int i = 0; i < a->n_shells; i++) {
        free(a->shells[i].exp);
        free(a->shells[i].coef);
    }
    free(a->shells);
    if (!keep_mcp) {
        free(a->locs);
        for (int i = 0; i < a->n_cores; i++) {
            free(a->core_exps[i]);
            free(a->core_coefs[i]);
        }
        free(a->core_exps);
        free(a->core_coefs);
        free(a->cores);
    }
}

void gint_ffi_builder_free(GintFFIBld *b) {
    if (!b) return;
    for (int i = 0; i < b->n_atoms; i++) free_bld_atom(&b->atoms[i], false);
    free(b->atoms);
    free(b);
}

int gint_ffi_builder_add_atom(GintFFIBld *b, int z_atomic,
                              double x, double y, double z,
                              const char *basis_name, const char *mcp_name) {
    if (!b || z_atomic < 1 || z_atomic > 103) return -1;
    b->atoms = (BldAtom *)realloc(b->atoms, (size_t)(b->n_atoms + 1) * sizeof(BldAtom));
    BldAtom *a = &b->atoms[b->n_atoms];
    memset(a, 0, sizeof(*a));
    a->z_atomic   = z_atomic;
    a->xyz[0]     = x;
    a->xyz[1]     = y;
    a->xyz[2]     = z;
    a->basis_name = (basis_name && basis_name[0]) ? dup_str(basis_name) : NULL;
    a->mcp_name   = (mcp_name   && mcp_name[0])   ? dup_str(mcp_name)   : NULL;
    return b->n_atoms++;
}

int gint_ffi_builder_add_shell(GintFFIBld *b, int atm_idx, int l,
                               int nprim, const double *exp,
                               const double *coef, int is_raw) {
    if (!b || atm_idx < 0 || atm_idx >= b->n_atoms || l < 0 || nprim <= 0 || !exp || !coef)
        return -1;
    BldAtom *a = &b->atoms[atm_idx];
    a->shells = (BldShell *)realloc(a->shells, (size_t)(a->n_shells + 1) * sizeof(BldShell));
    BldShell *s = &a->shells[a->n_shells++];
    s->l      = l;
    s->nprim  = nprim;
    s->is_raw = (is_raw != 0);
    s->exp    = (double *)malloc((size_t)nprim * sizeof(double));
    s->coef   = (double *)malloc((size_t)nprim * sizeof(double));
    memcpy(s->exp,  exp,  (size_t)nprim * sizeof(double));
    memcpy(s->coef, coef, (size_t)nprim * sizeof(double));
    return 0;
}

int gint_ffi_builder_set_mcp_local(GintFFIBld *b, int atm_idx,
                                   double z_eff, int n_local,
                                   const int *n_power,
                                   const double *coeff,
                                   const double *alpha) {
    if (!b || atm_idx < 0 || atm_idx >= b->n_atoms || n_local < 0) return -1;
    BldAtom *a = &b->atoms[atm_idx];
    free(a->locs);
    a->locs = NULL;
    a->n_locs = n_local;
    a->z_eff = z_eff;
    a->has_explicit_mcp = true;
    if (n_local > 0) {
        a->locs = (GintMcpLocalTerm *)malloc((size_t)n_local * sizeof(GintMcpLocalTerm));
        for (int k = 0; k < n_local; k++) {
            a->locs[k].n_power = n_power[k];
            a->locs[k].coeff   = coeff[k];
            a->locs[k].alpha   = alpha[k];
        }
    }
    return 0;
}

int gint_ffi_builder_add_mcp_core(GintFFIBld *b, int atm_idx,
                                  int l, double b_shift, int nprim,
                                  const double *exp, const double *coef) {
    if (!b || atm_idx < 0 || atm_idx >= b->n_atoms || l < 0 || nprim <= 0 || !exp || !coef)
        return -1;
    BldAtom *a = &b->atoms[atm_idx];
    a->has_explicit_mcp = true;
    int nc = a->n_cores;
    a->cores      = (GintMcpCoreOrb *)realloc(a->cores,      (size_t)(nc + 1) * sizeof(GintMcpCoreOrb));
    a->core_exps  = (double **)realloc(a->core_exps,  (size_t)(nc + 1) * sizeof(double *));
    a->core_coefs = (double **)realloc(a->core_coefs, (size_t)(nc + 1) * sizeof(double *));
    double *ex = (double *)malloc((size_t)nprim * sizeof(double));
    double *co = (double *)malloc((size_t)nprim * sizeof(double));
    memcpy(ex, exp,  (size_t)nprim * sizeof(double));
    memcpy(co, coef, (size_t)nprim * sizeof(double));
    a->core_exps[nc]  = ex;
    a->core_coefs[nc] = co;
    a->cores[nc].l       = l;
    a->cores[nc].b_shift = b_shift;
    a->cores[nc].nprim   = nprim;
    a->cores[nc].exp     = ex;
    a->cores[nc].coef    = co;
    a->n_cores = nc + 1;
    return 0;
}

GintFFISys *gint_ffi_builder_finish(GintFFIBld *b) {
    if (!b) return NULL;
    GintFFI *h = b->h;
    int natm = b->n_atoms;
    if (natm <= 0) {
        set_err(h, "Builder has 0 atoms");
        gint_ffi_builder_free(b);
        return NULL;
    }

    GintAtomSpec *specs = (GintAtomSpec *)calloc((size_t)natm, sizeof(GintAtomSpec));
    GintRawShell **tmp_raw = (GintRawShell **)calloc((size_t)natm, sizeof(GintRawShell *));
    OwnedMcp *owned = (OwnedMcp *)calloc((size_t)natm, sizeof(OwnedMcp));
    int n_owned = 0;

    for (int i = 0; i < natm; i++) {
        BldAtom *a = &b->atoms[i];
        specs[i].z_atomic   = a->z_atomic;
        specs[i].xyz[0]     = a->xyz[0];
        specs[i].xyz[1]     = a->xyz[1];
        specs[i].xyz[2]     = a->xyz[2];
        specs[i].basis_name = a->basis_name;
        specs[i].mcp_name   = a->mcp_name;
        if (!a->basis_name && a->n_shells > 0) {
            tmp_raw[i] = (GintRawShell *)malloc((size_t)a->n_shells * sizeof(GintRawShell));
            for (int s = 0; s < a->n_shells; s++) {
                tmp_raw[i][s].l      = a->shells[s].l;
                tmp_raw[i][s].nprim  = a->shells[s].nprim;
                tmp_raw[i][s].exp    = a->shells[s].exp;
                tmp_raw[i][s].coef   = a->shells[s].coef;
                tmp_raw[i][s].is_raw = a->shells[s].is_raw;
            }
            specs[i].n_explicit_shells = a->n_shells;
            specs[i].explicit_shells   = tmp_raw[i];
        }
        if (a->has_explicit_mcp) {
            GintMcpAtomDef *d = (GintMcpAtomDef *)calloc(1, sizeof(GintMcpAtomDef));
            d->name              = "EXPLICIT-MCP";
            d->z_atomic          = a->z_atomic;
            d->z_eff             = a->z_eff;
            d->scale_by_neg_zeff = true;
            d->core_raw_coef     = true;
            d->n_local           = a->n_locs;
            d->local_terms       = a->locs;
            d->n_core            = a->n_cores;
            d->core_orbs         = a->cores;
            owned[n_owned].def        = d;
            owned[n_owned].locs       = a->locs;
            owned[n_owned].cores      = a->cores;
            owned[n_owned].core_exps  = a->core_exps;
            owned[n_owned].core_coefs = a->core_coefs;
            owned[n_owned].n_cores    = a->n_cores;
            n_owned++;
            specs[i].explicit_mcp = d;
        }
    }

    GintSystem *sys = gint_system_create_mixed(h->db, natm, specs, h->last_err, sizeof(h->last_err));
    for (int i = 0; i < natm; i++) free(tmp_raw[i]);
    free(tmp_raw);
    free(specs);

    if (!sys || ensure_ctx_l(h, sys->mol->max_l) != 0) {
        if (sys) gint_system_destroy(sys);
        for (int i = 0; i < n_owned; i++) free(owned[i].def);
        free(owned);
        gint_ffi_builder_free(b);
        return NULL;
    }

    /* Transfer MCP ownership to GintFFISys, free remaining builder storage */
    for (int i = 0; i < natm; i++) free_bld_atom(&b->atoms[i], b->atoms[i].has_explicit_mcp);
    free(b->atoms);
    free(b);

    GintFFISys *fs = (GintFFISys *)calloc(1, sizeof(GintFFISys));
    fs->sys          = sys;
    fs->owned_mcps   = (n_owned > 0) ? owned : NULL;
    fs->n_owned_mcps = n_owned;
    if (n_owned == 0) free(owned);
    return fs;
}

void gint_ffi_sys_destroy(GintFFISys *fs) {
    if (!fs) return;
    gint_system_destroy(fs->sys);
    for (int i = 0; i < fs->n_owned_mcps; i++) {
        OwnedMcp *o = &fs->owned_mcps[i];
        free(o->def);
        free(o->locs);
        for (int c = 0; c < o->n_cores; c++) {
            free(o->core_exps[c]);
            free(o->core_coefs[c]);
        }
        free(o->core_exps);
        free(o->core_coefs);
        free(o->cores);
    }
    free(fs->owned_mcps);
    free(fs);
}

int gint_ffi_sys_natm(const GintFFISys *fs)   { return fs ? fs->sys->mol->natm : 0; }
int gint_ffi_sys_nshell(const GintFFISys *fs) { return fs ? fs->sys->mol->nshell : 0; }
int gint_ffi_sys_nelec(const GintFFISys *fs)  { return fs ? fs->sys->n_elec_val : 0; }
double gint_ffi_sys_enuc(const GintFFISys *fs){ return fs ? fs->sys->e_nuc : 0.0; }
int gint_ffi_sys_has_mcp(const GintFFISys *fs){ return (fs && fs->sys->mcp_mol) ? 1 : 0; }
int gint_ffi_sys_use_sph(const GintFFISys *fs){ return (fs && fs->sys->use_sph) ? 1 : 0; }

int gint_ffi_sys_nao(const GintFFISys *fs, int sph) {
    if (!fs) return 0;
    const GintMol *mol = fs->sys->mol;
    int nao = 0;
    for (int i = 0; i < mol->nshell; i++) {
        int l = mol->shells[i].l;
        nao += sph ? (2 * l + 1) : gint_ncart(l);
    }
    return nao;
}

int gint_ffi_sys_shell_info(const GintFFISys *fs, int ish,
                            int *atm_out, int *l_out, int *nprim_out) {
    if (!fs || ish < 0 || ish >= fs->sys->mol->nshell) return -1;
    const GintShell *s = &fs->sys->mol->shells[ish];
    if (atm_out)   *atm_out   = s->atm_idx;
    if (l_out)     *l_out     = s->l;
    if (nprim_out) *nprim_out = s->nprim;
    return 0;
}

/* ============================================================================
 * 4. One-Electron, Two-Electron & J/K Integrals
 * ============================================================================ */

static int compute_1e_mat(GintFFI *h, const GintFFISys *fs, int sph, int kind,
                          double *out) {
    /* kind: 0=S, 1=T, 2=V(or V_MCP), 3=H=T+V */
    if (!h || !fs || !out) return -1;
    const GintMol *mol = fs->sys->mol;
    int nsh = mol->nshell;
    int nao = gint_ffi_sys_nao(fs, sph);
    int *off = (int *)malloc((size_t)(nsh + 1) * sizeof(int));
    int pos = 0;
    for (int i = 0; i < nsh; i++) {
        off[i] = pos;
        pos += sph ? (2 * mol->shells[i].l + 1) : gint_ncart(mol->shells[i].l);
    }
    off[nsh] = pos;

    int extra = (kind == 1 || kind == 3) ? 2 : 0;
    for (int i = 0; i < nsh; i++) {
        int li = mol->shells[i].l, nci = gint_ncart(li), di = sph ? (2 * li + 1) : nci;
        const GintAngTransform *ci = sph ? gint_get_c2s(h->ctx, li, GINT_SPH_STD_M) : NULL;
        for (int j = 0; j <= i; j++) {
            int lj = mol->shells[j].l, ncj = gint_ncart(lj), dj = sph ? (2 * lj + 1) : ncj;
            const GintAngTransform *cj = sph ? gint_get_c2s(h->ctx, lj, GINT_SPH_STD_M) : NULL;
            GintPair *pr = gint_pair_create(h->ctx, mol, i, j, extra);
            double *bc = (double *)malloc((size_t)(nci * ncj) * sizeof(double));
            double *bs = (double *)malloc((size_t)(di  * dj)  * sizeof(double));

            if (kind == 0) {
                gint_1e_ovl(h->ctx, pr, bc);
            } else if (kind == 1) {
                double *sc = (double *)malloc((size_t)(nci * ncj) * sizeof(double));
                gint_1e_ovl_kin(h->ctx, pr, sc, bc);
                free(sc);
            } else if (kind == 2) {
                if (fs->sys->mcp_mol) gint_mcp_1e_total(h->ctx, mol, fs->sys->mcp_mol, i, j, bc);
                else                  gint_1e_nuc(h->ctx, mol, pr, bc);
            } else {
                double *sc = (double *)malloc((size_t)(nci * ncj) * sizeof(double));
                double *vc = (double *)malloc((size_t)(nci * ncj) * sizeof(double));
                gint_1e_ovl_kin(h->ctx, pr, sc, bc);
                if (fs->sys->mcp_mol) gint_mcp_1e_total(h->ctx, mol, fs->sys->mcp_mol, i, j, vc);
                else                  gint_1e_nuc(h->ctx, mol, pr, vc);
                for (int k = 0; k < nci * ncj; k++) bc[k] += vc[k];
                free(vc); free(sc);
            }
            gint_pair_destroy(pr);

            const double *src = bc;
            if (sph) {
                gint_ang_transform_1e(ci, cj, bc, bs);
                src = bs;
            }
            for (int b = 0; b < dj; b++) {
                for (int a = 0; a < di; a++) {
                    double v = src[b * di + a];
                    out[(off[i] + a) * nao + (off[j] + b)] = v;
                    out[(off[j] + b) * nao + (off[i] + a)] = v;
                }
            }
            free(bs); free(bc);
        }
    }
    free(off);
    return 0;
}

int gint_ffi_1e_ovl(GintFFI *h, const GintFFISys *sys, int sph, double *S) {
    return compute_1e_mat(h, sys, sph, 0, S);
}
int gint_ffi_1e_kin(GintFFI *h, const GintFFISys *sys, int sph, double *T) {
    return compute_1e_mat(h, sys, sph, 1, T);
}
int gint_ffi_1e_nuc(GintFFI *h, const GintFFISys *sys, int sph, double *V) {
    return compute_1e_mat(h, sys, sph, 2, V);
}
int gint_ffi_1e_hcore(GintFFI *h, const GintFFISys *sys, int sph, double *H) {
    return compute_1e_mat(h, sys, sph, 3, H);
}

int gint_ffi_1e_dipole(GintFFI *h, const GintFFISys *fs, int sph,
                       const double origin[3], double *D) {
    if (!h || !fs || !origin || !D) return -1;
    const GintMol *mol = fs->sys->mol;
    int nsh = mol->nshell;
    int nao = gint_ffi_sys_nao(fs, sph);
    size_t n2 = (size_t)nao * (size_t)nao;
    int *off = (int *)malloc((size_t)(nsh + 1) * sizeof(int));
    int pos = 0;
    for (int i = 0; i < nsh; i++) {
        off[i] = pos;
        pos += sph ? (2 * mol->shells[i].l + 1) : gint_ncart(mol->shells[i].l);
    }
    off[nsh] = pos;

    static const int P[3][3] = { {1,0,0}, {0,1,0}, {0,0,1} };
    for (int i = 0; i < nsh; i++) {
        int li = mol->shells[i].l, nci = gint_ncart(li), di = sph ? (2 * li + 1) : nci;
        const GintAngTransform *ci = sph ? gint_get_c2s(h->ctx, li, GINT_SPH_STD_M) : NULL;
        for (int j = 0; j <= i; j++) {
            int lj = mol->shells[j].l, ncj = gint_ncart(lj), dj = sph ? (2 * lj + 1) : ncj;
            const GintAngTransform *cj = sph ? gint_get_c2s(h->ctx, lj, GINT_SPH_STD_M) : NULL;
            GintPair *pr = gint_pair_create(h->ctx, mol, i, j, 0);
            double *bc = (double *)malloc((size_t)(nci * ncj) * sizeof(double));
            double *bs = (double *)malloc((size_t)(di  * dj)  * sizeof(double));
            for (int c = 0; c < 3; c++) {
                gint_1e_moment_single(pr, origin, P[c][0], P[c][1], P[c][2], bc);
                const double *src = bc;
                if (sph) { gint_ang_transform_1e(ci, cj, bc, bs); src = bs; }
                for (int b = 0; b < dj; b++) {
                    for (int a = 0; a < di; a++) {
                        double v = src[b * di + a];
                        D[(size_t)c * n2 + (size_t)(off[i] + a) * (size_t)nao + (size_t)(off[j] + b)] = v;
                        D[(size_t)c * n2 + (size_t)(off[j] + b) * (size_t)nao + (size_t)(off[i] + a)] = v;
                    }
                }
            }
            free(bs); free(bc);
            gint_pair_destroy(pr);
        }
    }
    free(off);
    return 0;
}

int gint_ffi_2e_shell(GintFFI *h, const GintFFISys *fs,
                      int P, int Q, int R, int S, int sph, double *buf) {
    if (!h || !fs || !buf) return -1;
    const GintMol *mol = fs->sys->mol;
    int nsh = mol->nshell;
    if (P < 0 || P >= nsh || Q < 0 || Q >= nsh || R < 0 || R >= nsh || S < 0 || S >= nsh)
        return -1;
    int lP = mol->shells[P].l, lQ = mol->shells[Q].l;
    int lR = mol->shells[R].l, lS = mol->shells[S].l;
    int nc = gint_ncart(lP) * gint_ncart(lQ) * gint_ncart(lR) * gint_ncart(lS);
    if (!sph) {
        gint_2e_shell_quartet(h->ctx, mol, P, Q, R, S, GINT_2E_COULOMB, buf);
        return nc;
    }
    double *cbuf = (double *)malloc((size_t)nc * sizeof(double));
    gint_2e_shell_quartet(h->ctx, mol, P, Q, R, S, GINT_2E_COULOMB, cbuf);
    gint_ang_transform_2e(
        gint_get_c2s(h->ctx, lP, GINT_SPH_STD_M),
        gint_get_c2s(h->ctx, lQ, GINT_SPH_STD_M),
        gint_get_c2s(h->ctx, lR, GINT_SPH_STD_M),
        gint_get_c2s(h->ctx, lS, GINT_SPH_STD_M),
        cbuf, buf);
    free(cbuf);
    return (2*lP+1) * (2*lQ+1) * (2*lR+1) * (2*lS+1);
}

int gint_ffi_2e_full(GintFFI *h, const GintFFISys *fs, int sph, double *eri) {
    if (!h || !fs || !eri) return -1;
    const GintMol *mol = fs->sys->mol;
    int nsh = mol->nshell;
    int nao = gint_ffi_sys_nao(fs, sph);
    size_t N = (size_t)nao;
    int *off = (int *)malloc((size_t)(nsh + 1) * sizeof(int));
    int pos = 0;
    for (int i = 0; i < nsh; i++) {
        off[i] = pos;
        pos += sph ? (2 * mol->shells[i].l + 1) : gint_ncart(mol->shells[i].l);
    }
    off[nsh] = pos;

    int max_nc = gint_ncart(mol->max_l);
    double *cbuf = (double *)malloc((size_t)(max_nc*max_nc*max_nc*max_nc) * sizeof(double));
    double *sbuf = (double *)malloc((size_t)(max_nc*max_nc*max_nc*max_nc) * sizeof(double));

    for (int P = 0; P < nsh; P++) {
        int lP = mol->shells[P].l, dP = sph ? (2*lP+1) : gint_ncart(lP), oP = off[P];
        for (int Q = 0; Q <= P; Q++) {
            int lQ = mol->shells[Q].l, dQ = sph ? (2*lQ+1) : gint_ncart(lQ), oQ = off[Q];
            int pq = P * (P + 1) / 2 + Q;
            for (int R = 0; R < nsh; R++) {
                int lR = mol->shells[R].l, dR = sph ? (2*lR+1) : gint_ncart(lR), oR = off[R];
                for (int S = 0; S <= R; S++) {
                    int rs = R * (R + 1) / 2 + S;
                    if (pq < rs) continue;
                    int lS = mol->shells[S].l, dS = sph ? (2*lS+1) : gint_ncart(lS), oS = off[S];
                    gint_2e_shell_quartet(h->ctx, mol, P, Q, R, S, GINT_2E_COULOMB, cbuf);
                    const double *src = cbuf;
                    if (sph) {
                        gint_ang_transform_2e(
                            gint_get_c2s(h->ctx, lP, GINT_SPH_STD_M),
                            gint_get_c2s(h->ctx, lQ, GINT_SPH_STD_M),
                            gint_get_c2s(h->ctx, lR, GINT_SPH_STD_M),
                            gint_get_c2s(h->ctx, lS, GINT_SPH_STD_M),
                            cbuf, sbuf);
                        src = sbuf;
                    }
                    for (int l = 0; l < dS; l++)
                        for (int k = 0; k < dR; k++)
                            for (int j = 0; j < dQ; j++)
                                for (int i = 0; i < dP; i++) {
                                    double v = src[i + dP*(j + dQ*(k + dR*l))];
                                    size_t p = (size_t)(oP + i), q = (size_t)(oQ + j);
                                    size_t r = (size_t)(oR + k), s = (size_t)(oS + l);
                                    eri[(((p*N+q)*N+r)*N+s)] = v;
                                    eri[(((q*N+p)*N+r)*N+s)] = v;
                                    eri[(((p*N+q)*N+s)*N+r)] = v;
                                    eri[(((q*N+p)*N+s)*N+r)] = v;
                                    eri[(((r*N+s)*N+p)*N+q)] = v;
                                    eri[(((s*N+r)*N+p)*N+q)] = v;
                                    eri[(((r*N+s)*N+q)*N+p)] = v;
                                    eri[(((s*N+r)*N+q)*N+p)] = v;
                                }
                }
            }
        }
    }
    free(sbuf); free(cbuf); free(off);
    return 0;
}

int gint_ffi_jk(GintFFI *h, const GintFFISys *fs, int sph,
                const double *D, double *J, double *K) {
    if (!h || !fs || !D || (!J && !K)) return -1;
    const GintMol *mol = fs->sys->mol;
    int nsh = mol->nshell;
    int nao = gint_ffi_sys_nao(fs, sph);
    if (J) memset(J, 0, (size_t)nao * (size_t)nao * sizeof(double));
    if (K) memset(K, 0, (size_t)nao * (size_t)nao * sizeof(double));

    int *off = (int *)malloc((size_t)(nsh + 1) * sizeof(int));
    int pos = 0;
    for (int i = 0; i < nsh; i++) {
        off[i] = pos;
        pos += sph ? (2 * mol->shells[i].l + 1) : gint_ncart(mol->shells[i].l);
    }
    off[nsh] = pos;

    static const int W4[8][4] = {
        {0,1,2,3},{1,0,2,3},{0,1,3,2},{1,0,3,2},
        {2,3,0,1},{3,2,0,1},{2,3,1,0},{3,2,1,0}
    };
    int max_nc = gint_ncart(mol->max_l);
    double *cbuf = (double *)malloc((size_t)(max_nc*max_nc*max_nc*max_nc) * sizeof(double));
    double *sbuf = (double *)malloc((size_t)(max_nc*max_nc*max_nc*max_nc) * sizeof(double));

    for (int P = 0; P < nsh; P++) {
        for (int Q = 0; Q <= P; Q++) {
            int pq = P * (P + 1) / 2 + Q;
            for (int R = 0; R < nsh; R++) {
                for (int S = 0; S <= R; S++) {
                    int rs = R * (R + 1) / 2 + S;
                    if (pq < rs) continue;
                    int blk[4] = { P, Q, R, S };
                    int l0 = mol->shells[P].l, l1 = mol->shells[Q].l;
                    int l2 = mol->shells[R].l, l3 = mol->shells[S].l;
                    int d0 = sph ? (2*l0+1) : gint_ncart(l0);
                    int d1 = sph ? (2*l1+1) : gint_ncart(l1);
                    int d2 = sph ? (2*l2+1) : gint_ncart(l2);
                    gint_2e_shell_quartet(h->ctx, mol, P, Q, R, S, GINT_2E_COULOMB, cbuf);
                    const double *src = cbuf;
                    if (sph) {
                        gint_ang_transform_2e(
                            gint_get_c2s(h->ctx, l0, GINT_SPH_STD_M),
                            gint_get_c2s(h->ctx, l1, GINT_SPH_STD_M),
                            gint_get_c2s(h->ctx, l2, GINT_SPH_STD_M),
                            gint_get_c2s(h->ctx, l3, GINT_SPH_STD_M),
                            cbuf, sbuf);
                        src = sbuf;
                    }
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
                        for (int m = 0; m < 4; m++) {
                            int lm = mol->shells[nb[m]].l;
                            dm[m] = sph ? (2*lm+1) : gint_ncart(lm);
                            of[m] = off[nb[m]];
                        }
                        for (int e = 0; e < dm[3]; e++)
                            for (int c = 0; c < dm[2]; c++)
                                for (int b = 0; b < dm[1]; b++)
                                    for (int a = 0; a < dm[0]; a++) {
                                        int orig[4];
                                        orig[p[0]] = a; orig[p[1]] = b; orig[p[2]] = c; orig[p[3]] = e;
                                        double v = src[orig[0] + d0*(orig[1] + d1*(orig[2] + d2*orig[3]))];
                                        int ip = of[0] + a, iq = of[1] + b;
                                        int ir = of[2] + c, is = of[3] + e;
                                        if (J) J[ip * nao + iq] += v * D[ir * nao + is];
                                        if (K) K[ip * nao + ir] += v * D[iq * nao + is];
                                    }
                    }
                }
            }
        }
    }
    free(sbuf); free(cbuf); free(off);
    return 0;
}

int gint_ffi_jengine(GintFFI *h, const GintFFISys *fs, int sph, double thresh,
                     const double *D, double *J) {
    if (!h || !fs || !D || !J) return -1;
    gint_mol_jengine(h->ctx, fs->sys->mol, sph, thresh, D, J);
    return 0;
}

/* ============================================================================
 * 5. High-Symmetry & Linear-Molecule Layer
 * ============================================================================ */

GintFFISym *gint_ffi_sym_create(GintFFI *h, const GintFFISys *fs,
                                const char *group_name) {
    if (!h || !fs || !group_name || !group_name[0]) return NULL;
    GintSymGroup *grp = NULL;
    if (ci_eq(group_name, "Cinfv") || ci_eq(group_name, "C_inf_v")) {
        grp = gint_sym_group_linear(false);
    } else if (ci_eq(group_name, "Dinfh") || ci_eq(group_name, "D_inf_h")) {
        grp = gint_sym_group_linear(true);
    } else {
        char path[1024];
        snprintf(path, sizeof(path), "%s/%s.gsym", h->tables_dir, group_name);
        grp = gint_sym_group_load(path);
        if (!grp) {
            /* Try capitalized first letter (e.g. "td" -> "Td", "oh" -> "Oh") */
            char cap[64];
            snprintf(cap, sizeof(cap), "%s", group_name);
            cap[0] = (char)toupper((unsigned char)cap[0]);
            for (size_t i = 1; cap[i]; i++) cap[i] = (char)tolower((unsigned char)cap[i]);
            snprintf(path, sizeof(path), "%s/%s.gsym", h->tables_dir, cap);
            grp = gint_sym_group_load(path);
        }
        if (!grp) {
            snprintf(h->last_err, sizeof(h->last_err),
                     "Symmetry group '%s' not found in '%s'", group_name, h->tables_dir);
            return NULL;
        }
    }

    GintSymSpace *sp = gint_sym_space_create(h->ctx, fs->sys->mol, grp,
                                             h->last_err, sizeof(h->last_err));
    if (!sp) {
        gint_sym_group_destroy(grp);
        return NULL;
    }
    GintFFISym *sym = (GintFFISym *)calloc(1, sizeof(GintFFISym));
    sym->sys = fs;
    sym->grp = grp;
    sym->sp  = sp;
    return sym;
}

void gint_ffi_sym_destroy(GintFFISym *sym) {
    if (!sym) return;
    gint_sym_space_destroy(sym->sp);
    gint_sym_group_destroy(sym->grp);
    free(sym);
}

int gint_ffi_sym_nao(const GintFFISym *sym)  { return sym ? sym->sp->nao  : 0; }
int gint_ffi_sym_nsh(const GintFFISym *sym)  { return sym ? sym->sp->n_sh : 0; }
int gint_ffi_sym_nirr(const GintFFISym *sym) { return sym ? gint_sym_nirr(sym->grp) : 0; }

int gint_ffi_sym_sh_info(const GintFFISym *sym, int a,
                         int *irrep_out, int *dim_out, int *off_out) {
    if (!sym || a < 0 || a >= sym->sp->n_sh) return -1;
    if (irrep_out) *irrep_out = sym->sp->sh_irrep[a];
    if (dim_out)   *dim_out   = sym->sp->sh_dim[a];
    if (off_out)   *off_out   = sym->sp->sh_off[a];
    return 0;
}

int gint_ffi_sym_find_irrep(const GintFFISym *sym, const char *label) {
    if (!sym || !label) return -1;
    return gint_sym_find(sym->grp, label);
}

int gint_ffi_sym_F(const GintFFISym *sym, double *F_colmajor) {
    if (!sym || !F_colmajor) return -1;
    int nao = sym->sp->nao;
    memcpy(F_colmajor, sym->sp->F, (size_t)nao * (size_t)nao * sizeof(double));
    return 0;
}

int gint_ffi_sym_diagnostics(const GintFFISym *sym,
                             double *comm_err_S, double *inter_err,
                             double *ortho_err) {
    if (!sym) return -1;
    if (comm_err_S) *comm_err_S = sym->sp->comm_err_S;
    if (inter_err)  *inter_err  = sym->sp->inter_err;
    if (ortho_err)  *ortho_err  = sym->sp->ortho_err;
    return 0;
}

int gint_ffi_sym_1e_reduce(GintFFI *h, const GintFFISym *sym,
                           int use_skeleton, double *S_red,
                           double *H_red, double *res_h_out) {
    if (!h || !sym) return -1;
    int nao = sym->sp->nao;
    size_t n2 = (size_t)nao * (size_t)nao;
    double *S_ao = S_red ? (double *)calloc(n2, sizeof(double)) : NULL;
    double *T_ao = H_red ? (double *)calloc(n2, sizeof(double)) : NULL;
    double *V_ao = H_red ? (double *)calloc(n2, sizeof(double)) : NULL;

    gint_sym_1e_ao(h->ctx, sym->sys->sys->mol, sym->sp, sym->sys->sys->mcp_mol,
                   use_skeleton != 0, S_ao, T_ao, V_ao);
    if (S_red) {
        gint_sym_1e_reduce(sym->sp, S_ao, S_red);
        free(S_ao);
    }
    if (H_red) {
        for (size_t i = 0; i < n2; i++) T_ao[i] += V_ao[i];
        double r = gint_sym_1e_reduce(sym->sp, T_ao, H_red);
        if (res_h_out) *res_h_out = r;
        free(V_ao); free(T_ao);
    }
    return 0;
}

GintFFIX2e *gint_ffi_sym_2e_build(GintFFI *h, const GintFFISym *sym, int mode,
                                  long *n_quartets_w, long *n_quartets_eval) {
    if (!h || !sym) return NULL;
    GintSym2eStats st;
    GintSymX2e *x = gint_sym_2e_build(h->ctx, sym->sys->sys->mol, sym->sp,
                                      (GintSym2eMode)mode, &st);
    if (!x) {
        set_err(h, "gint_sym_2e_build failed (check mode compatibility)");
        return NULL;
    }
    if (n_quartets_w)    *n_quartets_w    = st.n_quartets_w;
    if (n_quartets_eval) *n_quartets_eval = st.n_quartets_eval;
    GintFFIX2e *fx = (GintFFIX2e *)calloc(1, sizeof(GintFFIX2e));
    fx->x2e = x;
    return fx;
}

void gint_ffi_x2e_destroy(GintFFIX2e *x) {
    if (!x) return;
    gint_sym_x2e_destroy(x->x2e);
    free(x);
}

double gint_ffi_x2e_get(const GintFFIX2e *x, int a, int b, int c, int d, int kappa) {
    return x ? gint_sym_x2e_get(x->x2e, a, b, c, d, kappa) : 0.0;
}

long gint_ffi_x2e_count(const GintFFIX2e *x) {
    return x ? gint_sym_x2e_count(x->x2e) : 0;
}

double gint_ffi_x2e_trace_diag(const GintFFIX2e *x) {
    return x ? gint_sym_x2e_trace_diag(x->x2e) : 0.0;
}

int gint_ffi_sym_jk(GintFFI *h, const GintFFISym *sym,
                    const double *D_ao, int use_skeleton,
                    double *J_ao, double *K_ao) {
    if (!h || !sym || !D_ao) return -1;
    gint_sym_build_jk(h->ctx, sym->sys->sys->mol, sym->sp, D_ao,
                      use_skeleton != 0, true, J_ao, K_ao, NULL);
    return 0;
}
